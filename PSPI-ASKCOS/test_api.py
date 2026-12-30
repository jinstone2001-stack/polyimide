"""Offline ASKCOS adapter tests. No running models, Docker or network required."""
import base64
import json
import unittest
from pathlib import Path
from unittest.mock import call, patch

from askcos_api import ACTIONS, Askcos, AskcosError, required_modules


TAHQ = json.loads((Path(__file__).parent / "evidence" / "representative.json").read_bytes())["monomers"]["TAHQ"]
TARGET = TAHQ["smiles"]
FIRST = TAHQ["expand"]["data"]["first_three"][0]
RXN = FIRST["reaction"]
LEFT = FIRST["reactants"]


def path_fixture():
    """Reconstruct a UDS test case from the measured two-step TAHQ summary.

    The IDs and edge order are synthetic. The same precursor appears twice,
    while the unused graph branch must never enter the chosen pathway.
    """
    path = TAHQ["mcts"]["data"]["paths"][2]
    first, second = path["steps"]
    acid, intermediate = first["reaction"].split(">>")[0].split(".")
    phenol = path["leaves"][2]["smiles"]
    ids = dict(t=TARGET, r1=first["reaction"], r2=second["reaction"], mid=intermediate,
               a=acid, b=acid, c=phenol, unused="CO")
    nodes = {smiles: dict(type="chemical") for smiles in ids.values()}
    for leaf in path["leaves"]:
        nodes[leaf["smiles"]].update(purchase_price=leaf["price"], terminal=leaf["terminal"])
    for step in path["steps"]:
        nodes[step["reaction"]] = dict(type="reaction", plausibility=step["plausibility"])
    edges = [dict(source=a, target=b) for a, b in (
        ("r1", "a"), ("r2", "b"), ("r2", "c"), ("mid", "r2"), ("r1", "mid"), ("t", "r1"))]
    return dict(node_dict=nodes, uuid2smiles=ids, graph=[*edges, dict(source="r1", target="unused")],
                pathways=[edges], pathways_properties=[dict(precursor_cost=path["precursor_cost"])])


class AdapterTests(unittest.TestCase):
    def setUp(self):
        self.client = Askcos()
        transport = patch("askcos_api._http")
        self.addCleanup(transport.stop)
        self.http = transport.start()

    def run_model(self, action, payload, raw):
        self.http.reset_mock()
        self.http.return_value = raw
        response = self.client.run(action, payload)
        self.assertEqual(response["action"], action)
        self.assertEqual(response["raw"], raw)
        self.http.assert_called_once()
        port, route, body, timeout = self.http.call_args.args
        self.assertEqual(port, 9100)
        self.assertTrue(route.startswith("/api/"))
        budget = payload.get("options", {}).get("expansion_time", 15) if action in ("tree", "tree_star") else 0
        self.assertEqual(timeout, budget + 90)
        return route, body, response["data"]

    def test_validate_before_request(self):
        bad = [("scscore", {"smiles": s}) for s in ("", "C C", "*CC", "[#0]C", "C>>O", "C" * 2049)]
        bad += [("tree", dict(smiles=TARGET, options=o)) for o in (
            dict(max_depth=True), dict(expansion_time=0), dict(max_paths=201), dict(top_k=2.5),
            dict(filter_threshold=float("nan")), dict(return_first=1), dict(custom_buyables=["C*"]),
            dict(banned_reactions=["CC>O"]), dict(backend="../other"), dict(model_name="USPTO_FULL"))]
        bad += [("conditions", dict(reaction="C>>>O")), ("atom_map", dict(reaction="C>>")),
                ("analogs", dict(reactions=[])), ("ocsr", dict(image="YWJj")),
                ("scscore", dict(smiles="CC", options=[])), ("unknown", {})]
        for action, payload in bad:
            with self.subTest(action=action, payload=payload), self.assertRaises(AskcosError):
                self.client.run(action, payload)
        self.http.assert_not_called()

    def test_status_and_gateway_aliases(self):
        names = ["tree_search_mcts", "tree_search_expand_one", "scscore", "fast_filter", "reaction_classification"]
        modules = [dict(name=m, ready=True) for m in names] + [dict(name="retro_template_relevance", ready=False)]
        self.http.side_effect = [{"modules": modules}, {"status": "Healthy"}, AskcosError("offline")]
        status = self.client.status()
        self.assertEqual(self.http.call_args_list[-1], call(9410, "/ping", None, 1))
        self.assertTrue(status["actions"]["tree"] and status["actions"]["classification"])
        self.assertFalse(status["actions"]["tree_star"])
        offline = self.client.status()
        self.assertFalse(offline["online"] or any(offline["actions"].values()))
        self.assertEqual(set(offline["actions"]), set(ACTIONS))

    def test_optional_dependencies(self):
        opts = dict(cluster_precursors=True, cluster_method="rxn_class", return_reacting_atoms=True,
                    atom_map_backend="wln", use_fast_filter=False, sorting_metric="score")
        modules = required_modules("tree_star", dict(options=opts))
        self.assertTrue({"retro_star", "value_network", "cluster", "reaction_class",
                         "atom_map_wln", "pathway_ranker"} <= set(modules))
        self.assertNotIn("fast_filter", modules)
        self.assertIn("context_recommender", required_modules("conditions", dict(options=dict(backend="FP"))))
        self.assertIn("context_quarc", required_modules("pmi"))
        self.assertIn("scscore", required_modules("complexity"))
        with self.assertRaises(AskcosError):
            required_modules("forward", dict(options=dict(backend="unknown")))

    def test_buyables_and_history(self):
        _, body, data = self.run_model("buyables", dict(smiles=TARGET), dict(result=[]))
        self.assertEqual(data, [])
        self.assertEqual(body, dict(q=TARGET, sim_threshold=1, regex=False, canonicalize=True,
                                    isomeric_smiles=True, returnLimit=100))
        raw = TAHQ["history"]["data"]
        route, body, data = self.run_model("history", dict(smiles="[NH4+].[Cl-]"), raw)
        self.assertIn("smiles=%5BNH4%2B%5D.%5BCl-%5D", route)
        self.assertEqual((body, data), ([], raw))

    def test_molecule_result_shapes(self):
        score = TAHQ["scscore"]["data"]
        for action, result, expected in [
            ("scscore", score, {"score": score}), ("complexity", {"sascore": 1.2}, {"sascore": 1.2}),
            ("qm", [{"smiles": "CC"}], {"smiles": "CC"}), ("value", [[0.2]], {"values": [0.2]}),
            ("site_selectivity", [[{"index": 0}]], [{"index": 0}]), ("descriptors", {"x": 1}, {"x": 1}),
        ]:
            with self.subTest(action=action):
                _, body, data = self.run_model(action, dict(smiles="CC"), dict(result=result))
                self.assertEqual(body["smiles"], ["CC"] if action in ("qm", "value", "site_selectivity") else "CC")
                self.assertEqual(data, expected)

    def test_reaction_roles_and_limits(self):
        payload = dict(reactants=LEFT, products=TARGET, solvent="O", reagents="N", options=dict(top_k=1))
        _, body, data = self.run_model("feasibility", payload, dict(result=dict(prob=0.9)))
        self.assertEqual((body, data), (dict(smiles=[LEFT, TARGET]), dict(prob=0.9)))
        rows = [dict(outcome=TARGET), dict(outcome="CC")]
        _, body, data = self.run_model("forward", payload, dict(result=[rows]))
        self.assertEqual(body, dict(smiles=[LEFT], reagents="N", solvent="O", backend="wldn5", model_name="pistachio"))
        self.assertEqual(data, rows[:1])
        data[0]["target_match"] = True
        self.assertNotIn("target_match", rows[0])
        _, body, data = self.run_model("atom_map", dict(reaction=RXN), dict(result=[RXN]))
        self.assertEqual((body, data), (dict(smiles=[RXN], backend="indigo"), dict(mapped_smiles=RXN)))
        _, body, _ = self.run_model("impurity", dict(reactants=LEFT), dict(result={}))
        self.assertEqual((body["rct_smi"], body["prd_smi"]), (LEFT, ""))
        _, body, _ = self.run_model("classification", payload, dict(result=[]))
        self.assertEqual(body, dict(smiles=[f"{LEFT}>N>{TARGET}"], num_results=1))
        _, body, _ = self.run_model("selectivity", dict(reaction=RXN), dict(result=[]))
        self.assertEqual((body["smiles"], body["backend"]), (RXN, "gnn"))
        _, body, data = self.run_model("analogs", dict(reactions=[RXN]), dict(result=0))
        self.assertEqual((body["reaction_smiles"], data), ([RXN], dict(count=0)))

    def test_condition_models(self):
        payload = dict(reaction=f"{LEFT}>N.O>{TARGET}")
        predictions = [dict(rank=1, temperature="[20.00, 30.00)")]
        _, body, data = self.run_model("conditions", payload, dict(result=dict(predictions=predictions)))
        self.assertEqual(body, dict(reactants=LEFT, products=TARGET, reagents=["N.O"], num_results=10))
        self.assertEqual(data, predictions)
        for model in ("FP", "GRAPH"):
            payload["options"] = dict(backend=model, top_k=2)
            route, body, data = self.run_model("conditions", payload, dict(result=[{}, {}]))
            self.assertIn("/condition/" + model + "/", route)
            self.assertEqual(body, dict(smiles=RXN, reagents=["N", "O"], n_conditions=2))
            self.assertEqual(data, [dict(rank=1), dict(rank=2)])

    def test_solubility_and_ocsr(self):
        for action in ("solubility", "fastsolv", "fusion"):
            _, body, data = self.run_model(action, dict(smiles="CC", solvent="O"), [{"Temp": 298.15}])
            if action == "solubility":
                self.assertEqual(body, dict(task_list=[dict(solute="CC", solvent="O", temp=298.15)]))
            else:
                self.assertEqual(body, dict(solute_smiles=["CC"], solvent_smiles=["O"], temperature=[298.15]))
            self.assertEqual(data, {"Temp": 298.15})
        prefix = base64.b64encode(b"\x89PNG\r\n\x1a\n").decode()
        _, body, _ = self.run_model("ocsr", dict(image="data:image/png;base64," + prefix), dict(result={}))
        self.assertEqual(body, {"image": prefix})

    def test_retro_and_grouped_expansion(self):
        payload = dict(smiles=TARGET, options=dict(top_k=1))
        row = dict(outcome=LEFT, model_score=0.25)
        _, body, data = self.run_model("retro", payload, dict(result=[[row, row]]))
        self.assertEqual(body["smiles"], [TARGET])
        self.assertEqual((len(data), data[0]["reaction"], data[0]["score"]), (1, RXN, 0.25))
        row = dict(outcome=LEFT, precursor_rank=1, average_model_score=0.3, precursor_score=FIRST["score"],
                   reaction_properties=dict(plausibility=1, cluster_id=3, canonical_reaction_smiles=RXN))
        payload["options"].update(use_fast_filter=False, filter_threshold=0.5, banned_chemicals=["CC"])
        groups = {"1": [dict(row, precursor_rank=2)], "3": [row]}
        route, body, data = self.run_model("expand", payload, dict(result=groups))
        self.assertTrue(route.endswith("/expand-one/call-sync-without-token"))
        self.assertEqual((body["fast_filter_threshold"], body["banned_chemicals"]), (0.5, ["CC"]))
        self.assertEqual([r["rank"] for r in data], [1])
        self.assertEqual((data[0]["score"], data[0]["precursor_score"]), (0.3, FIRST["score"]))
        self.assertEqual((data[0]["cluster_id"], data[0]["plausibility"]), (3, None))

    def test_planners_preserve_duplicate_leaves_and_ignore_other_branches(self):
        raw = dict(result=dict(stats=dict(total_paths=1), uds=path_fixture()))
        opts = dict(filter_threshold=0.4, expansion_time=5, custom_buyables=["CO"],
                    banned_chemicals=["CC"], banned_reactions=["CC>>C"], sorting_metric="score")
        for action, planner in (("tree", "mcts"), ("tree_star", "retro-star")):
            route, body, data = self.run_model(action, dict(smiles=TARGET, options=opts), raw)
            self.assertTrue(route.endswith(f"/{planner}/call-sync-without-token"))
            expand = body["expand_one_options"]
            self.assertEqual((expand["filter_threshold"], expand["forbidden_molecules"],
                              expand["known_bad_reactions"]), (0.4, ["CC"], ["CC>>C"]))
            self.assertEqual(body["build_tree_options"]["custom_buyables"], ["CO"])
            self.assertTrue(body["enumerate_paths_options"]["score_trees"])
            path, = data["paths"]
            expected = TAHQ["mcts"]["data"]["paths"][2]
            self.assertEqual((path["depth"], path["precursor_cost"]), (2, expected["precursor_cost"]))
            self.assertEqual([s["depth"] for s in path["steps"]], [1, 2])
            for key in ("steps", "leaves"):
                for field in (("reaction", "plausibility") if key == "steps" else ("smiles", "price", "terminal")):
                    self.assertEqual([s[field] for s in path[key]], [s[field] for s in expected[key]])
        opts["use_fast_filter"] = False
        _, _, data = self.run_model("tree", dict(smiles=TARGET, options=opts), raw)
        self.assertTrue(all(s["plausibility"] is None for s in data["paths"][0]["steps"]))

    def test_path_analysis_uses_same_trees(self):
        payload = dict(uds=path_fixture(), options=dict(cluster_trees=True, cluster_method="kmeans"))
        result = dict(scores=[0.3], clusters=[0], encoded_trees=[[1]])
        _, rank, data = self.run_model("rank_paths", payload, dict(result=result))
        self.assertEqual(data, dict(scores=[0.3], clusters=[0]))
        self.assertEqual((rank["clustering"], rank["cluster_method"]), (True, "kmeans"))
        _, pmi, data = self.run_model("pmi", payload, dict(result=[123]))
        self.assertEqual(data, dict(pmis=[123]))
        self.assertEqual(pmi["trees"], rank["trees"])
        root, = pmi["trees"]
        first, = root["children"]
        self.assertTrue(root["is_chemical"] and first["is_reaction"])
        self.assertEqual([c["id"] for c in first["children"]], ["a", "mid"])

    def test_path_metadata_and_separate_starting_materials(self):
        uds = path_fixture()
        # The second search may stop at a user-supplied intermediate.
        uds["pathways"].append([e for e in uds["pathways"][0] if e["source"] in ("t", "r1")])
        uds["pathways_properties"].append(dict(depth=1, score=-3.1, cluster_id=0))
        raw = dict(result=dict(uds=uds, stats=dict(total_paths=2), result_id="example"))
        _, _, data = self.run_model("tree", dict(smiles=TARGET), raw)
        first, second = data["paths"]
        self.assertEqual(data["result_id"], "example")
        self.assertEqual((first["depth"], first["score"], first["cluster_id"]), (2, None, None))
        self.assertEqual((second["depth"], second["score"], second["cluster_id"]), (1, -3.1, 0))
        self.assertEqual(second["leaves"][-1],
                         dict(smiles=uds["uuid2smiles"]["mid"], price=None, terminal=None))

    def test_zero_step_buyable_target(self):
        root = "00000000-0000-0000-0000-000000000000"
        uds = dict(uuid2smiles={root: TARGET}, pathways=[[]],
                   node_dict={TARGET: dict(type="chemical", terminal=True, purchase_price=0)})
        _, _, data = self.run_model("tree", dict(smiles=TARGET), dict(result=dict(uds=uds)))
        path, = data["paths"]
        self.assertEqual((path["depth"], path["steps"]), (0, []))
        self.assertEqual(path["leaves"], [dict(smiles=TARGET, terminal=True, price=0)])

    def test_empty_and_inconsistent_path_data(self):
        raw = dict(result=dict(stats=dict(total_paths=0), uds=None))
        _, _, data = self.run_model("tree", dict(smiles=TARGET), raw)
        self.assertEqual(data["paths"], [])
        uds = path_fixture()
        edges, = uds["pathways"]
        for paths in ([], [[]] * 201, [edges + [edges[0]]], [edges[:-1]], [edges[-1:]],
                      [edges + [dict(source="c", target="t")]],
                      [edges + [dict(source="x", target="y"), dict(source="y", target="x")]],
                      [edges + [dict(source="r1", target="unknown")]]):
            with self.subTest(paths=paths), self.assertRaises(AskcosError):
                self.client.run("rank_paths", dict(uds=dict(uds, pathways=paths)))
        self.http.assert_called_once()

    def test_empty_or_invalid_responses_are_errors(self):
        for action, payload, raw in (
            ("tree", dict(smiles=TARGET), dict(result=dict(stats=dict(total_paths=1), uds={"pathways": []}))),
            ("scscore", dict(smiles="CC"), dict(status_code=500, message="failure Traceback secret", result=2)),
            ("buyables", dict(smiles=TARGET), dict(result=None)),
            ("history", dict(smiles=TARGET), {"as_product": 2}),
            ("fastsolv", dict(smiles=TARGET, solvent="O"), [{"Error Message": "failure"}]),
            ("atom_map", dict(reaction=RXN), {"result": [""]}),
        ):
            self.http.return_value = raw
            with self.subTest(action=action), self.assertRaises(AskcosError) as ctx:
                self.client.run(action, payload)
            self.assertNotIn("secret", str(ctx.exception))


class LocalTransportTests(unittest.TestCase):
    def test_only_loopback(self):
        for url in ("http://example.org:9100", "http://localhost:65536", "http://127.0.0.1:9100/path"):
            with self.assertRaises(AskcosError):
                Askcos(url)
        self.assertEqual(Askcos("http://localhost:9100/").base_url, "http://127.0.0.1:9100")

    @patch("askcos_api.http.client.HTTPConnection")
    def test_redirects_nonfinite_values_and_timeouts(self, connection):
        reply = connection.return_value.getresponse.return_value
        for status, content in ((302, b"{}"), (422, b"{}"), (200, b'{"result":NaN}'), (200, b'not json')):
            reply.status, reply.read.return_value = status, content
            with self.assertRaises(AskcosError):
                Askcos().run("scscore", {"smiles": "CC"})
        connection.return_value.getresponse.side_effect = TimeoutError()
        with self.assertRaises(AskcosError):
            Askcos().run("scscore", {"smiles": "CC"})
        self.assertEqual(connection.call_count, 5)
        self.assertEqual(connection.return_value.close.call_count, 5)


if __name__ == "__main__":
    unittest.main()
