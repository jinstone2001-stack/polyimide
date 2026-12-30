"""Run ASKCOS model checks, or recheck saved responses read-only with --offline."""
import base64
from collections import Counter
from datetime import datetime, timezone
import json
import math
import re
import sys
import threading
import time
from urllib.error import HTTPError
from urllib.request import Request, build_opener, ProxyHandler
from server import create_server, ROOT
from askcos_api import ACTIONS, RETRO_MODELS, FORWARD_MODELS, _normalize

try:
    from rdkit import Chem
except ImportError:
    Chem = None

M = json.loads((ROOT/'model.json').read_bytes())
C = json.loads((ROOT/'chemistry.json').read_bytes())
A = M['DA'][9]['s']
D = M['DI'][49]['s']
aspirin = "CC(=O)Oc1ccccc1C(=O)O"
rx = dict(reactants="CC(=O)OC(C)=O.O=C(O)c1ccccc1O", products=aspirin)
pspi = dict(reactants=A+'.'+D, products=C['models'][9][49])
impurity = dict(reactants="Oc1ccc(Br)cc1.Sc1cccc(Br)c1")
amine = "CN(C)CCOC(c1ccccc1)c1ccccc1"
sel = "CC(COc1n[nH]cc1)C.CC(C)(OC(c1c(Cl)nc(Cl)cc1)=O)C>>CC(OC(c1ccc(n2ccc(OCC(C)C)n2)nc1Cl)=O)(C)C"
tree_options = dict(expansion_time=5, max_depth=5, max_paths=4)
cases = {
    'canonicalize': {'smiles': A},
    'buyables': {'smiles': A}, 'history': {'smiles': A}, 'scscore': {'smiles': D},
    'complexity': {'smiles': A}, 'expand': {'smiles': D, 'options': {'return_reacting_atoms': True}},
    'tree': {'smiles': D, 'options': tree_options},
    'feasibility': pspi,
    'forward': rx, 'conditions': rx, 'atom_map': rx,
    'classification': rx, 'site_selectivity': {'smiles': 'Cc1ccccc1'},
    'selectivity': {'reaction': sel}, 'impurity': impurity,
    'descriptors': {'smiles': 'CCO'}, 'qm': {'smiles':'Cc1ccccc1'},
    'value': {'smiles': amine}, 'tree_star': {'smiles':amine, 'options':tree_options},
    'rank_paths': {}, 'pmi': {}, 'analogs': {'reactions':[rx['reactants']+'>>'+aspirin]},
    'ocsr': {}, 'retro': {'smiles': D},
    **{a:dict(smiles='C(CCC(=O)O)CC(=O)O',solvent='CC(=O)O',temperature=298.15)
       for a in ['fastsolv','fusion','solubility']},
    **{'conditions.'+m:dict(**rx,options={'backend':m,'top_k':3}) for m in ['FP','GRAPH']},
    **{'atom_map.'+m:dict(**rx,options={'backend':m}) for m in ['wln','rxnmapper']},
    **{'selectivity.'+m:dict(reaction=sel,options={'backend':m}) for m in ['qm_gnn','qm_gnn_no_reagent']},
    **{'expand.'+m:dict(smiles=aspirin,options={'cluster_precursors':True,'cluster_method':m}) for m in ['hdbscan','kmeans','rxn_class']},
    'tree.score': dict(smiles=D,options={**tree_options,'score_trees':True,'cluster_trees':True}),
    **{'forward.'+b+'.'+m:dict(**rx,options={'backend':b,'model_name':m}) for b in FORWARD_MODELS for m in FORWARD_MODELS[b]},
    **{'retro.'+b+'.'+m:dict(smiles=aspirin,options={'backend':b,'model_name':m}) for b in RETRO_MODELS for m in RETRO_MODELS[b]},
    # Ortho-phthalic acid occurs in three source records of the local BKMS RetroSim example.
    'retro.exact_match.bkms.control': dict(smiles="O=C(O)c1ccccc1C(=O)O",
                                           options=dict(backend="exact_match", model_name="bkms")),
    **{'impurity.'+b+'.'+m:dict(**impurity, options=dict(backend=b, model_name=m))
       for b, models in FORWARD_MODELS.items() for m in models if (b, m) != ("wldn5", "pistachio")},
    'conditions.pspi': pspi, 'forward.pspi': pspi,
    'retro.pspi': dict(smiles=pspi['products']), 'expand.pspi': dict(smiles=pspi['products']),
}
assert set(ACTIONS) <= set(cases)
directory = ROOT / '_live'
http = build_opener(ProxyHandler({}))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def number(value, label, lo=-math.inf, hi=math.inf):
    check(type(value) in (float, int) and math.isfinite(value) and lo <= value <= hi,
          f"{label}: expected finite number in [{lo}, {hi}], got {value!r}")


def vector(values, label, size=None, lo=-math.inf, hi=math.inf):
    check(isinstance(values, list) and values and (size is None or len(values) == size),
          f"{label}: missing values or size mismatch (expected {size})")
    for value in values:
        number(value, label, lo, hi)


def canonical_smiles(value):
    mol = Chem.MolFromSmiles(value)
    check(mol is not None, "unreadable molecule")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def validate_mapping(mapped, payload):
    left, _, right = mapped.split(">")
    def atoms(side):
        pairs = re.findall(r"\[([A-Za-z][a-z]?)[^]]*?:(\d+)\]", side)
        by_id = {int(i): symbol.upper() for symbol, i in pairs}
        check(pairs and len(by_id) == len(pairs) and min(by_id) > 0, "missing or repeated atom maps")
        return by_id
    reactants, products = atoms(left), atoms(right)
    check(products.items() <= reactants.items(), "atom map not conserved across reaction")
    # The fixed aspirin example has 13 heavy atoms. Check the graph too when RDKit is installed.
    check(len(products) == 13, "incomplete aspirin atom map")
    if Chem:
        for actual, expected in ((left, payload['reactants']), (right, payload['products'])):
            check(canonical_smiles(actual) == canonical_smiles(expected), "mapping changed molecular identity")


def validate_tree(data, uds, payload):
    options = payload["options"]
    paths = data["paths"]
    check(len(paths) == len(uds["pathways"]) and 0 < len(paths) <= options["max_paths"],
          "expected at least one complete route and matching UDS paths")
    check(data["stats"]["total_paths"] >= len(paths), "path count exceeds search statistics")
    for path, edges in zip(paths, uds["pathways"]):
        steps, leaves = path["steps"], path["leaves"]
        check(steps and steps[0]["products"] == payload["smiles"], "route starts at wrong target")
        check(0 < path["depth"] == max(s["depth"] for s in steps) <= options["max_depth"], "wrong route depth")
        # Node IDs are per occurrence. A single precursor can occur twice in the same route.
        children = {e["source"] for e in edges}
        mapped = uds["uuid2smiles"]
        wanted = Counter(mapped[e["target"]] for e in edges if e["target"] not in children)
        check(leaves and Counter(x["smiles"] for x in leaves) == wanted, "terminal molecules differ from UDS")
        check(all(x["terminal"] is True for x in leaves), "unfinished route")
        for step in steps:
            check(step["reaction"] == step["reactants"] + ">>" + step["products"], "reaction mismatch")
            number(step["plausibility"], "step plausibility", 0, 1)
        if options.get("score_trees"):
            number(path["score"], "path score")
            number(path["cluster_id"], "cluster ID")


def validate(name, response, uds=None, archived=False):
    """Verify the model envelope, app conversion and properties of these particular inputs."""
    action = name.split(".")[0]
    payload = cases[name]
    options = payload.get("options", {})
    data = response["data"]
    if action == "canonicalize":
        check(data["smiles"] == A, "wrong canonical TAHQ")
        return "ok"
    check(response["action"] == action, "unexpected action")
    raw = response["raw"]
    expected = _normalize(action, raw, payload)
    if archived and action in ("retro", "expand"):
        # Early exports retained the ranking score only in raw.
        expected = [row if "precursor_score" in old else {k:v for k,v in row.items() if k != "precursor_score"}
                    for row, old in zip(expected, data, strict=True)]
    if action == "forward":
        if not archived:
            check(all("target_match" not in row for batch in raw["result"] for row in batch),
                  "web comparison leaked into raw predictions")
        expected = [dict(row, target_match=original["target_match"])
                    for row, original in zip(expected, data, strict=True)]
    check(data == expected, "app output does not match gateway response")
    if isinstance(data, list) and not data:
        # A successful empty batch is valid for exploratory models. Keep positive controls strict.
        if action in ("retro", "forward"):
            check(raw["result"] == [[]], "missing prediction batch")
        elif action == "expand":
            check(raw["result"] in ([], {}), "missing expansion")
        elif action == "conditions":
            check(raw["result"] == [] or raw["result"].get("predictions") == [], "missing conditions")
        else:
            raise ValueError("empty result for positive control")
        check(name not in {"retro", "retro.exact_match.bkms.control", "expand", "forward", "conditions"},
              "empty result for positive control")
        return "empty"

    if action in ("retro", "expand", "forward", "conditions", "classification", "selectivity"):
        check(isinstance(data, list) and len(data) <= options.get("top_k", 10), "invalid prediction count")
        for rank, row in enumerate(data, 1):
            check(row["rank"] == rank, "unexpected prediction order")
            if action in ("forward", "conditions", "retro", "expand"):
                number(row["score"], "model score")
    if action == "buyables":
        for row in data:
            check(row["smiles"] == A and row["similarity"] == 1 and row["source"], "wrong TAHQ catalog match")
            number(row["ppg"], "catalog price", 0)
    elif action == "history":
        for key in ("as_reactant", "as_product"):
            check(type(data[key]) is int and data[key] >= 0, "invalid history count")
    elif action == "scscore":
        number(data["score"], "SCScore", 1, 5)
    elif action == "complexity":
        check(data["smiles"] == A, "wrong complexity target")
        for key in ("sascore", "scscore", "bertz", "balan", "spatial"):
            number(data[key], key, 0)
    elif action in ("retro", "expand"):
        for row in data:
            check(row["reactants"] and row["products"] == payload["smiles"] and
                  row["reaction"] == row["reactants"] + ">>" + row["products"], "wrong retro target")
            if action == "expand":
                number(row["plausibility"], "plausibility", 0, 1)
                if options.get("cluster_precursors"):
                    number(row["cluster_id"], "cluster ID")
        if options.get("return_reacting_atoms"):
            check(any(r["mapped_smiles"] and r["reacting_atoms"] for r in data), "unmapped expansion")
    elif action in ("tree", "tree_star"):
        validate_tree(data, raw["result"]["uds"], payload)
    elif action in ("pmi", "rank_paths"):
        key = "pmis" if action == "pmi" else "scores"
        vector(data[key], key, len(uds["pathways"]), 0 if action == "pmi" else -math.inf)
    elif action == "analogs":
        check(type(data["count"]) is int and data["count"] >= 0, "invalid analog count")
        if data["count"] == 0:
            return "empty"
    elif action == "feasibility":
        check(data["outcome"]["smiles"] == pspi["products"], "wrong imide product")
        number(data["prob"], "fast-filter probability", 0, 1)
        number(data["score"], "fast-filter score", 0, 1)
    elif action == "forward":
        target = payload["products"]
        for row in data:
            number(row["prob"], "product probability", 0, 1)
            number(row["mol_wt"], "molecular weight", 0)
            check(row["outcome"] and type(row["target_match"]) is bool, "invalid product comparison")
            if Chem or row["outcome"] == target:
                same = row["outcome"] == target or canonical_smiles(row["outcome"]) == canonical_smiles(target)
                check(row["target_match"] == same, "wrong product match")
        if name == "forward":
            check(data[0]["target_match"] and data[0]["outcome"] == aspirin, "aspirin control missing")
    elif action == "conditions":
        for row in data:
            check(isinstance(row["agents"], list), "missing agents")
            if options.get("backend") in ("FP", "GRAPH"):
                number(row["temperature"], "temperature")
                check(all(a["smi_or_name"] for a in row["agents"]), "invalid agents")
            else:
                check(row["temperature"] and row["reactant_amounts"] and
                      isinstance(row["agent_amounts"], list), "missing QUARC conditions")
    elif action == "atom_map":
        validate_mapping(data["mapped_smiles"], payload)
    elif action == "classification":
        for row in data:
            check(row["reaction_name"] and row["reaction_classname"], "missing reaction class")
            number(row["prediction_certainty"], "certainty", 0, 1)
    elif action == "selectivity":
        for row in data:
            check(row["smiles"], "missing isomer")
            number(row["prob"], "selectivity", 0, 1)
    elif action == "site_selectivity":
        for row in data:
            check(row["smiles"] == payload["smiles"] and row["task"], "missing toluene task")
            vector(row["atom_scores"], "site selectivity", 7, 0, 1)
    elif action == "impurity":
        for row in data["predict_normal"]:
            check(row["outcome"], "missing primary product")
            number(row["score"], "primary score")
        for row in data["predict_expand"]:
            check(row["prd_smiles"] and row["modes_name"], "missing impurity")
            number(row["avg_insp_score"], "impurity score", 0, 1)
        if not data["predict_expand"]:
            check(name != "impurity", "empty impurity control")
            return "empty"
    elif action in ("descriptors", "qm"):
        check(data["smiles"] == payload["smiles"], "wrong descriptor target")
        if action == "qm":
            vector(data["npa charge (e)"], "toluene charges", 15)
            number(data["dipole moment (debye)"], "dipole moment", 0)
        else:
            vector(data["partial_charge"], "ethanol charges", 9)
            vector(data["bond_length"], "ethanol bonds", 8)
    elif action == "value":
        vector(data["values"], "value network", 1)
    elif action in ("solubility", "fusion", "fastsolv"):
        check((data["Solute"], data["Solvent"], data["Temp"]) ==
              (payload["smiles"], payload["solvent"], payload["temperature"]), "wrong solubility inputs")
        if action == "solubility":
            number(float(data["logST (method1) [log10(mol/L)]"]), "logST")
        else:
            number(data["st_1"], "solubility", 0)
            number(data["log_st_1"], "log solubility")
            number(data["uncertainty" if action == "fastsolv" else "MP_pred"], "model metric", 0)
    elif action == "ocsr":
        check(data["smiles"] == aspirin and "M  END" in data["molfile"], "aspirin recognition failed")
        number(data["confidence"], "recognition confidence", 0, 1)
    else:
        raise ValueError("No checks defined for " + action)
    return "ok"


def saved(name):
    report = json.loads((directory / (name + ".json")).read_bytes())
    check(report["name"] == name and report.get("ok") is True, report.get("error", "invalid saved report"))
    return report


def offline(selected):
    if not selected:
        raise SystemExit("No saved responses in _live")
    if not Chem:
        print("RDKit unavailable: checking atom IDs, elements and literal matches only.")
    errors, empty = [], []
    for name in selected:
        try:
            uds = None
            if name in ("rank_paths", "pmi"):
                tree = saved("tree")
                validate("tree", tree, archived=True)
                uds = tree["raw"]["result"]["uds"]
            if validate(name, saved(name), uds, archived=True) == "empty":
                empty.append(name)
        except Exception as exc:
            print(name, type(exc).__name__, str(exc)[:250])
            errors.append(name)
    print(f"{len(selected)-len(errors)}/{len(selected)} saved checks passed. Valid empty results: {empty}")
    if errors:
        raise SystemExit(1)


def run(server, selected):
    directory.mkdir(exist_ok=True)
    base = f"http://127.0.0.1:{server.server_port}"
    def call(action, payload):
        req = Request(base+'/api/run',json.dumps({'action':action,'payload':payload}).encode(),
                      {'Content-Type':'application/json','X-PSPI':'1'})
        try:
            with http.open(req, timeout=480) as r:
                return json.load(r)
        except HTTPError as e:
            raise ValueError(json.load(e)['error']) from e

    errors=[]
    for name in selected:
        payload = dict(cases[name])
        action = name.split('.')[0]
        start = time.monotonic()
        report={'name':name, 'time':datetime.now(timezone.utc).isoformat()}
        print('running',name,flush=True)
        try:
            if action in ('rank_paths','pmi'):
                prior=directory/'tree.json'
                tree=json.loads(prior.read_bytes()) if prior.exists() else {}
                if not tree.get('ok'):
                    tree=call('tree',cases['tree'])
                validate('tree', tree, archived=True)
                payload['uds']=tree['raw']['result']['uds']
            if action=='ocsr':
                with http.open(base+'/api/draw?s=CC%28%3DO%29Oc1ccccc1C%28%3DO%29O', timeout=12) as r:
                    png=r.read()
                check(png.startswith(b'\x89PNG'), "not a PNG structure")
                payload['image']=base64.b64encode(png).decode()
            res=call(action,payload)
            report.update(res)
            data=res['data']
            report.update(ok=True, validation=validate(name, res, payload.get('uds')))
            if action in ('tree','tree_star'):
                print('paths',len(data['paths']),flush=True)
            elif report['validation'] == 'empty':
                print('EMPTY',name,flush=True)
        except Exception as e:
            errors.append(name)
            report.update(ok=False,error=str(e)[:450])
        finally:
            report['seconds']=round(time.monotonic()-start,2)
            (directory/(name+'.json')).write_text(json.dumps(report,ensure_ascii=False), encoding='utf-8')
            print(name,report['seconds'],str(report.get('data',report.get('error')))[:170],flush=True)
            server.services.release()
    if errors:
        print("Failed:", errors)
        sys.exit(1)


if __name__=='__main__':
    replay = '--offline' in sys.argv[1:]
    selected = [key for key in sys.argv[1:] if key != '--offline']
    if not set(selected)<=cases.keys(): raise SystemExit('Unknown test name')
    if replay:
        offline(selected or [key for key in cases if (directory / (key + '.json')).is_file()])
        raise SystemExit(0)
    selected = selected or list(cases)
    with create_server(0) as server:
        thread=threading.Thread(target=server.serve_forever,daemon=True)
        thread.start()
        try: run(server,selected)
        finally:
            server.shutdown()
            server.services.release()
