"""Local ASKCOS v2 client. All requests use fixed loopback routes, without credentials."""
import base64
import http.client
import json
import re
from urllib.parse import urlencode


class AskcosError(Exception):
    """An input, transport or model error suitable for display in the UI."""


RETRO_MODELS = {
    "template_relevance": ("reaxys", "pistachio", "pistachio_ringbreaker",
                           "bkms_metabolic", "reaxys_biocatalysis"),
    "exact_match": ("USPTO_FULL", "bkms"),
    "retrosim": ("USPTO_FULL", "bkms"),
    "template_enumeration": ("USPTO_50k", "retrobiocat"),
    "augmented_transformer": ("pistachio_23Q3", "USPTO_FULL"),
    "graph2smiles": ("pistachio_23Q3", "USPTO_FULL"),
}
FORWARD_MODELS = {
    "wldn5": ("pistachio", "uspto_500k"),
    "graph2smiles": ("pistachio_23Q3", "USPTO_STEREO"),
    "augmented_transformer": ("pistachio_23Q3", "USPTO_STEREO"),
}
# Default service names are Docker container names. The gateway uses four aliases.
MODULE_NAMES = {
    "tree_search_expand_one": "expand_one", "tree_search_mcts": "mcts",
    "tree_search_retro_star": "retro_star", "reaction_classification": "reaction_class",
}
MODULES = {
    "buyables": (), "history": (), "retro": (), "expand": ("expand_one", "scscore"),
    "tree": ("expand_one", "scscore", "mcts"),
    "tree_star": ("expand_one", "scscore", "retro_star", "value_network"),
    "scscore": ("scscore",), "complexity": ("scscore", "molecular_complexity"),
    "feasibility": ("fast_filter",), "forward": (), "conditions": (), "atom_map": (),
    "classification": ("reaction_class",), "selectivity": ("general_selectivity",),
    "site_selectivity": ("site_selectivity",), "impurity": ("impurity_predictor", "fast_filter"),
    "qm": ("qm_descriptors",), "descriptors": ("descriptors",), "value": ("value_network",),
    "solubility": ("solubility",), "fastsolv": ("fastsolv",),
    "fusion": ("solubility_fusion_cycle",), "rank_paths": ("pathway_ranker",),
    "pmi": ("context_quarc", "pmi_calculator"), "analogs": ("count_analogs", "fast_filter"),
    "ocsr": ("ocsr_molscribe",),
}
ACTIONS = tuple(MODULES)
RETRO = ("retro", "expand", "tree", "tree_star")
TREES = ("tree", "tree_star")
MAPPERS = ("indigo", "rxnmapper", "wln")


def _choice(opts, key, allowed):
    value = opts.get(key, next(iter(allowed)))
    if not isinstance(value, str) or value not in allowed:
        raise AskcosError(f"{key} 선택값을 확인해 주세요. 가능 항목은 {', '.join(allowed)}입니다.")
    return value


def _num(opts, key, default, lo, hi):
    value = opts.get(key, default)
    types = (int,) if isinstance(default, int) else (int, float)
    if type(value) not in types or not lo <= value <= hi:
        raise AskcosError(f"{key} 값은 {lo} ~ {hi} 범위의 숫자여야 합니다.")
    return value


def _flag(opts, key, default=False):
    value = opts.get(key, default)
    if type(value) is not bool:
        raise AskcosError(f"{key} 값은 true 또는 false여야 합니다.")
    return value


def _smiles(value, optional=False):
    if optional and value in (None, ""):
        return ""
    if not isinstance(value, str) or not (1 <= len(value.strip()) <= 2048):
        raise AskcosError("길이 1~2048의 SMILES를 입력해 주세요.")
    value = value.strip()
    if "*" in value or re.search(r"\[(?:\d+)?#0\b", value):
        raise AskcosError("반복단위 연결점(*)은 분석할 수 없습니다. 이무수물 또는 디아민을 선택하세요.")
    if not value.isascii() or not value.isprintable() or re.search(r'[\s><|"]', value):
        raise AskcosError("SMILES에 공백이나 유효하지 않은 구분자가 포함되어 있습니다.")
    return value


def _reaction_parts(value):
    if not isinstance(value, str) or value.count(">") != 2:
        raise AskcosError("반응 SMILES는 반응물>>생성물 또는 반응물>시약>생성물 형태여야 합니다.")
    left, agents, right = value.split(">")
    return _smiles(left), _smiles(agents, optional=True), _smiles(right)


def _smiles_list(opts, key, reactions=False):
    items = opts.get(key, [])
    if not isinstance(items, list) or len(items) > 100:
        raise AskcosError(f"{key}에는 최대 100개의 SMILES 목록을 사용하세요.")
    return [">".join(_reaction_parts(s)) if reactions else _smiles(s) for s in items]


def _options(action, payload):
    if not isinstance(action, str) or action not in MODULES:
        raise AskcosError("지원하지 않는 ASKCOS 작업입니다.")
    if not isinstance(payload, dict) or not isinstance(payload.get("options", {}), dict):
        raise AskcosError("요청과 옵션은 JSON 객체여야 합니다.")
    return payload.get("options", {})


def required_modules(action, payload=None):
    """Resolve dependencies only from the fixed configuration, never from user strings."""
    o = _options(action, {} if payload is None else payload)
    mods = list(MODULES[action])
    if action in RETRO:
        backend = _choice(o, "backend", RETRO_MODELS)
        _choice(o, "model_name", RETRO_MODELS[backend])
        mods.append("retro_" + backend)
        if action != "retro":
            if _flag(o, "use_fast_filter", True):
                mods.append("fast_filter")
            if _flag(o, "cluster_precursors"):
                mods.append("cluster")
                if o.get("cluster_method") == "rxn_class":
                    mods.append("reaction_class")
            if (_flag(o, "return_reacting_atoms") or _flag(o, "extract_template")
                    or _flag(o, "selectivity_check")):
                mods.append("atom_map_" + _choice(o, "atom_map_backend", MAPPERS))
            if action in TREES and (_flag(o, "score_trees") or _flag(o, "cluster_trees")
                                    or o.get("sorting_metric") == "score"):
                mods.append("pathway_ranker")
    if action in ("forward", "impurity"):
        backend = _choice(o, "backend", FORWARD_MODELS)
        _choice(o, "model_name", FORWARD_MODELS[backend])
        mods.append("forward_" + backend)
    if action in ("atom_map", "selectivity", "impurity", "analogs"):
        key = "backend" if action == "atom_map" else "atom_map_backend"
        mods.append("atom_map_" + _choice(o, key, MAPPERS))
    if action == "selectivity" and o.get("backend", "gnn") != "gnn":
        mods.append("descriptors")
    if action == "conditions":
        method = _choice(o, "backend", ("quarc", "FP", "GRAPH"))
        mods.append("context_quarc" if method == "quarc" else "context_recommender")
    return mods


def _retro_request(action, smiles, o):
    backend = _choice(o, "backend", RETRO_MODELS)
    model = _choice(o, "model_name", RETRO_MODELS[backend])
    opts = dict(max_num_templates=_num(o, "max_num_templates", 100, 1, 5000),
                max_cum_prob=_num(o, "max_cum_prob", .995, .001, 1),
                top_k=_num(o, "top_k", 10, 1, 100), threshold=_num(o, "threshold", .3, 0, 1))
    if action == "retro":
        return "retro/controller/call-sync", dict(smiles=[smiles], backend=backend, model_name=model, **opts)
    expand = dict(
        retro_backend_options=[dict(retro_backend=backend, retro_model_name=model, **opts)],
        use_fast_filter=_flag(o, "use_fast_filter", True),
        retro_rerank_backend=_choice(o, "retro_rerank_backend", ("relevance_heuristic", "scscore")),
        cluster_precursors=_flag(o, "cluster_precursors"),
        cluster_setting={"cluster_method": _choice(o, "cluster_method", ("hdbscan", "kmeans", "rxn_class"))},
        atom_map_backend=_choice(o, "atom_map_backend", MAPPERS),
        extract_template=_flag(o, "extract_template"),
        return_reacting_atoms=_flag(o, "return_reacting_atoms"),
        selectivity_check=_flag(o, "selectivity_check"),
    )
    threshold = _num(o, "filter_threshold", .75, 0, 1)
    banned = _smiles_list(o, "banned_chemicals")
    reactions = _smiles_list(o, "banned_reactions", reactions=True)
    if action == "expand":
        expand.update(banned_chemicals=banned, banned_reactions=reactions, fast_filter_threshold=threshold)
        return "tree-search/expand-one/call-sync-without-token", dict(smiles=smiles, **expand)
    expand.update(forbidden_molecules=banned, known_bad_reactions=reactions,
                  template_count=opts["max_num_templates"], max_cum_template_prob=opts["max_cum_prob"],
                  filter_threshold=threshold)
    build = dict(expansion_time=_num(o, "expansion_time", 15, 1, 300),
                 max_branching=_num(o, "max_branching", 15, 1, 100),
                 max_depth=_num(o, "max_depth", 5, 1, 15),
                 return_first=_flag(o, "return_first"),
                 custom_buyables=_smiles_list(o, "custom_buyables"))
    if o.get("max_ppg") is not None:
        build.update(max_ppg_logic="and", max_ppg=_num(o, "max_ppg", 0., 0, 1e9))
    metric = _choice(o, "sorting_metric", ("plausibility", "number_of_starting_materials",
                                           "number_of_reactions", "score"))
    cluster = _flag(o, "cluster_trees")
    paths = dict(path_format="json", json_format="nodelink", validate_paths=True,
                 max_paths=_num(o, "max_paths", 10, 1, 200), sorting_metric=metric,
                 score_trees=_flag(o, "score_trees") or cluster or metric == "score",
                 cluster_trees=cluster, paths_only=False)
    planner = "mcts" if action == "tree" else "retro-star"
    return f"tree-search/{planner}/call-sync-without-token", dict(
        smiles=smiles, expand_one_options=expand, build_tree_options=build, enumerate_paths_options=paths)


def _request(action, payload):
    o = _options(action, payload)
    if action in ("rank_paths", "pmi"):
        trees = _path_trees(payload.get("uds"))
        if not trees:
            raise AskcosError("경로 분석에는 하나 이상의 완성 경로가 필요합니다.")
        if action == "pmi":
            return "pmi-calculator/call-sync", {"trees": trees}
        return "pathway-ranker/call-sync", dict(
            trees=trees, clustering=_flag(o, "cluster_trees"),
            cluster_method=_choice(o, "cluster_method", ("hdbscan", "kmeans")))
    if action == "analogs":
        reactions = _smiles_list(payload, "reactions", reactions=True)
        if not reactions:
            raise AskcosError("유사체 계산에 사용할 반응을 선택하세요.")
        return "count-analogs/call-sync", dict(
            reaction_smiles=reactions, atom_map_backend=_choice(o, "atom_map_backend", MAPPERS),
            min_plausibility=_num(o, "min_plausibility", .1, 0, 1))
    if action == "ocsr":
        image = payload.get("image")
        if not isinstance(image, str) or len(image) > 8_000_000:
            raise AskcosError("이미지를 6 MB 이하의 PNG 또는 JPEG로 선택하세요.")
        encoded = re.sub(r"^data:image/(?:png|jpeg);base64,", "", image)
        try:
            header = base64.b64decode(encoded, validate=True)[:8]
        except ValueError:
            header = b""
        if not header.startswith((b"\x89PNG\r\n\x1a\n", b"\xff\xd8\xff")):
            raise AskcosError("PNG 또는 JPEG 형식을 확인하세요.")
        return "ocsr/molscribe/call-sync", {"image": encoded}
    if action in ("forward", "feasibility", "conditions", "classification", "atom_map", "selectivity", "impurity"):
        return _reaction_request(action, payload, o)
    s = _smiles(payload.get("smiles"))
    if action in RETRO:
        return _retro_request(action, s, o)
    if action == "buyables":
        return "buyables/search", dict(q=s, sim_threshold=1, regex=False, canonicalize=True,
                                        isomeric_smiles=True, returnLimit=100)
    if action == "history":
        return "historian/lookup-smiles?" + urlencode({"smiles": s}), []
    if action == "complexity":
        return "molecular-complexity/call-sync", dict(
            smiles=s, complexity_metrics=["sascore", "scscore", "bertz", "balan", "spatial"])
    if action in ("scscore", "descriptors"):
        return action + "/call-sync", {"smiles": s}
    if action in ("site_selectivity", "qm", "value"):
        path = {"site_selectivity": "site-selectivity", "qm": "qm-descriptors", "value": "value-network"}[action]
        return path + "/call-sync", {"smiles": [s]}
    if action in ("fastsolv", "fusion", "solubility"):
        solvent = _smiles(payload.get("solvent"))
        temp = _num(payload, "temperature", 298.15, .01, 999.99)
        if action == "solubility":
            return "solubility/batch/call-sync", {"task_list": [dict(solute=s, solvent=solvent, temp=temp)]}
        path = "fastsolv" if action == "fastsolv" else "solubility/fusion-cycle"
        return path + "/call-sync", dict(solute_smiles=[s], solvent_smiles=[solvent], temperature=[temp])
    raise AskcosError("지원하지 않는 ASKCOS 작업입니다.")


def _reaction_request(action, payload, o):
    solvent = _smiles(payload.get("solvent"), optional=True)
    reagents = _smiles(payload.get("reagents"), optional=True)
    if payload.get("reaction"):
        left, agents, right = _reaction_parts(payload["reaction"])
        reagents = reagents or agents
    else:
        left = _smiles(payload.get("reactants"))
        right = _smiles(payload.get("products"), optional=action in ("forward", "impurity"))
    reaction = f"{left}>{reagents}>{right}"
    if action == "feasibility":
        return "fast-filter/call-sync", {"smiles": [left, right]}
    if action == "atom_map":
        return "atom-map/controller/call-sync", dict(smiles=[reaction], backend=_choice(o, "backend", MAPPERS))
    if action == "selectivity":
        return "general-selectivity/controller/call-sync", dict(
            smiles=reaction, backend=_choice(o, "backend", ("gnn", "qm_gnn", "qm_gnn_no_reagent")),
            atom_map_backend=_choice(o, "atom_map_backend", MAPPERS),
            mapped=_flag(o, "mapped"), all_outcomes=_flag(o, "all_outcomes"))
    n = _num(o, "top_k", 10, 1, 100)
    if action == "classification":
        return "reaction-classification/call-sync", dict(smiles=[reaction], num_results=n)
    if action == "conditions":
        model = _choice(o, "backend", ("quarc", "FP", "GRAPH"))
        if model == "quarc":
            return "context/quarc/single-query/call-sync", dict(
                reactants=left, products=right, reagents=[reagents] if reagents else [], num_results=n)
        return f"context-recommender/v2/condition/{model}/call-sync", dict(
            smiles=f"{left}>>{right}", reagents=reagents.split(".") if reagents else [], n_conditions=n)
    backend = _choice(o, "backend", FORWARD_MODELS)
    model = _choice(o, "model_name", FORWARD_MODELS[backend])
    if action == "forward":
        return "forward/controller/call-sync", dict(
            smiles=[left], reagents=reagents, solvent=solvent, backend=backend, model_name=model)
    return "impurity-predictor/call-sync", dict(
        rct_smi=left, prd_smi=right, rea_smi=reagents, sol_smi=solvent,
        predictor_backend=backend, predictor_model_name=model,
        topn_outcome=_num(o, "topn_outcome", 3, 1, 20),
        insp_threshold=_num(o, "insp_threshold", .2, 0, 1),
        atom_map_backend=_choice(o, "atom_map_backend", MAPPERS))


def _path_trees(uds):
    """Rebuild only the edges of each complete UDS path; graph also contains unsolved branches."""
    if not isinstance(uds, dict) or not isinstance(uds.get("pathways"), list):
        raise AskcosError("ASKCOS UDS 경로 정보가 없습니다.")
    if len(uds["pathways"]) > 200:
        raise AskcosError("한 번에 최대 200개 경로를 분석할 수 있습니다.")
    trees = []
    for edges in uds["pathways"]:
        if not isinstance(edges, list) or len(edges) > 2000:
            raise AskcosError("경로의 간선 수나 형식을 확인하세요.")
        children, seen = {}, set()
        try:
            for edge in edges:
                a, b = edge["source"], edge["target"]
                if not isinstance(a, str) or not isinstance(b, str) or b in seen:
                    raise AskcosError("경로에 중복된 노드가 있습니다.")
                seen.add(b)
                children.setdefault(a, []).append(b)
            roots = children.keys() - seen
            if not edges:
                roots = {"00000000-0000-0000-0000-000000000000"}
            if len(roots) != 1:
                raise AskcosError("경로의 시작 물질을 식별할 수 없습니다.")
            visited = set()

            def build(uid, level=0):
                if uid in visited or level > 64:
                    raise AskcosError("경로에 순환이 있거나 너무 깊습니다.")
                visited.add(uid)
                smi = uds["uuid2smiles"][uid]
                node = uds["node_dict"][smi]
                kind = "reaction" if level % 2 else "chemical"
                if node.get("type") != kind:
                    raise AskcosError("ASKCOS UDS 노드 종류가 유효하지 않습니다.")
                kids = [build(i, level + 1) for i in children.get(uid, [])]
                out = {"id": uid, "smiles": smi, "is_" + kind: True, "children": kids}
                if kind == "chemical":
                    _smiles(smi)
                    out.update(ppg=node.get("purchase_price", node.get("ppg")), terminal=node.get("terminal"))
                else:
                    _reaction_parts(smi)
                    if not kids:
                        raise AskcosError("반응에 전구체가 없습니다.")
                    out.update(plausibility=node.get("plausibility"), rxn_score_from_model=node.get("rxn_score_from_model"))
                return out
            trees.append(build(next(iter(roots))))
            if len(visited) != len(edges) + 1:
                raise AskcosError("경로에 연결되지 않은 노드가 있습니다.")
        except (KeyError, TypeError, AttributeError) as e:
            raise AskcosError("ASKCOS UDS 노드와 경로 연결이 일치하지 않습니다.") from e
    return trees


def _tree_data(result, use_filter):
    uds = result.get("uds")
    stats = result.get("stats") or {}
    if uds is None and stats.get("total_paths") == 0:
        uds = {"pathways": []}
    paths = []
    for i, tree in enumerate(_path_trees(uds)):
        props = uds.get("pathways_properties") or []
        steps, leaves = [], []

        def visit(node, depth=0):
            if node.get("is_reaction"):
                left, _, right = _reaction_parts(node["smiles"])
                steps.append(dict(reaction=node["smiles"], reactants=left, products=right,
                                  plausibility=node["plausibility"] if use_filter else None,
                                  score=node["rxn_score_from_model"], depth=depth // 2 + 1))
            elif not node["children"]:
                leaves.append(dict(smiles=node["smiles"], price=node["ppg"], terminal=node["terminal"]))
            for child in node["children"]:
                visit(child, depth + 1)
        visit(tree)
        props_i = props[i] if i < len(props) else {}
        paths.append(dict(depth=props_i.get("depth", max((s["depth"] for s in steps), default=0)),
                          precursor_cost=props_i.get("precursor_cost"), score=props_i.get("score"),
                          cluster_id=props_i.get("cluster_id"), steps=steps, leaves=leaves))
    if not paths and stats.get("total_paths"):
        raise AskcosError("ASKCOS가 경로 수만 반환했습니다. 실제 경로 데이터를 확인할 수 없습니다.")
    return dict(stats=stats, paths=paths, result_id=result.get("result_id"))


def _retro_data(action, result, smiles, o):
    if action == "retro":
        rows = result[0] if result else []
    elif isinstance(result, dict):
        rows = [entry for group in result.values() for entry in (group if isinstance(group, list) else [group])]
        rows.sort(key=lambda row: row.get("precursor_rank") or float("inf"))
    else:
        rows = result
    output = []
    for item in rows[:o.get("top_k", 10)]:
        reaction = item.get("reaction_properties") or {}
        props = item.get("precursor_properties") or {}
        left = item["outcome"]
        score = item.get("average_model_score", item.get("model_score"))
        # ASKCOS uses the placeholder 1.0 if filtering is disabled.
        plausibility = reaction.get("plausibility") if o.get("use_fast_filter", True) else None
        output.append(dict(
            rank=item.get("precursor_rank", len(output) + 1), reactants=left, products=smiles,
            reaction=reaction.get("canonical_reaction_smiles") or f"{left}>>{smiles}",
            score=score, precursor_score=item.get("precursor_score"),
            plausibility=plausibility, prices=props.get("precursor_prices", {}),
            scscore=props.get("scscore"), metadata=item.get("model_metadata", []),
            template=item.get("template"), cluster_id=reaction.get("cluster_id"),
            cluster_name=reaction.get("cluster_name"), mapped_smiles=reaction.get("mapped_smiles"),
            reacting_atoms=reaction.get("reacting_atoms")))
    return output


def _normalize(action, raw, payload):
    if isinstance(raw, dict) and raw.get("status_code", 200) != 200:
        reason = str(raw.get("message", "")).split("Traceback")[0].strip()
        raise AskcosError(f"{action} 모델 오류 · {reason[:240] or '입력 구조와 서비스 상태를 확인하세요.'}")
    o = payload.get("options", {})
    if action == "history":
        if not isinstance(raw, dict) or not {"as_reactant", "as_product"} <= raw.keys():
            raise AskcosError("반응 이력 응답을 확인할 수 없습니다.")
        return raw
    if action in ("fastsolv", "fusion", "solubility"):
        if not isinstance(raw, list) or not raw:
            raise AskcosError("용해도 모델이 결과를 반환하지 않았습니다.")
        if raw[0].get("Error Message"):
            raise AskcosError("용해도 계산 오류 · " + str(raw[0]["Error Message"])[:240])
        return raw[0]
    if not isinstance(raw, dict) or raw.get("result") is None:
        if action == "ocsr":
            raise AskcosError("이미지의 화학 구조를 판독하지 못했습니다.")
        raise AskcosError(f"{action} 결과가 없습니다. 서비스 상태와 입력을 확인하세요.")
    r = raw["result"]
    if action in TREES:
        return _tree_data(r, o.get("use_fast_filter", True))
    if action in ("retro", "expand"):
        return _retro_data(action, r, payload["smiles"], o)
    if action == "scscore":
        return {"score": r}
    if action == "conditions":
        return r["predictions"] if isinstance(r, dict) else [dict(v, rank=i) for i, v in enumerate(r, 1)]
    if action == "atom_map":
        if not r or not r[0]:
            raise AskcosError("반응 원자 매핑에 실패했습니다.")
        return {"mapped_smiles": r[0]}
    if action == "forward":
        return [dict(row) for row in r[0][:o.get("top_k", 10)]] if r else []
    if action == "site_selectivity":
        return r[0] if r else []
    if action == "qm":
        return r[0]
    if action == "value":
        return {"values": r[0]}
    if action == "pmi":
        return {"pmis": r}
    if action == "rank_paths":
        return {"scores": r["scores"], "clusters": r.get("clusters")}
    if action == "analogs":
        return {"count": r}
    return r


def _http(port, path, data, timeout):
    # Direct HTTPConnection never uses system proxies or follows a redirect.
    c = http.client.HTTPConnection("127.0.0.1", port, timeout=timeout)
    try:
        body = json.dumps(data, allow_nan=False).encode() if data is not None else None
        c.request("POST" if body else "GET", path, body, {"Content-Type": "application/json"})
        response = c.getresponse()
        if response.status != 200:
            hint = "입력 형식을 확인하세요." if response.status in (400, 422) else "모델과 API 상태를 확인하세요."
            raise AskcosError(f"ASKCOS HTTP {response.status} · {hint}")
        limit = 32 * 1024 * 1024
        stream = response.read(limit + 1)
        if len(stream) > limit:
            raise AskcosError("응답이 너무 큽니다. 경로 수나 탐색 깊이를 줄이세요.")
        return json.loads(stream, parse_constant=_bad_number)
    except TimeoutError as e:
        raise AskcosError("ASKCOS 응답 대기 시간이 초과되었습니다. 탐색 범위를 줄이세요.") from e
    except (OSError, http.client.HTTPException) as e:
        raise AskcosError(f"127.0.0.1:{port}에 연결할 수 없습니다. 09.askcos가 실행 중인지 확인하세요.") from e
    except (ValueError, RecursionError) as e:
        raise AskcosError("ASKCOS JSON 형식이 올바르지 않습니다.") from e
    finally:
        c.close()


def _bad_number(value):
    raise ValueError(value)


class Askcos:
    def __init__(self, base_url="http://127.0.0.1:9100"):
        match = re.fullmatch(r"http://(?:127\.0\.0\.1|localhost):([1-9]\d{0,4})/?", str(base_url))
        if not match or int(match.group(1)) > 65535:
            raise AskcosError("ASKCOS는 로컬 HTTP 게이트웨이만 지원합니다.")
        self.port = int(match.group(1))
        self.base_url = f"http://127.0.0.1:{self.port}"

    def status(self):
        modules = {}
        try:
            result = _http(self.port, "/api/admin/get-backend-status", None, 5)
            modules = {MODULE_NAMES.get(m["name"], m["name"]): m["ready"] is True
                       for m in result["modules"]}
            if self.port == 9100 and modules.get("retro_template_relevance") is False:
                try:
                    # The gateway's readiness probe can miss an already healthy TorchServe.
                    ping = _http(9410, "/ping", None, 1)
                    if isinstance(ping, dict) and ping.get("status") == "Healthy":
                        modules["retro_template_relevance"] = True
                except AskcosError:
                    pass
            online, message = True, "09.askcos 게이트웨이에 연결했습니다."
        except AskcosError as e:
            online, message = False, str(e)
        except (KeyError, TypeError):
            online, message = False, "ASKCOS 모듈 상태 응답이 올바르지 않습니다."
        actions = {a: online and all(modules.get(m, False) for m in required_modules(a)) for a in ACTIONS}
        return dict(online=online, base_url=self.base_url, modules=modules, actions=actions, message=message)

    def run(self, action, payload):
        route, body = _request(action, payload)
        timeout = body["build_tree_options"]["expansion_time"] + 90 if action in TREES else 90
        raw = _http(self.port, "/api/" + route, body, timeout)
        try:
            data = _normalize(action, raw, payload)
        except (KeyError, IndexError, TypeError, AttributeError) as e:
            raise AskcosError(f"{action} 응답 형식이 설치된 ASKCOS와 일치하지 않습니다.") from e
        return dict(action=action, data=data, raw=raw)
