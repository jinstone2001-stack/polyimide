# PSPI와 로컬 ASKCOS v2 연결 규약

[askcos_api.py](askcos_api.py)는 Python 3.10 이상 표준 라이브러리로 동작한다. 같은 컴퓨터에서 실행 중인 09.askcos 게이트웨이가 필요하다. 예측 요청은 지정된 로컬 경로로만 보내며 시스템 프록시를 쓰거나 리디렉션을 따라가지 않는다.

## 호출 방법

```python
from askcos_api import Askcos, AskcosError, required_modules

client = Askcos()  # http://127.0.0.1:9100
query = {"smiles": "Nc1ccc(Oc2ccc(N)cc2)cc1",
         "options": {"expansion_time": 5, "max_depth": 5, "max_paths": 3}}
print(client.status()["actions"]["tree"])
print(required_modules("tree", query))
try:
    result = client.run("tree", query)
    for path in result["data"]["paths"]:
        print(path["depth"], path["leaves"])
    if result["data"]["paths"]:
        uds = result["raw"]["result"]["uds"]
        print(client.run("rank_paths", {"uds": uds})["data"])
except AskcosError as exc:
    print(exc)
```

- `client.status()`는 `{online, base_url, actions, modules, message}`를 반환한다. `online`은 게이트웨이 연결 상태이며 `actions`는 작업별 기본 모델, `modules`는 개별 서비스의 준비 상태다. 구매·이력 DB의 데이터는 직접 조회해야 알 수 있다.
- `required_modules(action, payload)`는 선택한 모델과 설정에 필요한 컨테이너 이름을 반환한다. 게이트웨이와 DB 등 공통 서비스는 제외한다. Python 클라이언트는 서비스를 직접 시작하지 않는다.
- `client.run(action, payload)`는 `{action, data, raw}`를 반환한다. `data`는 아래 표의 앱용 결과, `raw`는 게이트웨이 응답이다. 빈 목록은 해당 조건에서 조회 결과가 없다는 뜻이다. 연결 실패·모델 오류·필수 응답 누락 등은 `AskcosError`로 전달한다. 제한 시간은 기본 90초이며 두 다단계 탐색에는 `expansion_time`을 더한다. 응답은 최대 32 MiB다.
- [로컬 웹 앱](server.py)의 기본 주소는 `http://127.0.0.1:8765`다. 같은 출처에서 `GET /api/status`로 상태를 조회하고 `POST /api/run`에 헤더 `Content-Type: application/json`, `X-PSPI: 1`과 본문 `{"action":"scscore","payload":{"smiles":"CCO"}}`를 보낸다. 웹 앱은 추가로 `connect`, `release`, `canonicalize`를 처리한다. 오류 본문은 `{"error":"..."}`이며 요청 본문은 최대 8 MiB다. 관리 모드에서는 필요한 설치 모델을 요청 시 시작할 수 있다.

## 입력

- **분자**는 `{"smiles":"CCO"}`처럼 지정한다. `options`는 선택 설정을 담은 객체다. SMILES는 각 필드당 최대 2,048자다. `*`, `[#0]` 등 사슬 연결점이 있는 반복단위는 지원하지 않는다. 이무수물과 디아민은 개별 표적으로 조회한다.
- **반응**은 `{"reaction":"CC(=O)O.CO>>CC(=O)OC"}` 또는 `{"reactants":"CC(=O)O.CO","products":"CC(=O)OC"}`로 지정한다. 성분은 점으로 구분한다. `reaction`을 주면 별도 반응물·생성물 필드보다 우선한다. `반응물>시약>생성물` 형식도 받는다. 별도 `reagents` 값이 있으면 가운데 시약을 대체한다.
- **반응물** 입력은 `reactants`만 필수이며 `products`, `reagents`, `solvent`는 선택이다. `forward` 모델에는 목표 생성물을 전송하지 않는다. 웹 앱에서 별도 `products`를 제공하면 구조 정규화 후 행마다 `target_match`를 추가한다.
- **용해도**는 `{"smiles":"CCO","solvent":"O","temperature":298.15}`처럼 지정한다. 온도는 0.01~999.99 K, 기본 298.15 K다.
- **경로**는 `tree` 또는 `tree_star` 결과의 `raw.result.uds`를 `{"uds": ...}`로 전달한다. 원본 UDS에는 `uuid2smiles`, `node_dict`, `pathways`가 필요하다. 요약된 `data.paths`만으로는 재분석할 수 없다.

## 작업별 data

표의 `[...]`는 배열이며 일부 부가 필드는 선택한 모델에 따라 비거나 누락될 수 있다.

| 작업 | 입력 | 주요 필드 또는 해석 |
|---|---|---|
| `buyables` | 분자 | `[{smiles, ppg, source, lead_time, properties, similarity}]`. `buyables/search`에 구조 정규화, 입체화학 사용, 유사도 기준 1을 지정하고 최대 100건을 요청한다. |
| `history` | 분자 | `{as_reactant, as_product}`. 반응물·생성물로 등록된 건수 |
| `scscore` | 분자 | `{score}` |
| `complexity` | 분자 | `{smiles, sascore, scscore, bertz, balan, spatial}` |
| `value` | 분자 | Value Network의 `{values}` |
| `descriptors` | 분자 | `{smiles, partial_charge, fukui_neu, fukui_elec, NMR, bond_order, bond_length}` |
| `qm` | 분자 | 원자·결합·분자 수준의 기술자와 단위를 포함한 필드 |
| `retro` | 분자 | `[{rank, reactants, products, reaction, score, template, ...}]`. 단일 역합성 모델 |
| `expand` | 분자 | `retro`와 같은 형태에 `precursor_score, plausibility, prices, scscore, metadata, cluster_id, cluster_name, mapped_smiles, reacting_atoms` 추가 |
| `tree`, `tree_star` | 분자 | 각각 MCTS, Retro* 탐색. `{stats, paths, result_id}` |
| `rank_paths` | 경로 | `{scores, clusters}`. 경로 순서와 대응하며 군집이 없으면 `clusters`는 `null` |
| `pmi` | 경로 | `{pmis}`. 경로별 공정 질량 집약도 추정치 |
| `analogs` | `{"reactions":[반응식, ...]}` | `{count}`. 반응식은 1~100개 |
| `feasibility` | 반응 | Fast Filter의 `{rank, outcome, score, prob}`. 반응물과 생성물을 한 쌍으로 전달한다. |
| `forward` | 반응물 | `[{rank, outcome, score, prob, mol_wt}]` |
| `conditions` | 반응 | QUARC는 `[{rank, agents, temperature, score, reactant_amounts, agent_amounts}]`를 반환한다. 온도는 범위 문자열이다. FP·GRAPH의 온도는 숫자이며 `agents`는 `smi_or_name`, `amt`, 선택적 `role`을 담은 객체 배열이다. |
| `atom_map` | 반응 | `{mapped_smiles}` |
| `classification` | 반응 | `[{rank, reaction_name, reaction_classname, reaction_superclassname, prediction_certainty, ...}]` |
| `selectivity` | 반응 | `[{rank, smiles, prob}]` |
| `site_selectivity` | 분자 | `[{smiles, index, task, atom_scores}]` |
| `impurity` | 반응물 | `{predict_expand, predict_normal}`. 후보별 `prd_smiles, avg_insp_score, modes_name` 등 |
| `fastsolv`, `fusion` | 용해도 | `{Solvent, Solute, Temp, st_1, log_st_1, ...}`. 각각 `uncertainty` 또는 `MP_pred, MP_std, gamma` 포함 |
| `solubility` | 용해도 | 용해도·열역학 지표를 단위 포함 필드명으로 반환한다. 경고는 `Warning Message`에서 확인한다. |
| `ocsr` | `{"image":"..."}` | PNG·JPEG의 Base64 또는 해당 데이터 URL, 문자열 최대 8,000,000자. `{smiles, molfile, ...}`을 반환한다. |

### 경로 해석

각 경로의 `depth`, `precursor_cost`, `score`, `cluster_id`와 함께 `steps`와 `leaves`가 제공된다. `steps`는 표적에서 출발물질 방향으로 정리한 `{reaction, reactants, products, plausibility, score, depth}` 배열이다. `leaves`는 `{smiles, price, terminal}` 배열이다. 재분석 시 전체 탐색 그래프의 미해결 가지는 제외하고 각 경로의 간선과 UUID만 사용한다. 같은 SMILES도 UUID가 다르면 각각 보존한다. 경로당 간선 한도는 2,000개다.

단일 단계의 `score`는 모델 점수이며 `expand`의 `precursor_score`는 후보 재정렬에 쓰이는 별도 값이다. 군집별로 반환된 후보를 합칠 때는 전체 순위에 따라 `top_k`개를 선택한다. `use_fast_filter=false`이면 단일 단계와 경로의 `plausibility`는 `null`이다. 미등재, 가격 미상, 탐색 결과 0건은 서로 다르다. 말단 목록에는 반응식의 반복 계수가 생략될 수 있다. 가격과 PMI는 제조원가를 확정하지 않으며 모델 점수와 경로 수로 PSPI 중합 성공 확률이나 실험 수율을 계산할 수 없다. [저장한 실서버 표본](evidence/README.md)에 예시가 있다.

## options 설정

각 모델 행의 첫 선택지가 기본값이다. `backend`와 `model_name`의 조합은 클라이언트에서 제한한다. 실제 실행 가능 여부는 설치한 모델과 데이터에 따라 달라진다.

| 적용 작업 | backend | model_name |
|---|---|---|
| 역합성 4종 | `template_relevance` | `reaxys`, `pistachio`, `pistachio_ringbreaker`, `bkms_metabolic`, `reaxys_biocatalysis` |
| 역합성 4종 | `exact_match`, `retrosim` | `USPTO_FULL`, `bkms` |
| 역합성 4종 | `template_enumeration` | `USPTO_50k`, `retrobiocat` |
| 역합성 4종 | `augmented_transformer`, `graph2smiles` | `pistachio_23Q3`, `USPTO_FULL` |
| `forward`, `impurity` | `wldn5` | `pistachio`, `uspto_500k` |
| `forward`, `impurity` | `graph2smiles`, `augmented_transformer` | `pistachio_23Q3`, `USPTO_STEREO` |

- `retro`, `expand`, `tree`, `tree_star`는 `max_num_templates` 1~5,000(기본 100), `max_cum_prob` 0.001~1(0.995), `threshold` 0~1(0.3), `top_k` 1~100(10)을 받는다.
- `expand`, `tree`, `tree_star`는 `use_fast_filter`(기본 true), `filter_threshold` 0~1(0.75), `retro_rerank_backend`(`relevance_heuristic` 또는 `scscore`), `banned_chemicals`, `banned_reactions`를 받는다. `cluster_precursors`를 켜면 `cluster_method`로 `hdbscan`, `kmeans`, `rxn_class`를 지정할 수 있다. `return_reacting_atoms`, `extract_template`, `selectivity_check`는 기본 꺼짐이다.
- `tree`, `tree_star`는 `expansion_time` 1~300초(15), `max_depth` 1~15(5), `max_branching` 1~100(15), `max_paths` 1~200(10), `return_first`(false), `max_ppg`(선택), `custom_buyables`를 받는다. 세 목록 옵션은 웹 앱에서 각 50개, Python 클라이언트에서 각 100개까지다. `sorting_metric`은 `plausibility`, `number_of_starting_materials`, `number_of_reactions`, `score` 중 선택한다. `score_trees`, `cluster_trees` 또는 `score` 정렬을 선택하면 경로 점수를 요청한다.
- `rank_paths`는 `cluster_trees`와 `cluster_method`(`hdbscan` 또는 `kmeans`)를 받는다. `analogs`의 `min_plausibility`는 0~1(0.1)이다.
- `forward`, `conditions`, `classification`의 `top_k`는 1~100(10)이다. `conditions`의 `backend`는 `quarc`, `FP`, `GRAPH`다.
- `atom_map`의 `backend` 또는 다른 작업의 `atom_map_backend`는 `indigo`, `rxnmapper`, `wln`이다. `selectivity`의 `backend`는 `gnn`, `qm_gnn`, `qm_gnn_no_reagent`이며 `mapped`와 `all_outcomes`는 기본 꺼짐이다. `impurity`는 `topn_outcome` 1~20(3), `insp_threshold` 0~1(0.2)을 받는다.

## 오프라인 확인

이 폴더에서 `python -B -m unittest -v test_api`를 실행한다. [테스트](test_api.py)는 저장된 TAHQ 표본과 검사용 응답으로 변환·경로 분석·오류 처리를 확인한다. 네트워크에 연결하거나 서비스를 시작하지 않는다. 실제 모델 실행은 [별도의 검증 스크립트](live_test.py)에서 수행한다.
