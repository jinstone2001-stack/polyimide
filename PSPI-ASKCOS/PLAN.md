# PSPI 후보에서 단량체 합성 경로까지

이 문서는 기획 기준이다. 설치본에 등록된 API, 실제 추론이 가능한 모델, 새 프로그램이 시험에 통과한 기능은 각각 구분한다. 배포 및 검증 결과는 프로그램 안내서와 시험 기록을 따른다.

## 결정할 질문

1. 목표 물성에 맞는 PI 골격은 무엇인가?
2. 그 골격의 이무수물과 디아민을 각각 조달할 수 있는가? 직접 구매가 어렵다면 어떤 전구체로 만들 수 있는가?
3. 제안된 경로에서 우선 검토할 반응은 무엇이며, 예상 생성물·조건·선택성·불순물에 관한 근거가 있는가?

PSPI 모델의 12,738개 반복단위는 이무수물 96종과 디아민 344종을 조합한다. 추천 화면의 12,546개 후보에 ASKCOS를 일괄 실행할 필요가 없다. 후보를 선택하면 연결된 두 단량체의 SMILES를 그대로 가져온다. 같은 단량체를 여러 후보가 공유하므로 구조와 탐색 설정이 같을 때 결과를 재사용할 수 있다.

## 사용자 흐름

1. **구조를 고른다.** 기존 추천 카드 또는 조합 직접 보기에서 합성 검토를 시작한다. 기존 모델의 물성 예측, 사용자 실측 기록, 개인 모델 선택을 유지한다. 원본 파일의 브라우저 저장소가 새 앱과 다르면 업데이트 JSON을 이용한다.
2. **두 단량체의 근거를 비교한다.** 후보명·이무수물·디아민·PI 반복단위를 연결해서 보여 준다. 시판 목록, 단가와 출처, 반응물·생성물 출현 건수, 합성 복잡도, 각각의 조회 상태를 나란히 읽는다. 실험실에서 직접 보유한 물질은 카탈로그 항목과 구분한다.
3. **역합성을 탐색한다.** 한 단계 역합성에서는 전구체와 모델, 반응별 개연성 및 선례를 보여 주고 원하는 전구체를 다음 대상으로 선택한다. 다단계 탐색에서는 MCTS 또는 Retro*를 선택하고 시간·깊이·분기·반환 경로 수를 제한한다. 여러 경로의 출발물질, 반응 수, 점수를 비교한다. 두 단량체를 함께 요청할 때는 표적별 결과가 유지되어야 한다.
4. **경로를 다시 검토한다.** 한 단계 또는 다단계 결과에서 반응을 선택해 생성물·조건·원자 매핑·불순물·선택성을 조회한다. 정반응 예측에 목표 생성물을 반응물로 넣지 않는다. 예상 생성물의 정규화된 구조를 원래 표적과 비교한다.
5. **다음 실험을 정한다.** 양쪽 단량체 근거와 미확인 단계를 기록한다. 결과를 내보낼 때 대상 구조, 모델, 조건, 검색 한도와 실제 응답을 함께 남기면 후보를 재검토할 수 있다.

## 계산과 화면의 경계

기존 HTML의 물성 엔진은 브라우저 안에서 계산한다. Python은 로컬 ASKCOS 게이트웨이와 통신하고 요청 검증·시간 제한·오류 해석을 맡는다. 검색 요청은 사용자가 고른 구조에 한정한다. 개인 학습표·실험 메모까지 전달할 이유는 없다. 연결이 끊겨도 로컬 물성 비교는 유지한다.

PSPI의 `M.poly[i][j]`에는 사슬 연결점 두 개가 별표로 남는다. 이 문자열을 완결된 분자로 취급하거나 별표만 지우면 합성 대상이 달라진다. ASKCOS에는 `M.DA[i].s`와 `M.DI[j].s`를 별개 표적으로 보낸다. 두 표적의 확보 경로를 찾은 뒤에도 **중합, 이미드화, 감광 처방 및 패턴 공정은 별도로 확인해야 한다.** ASKCOS가 단량체의 경로를 반환하더라도 목표 분자량·수율·막 물성을 확정하지 않는다.

## 09.askcos 설치본의 기능 및 입력 계약

기획 시 확인한 주소는 [로컬 OpenAPI](http://127.0.0.1:9100/openapi.json)와 [Swagger](http://127.0.0.1:9100/docs)다. 로컬 소스는 Ubuntu의 `~/miniconda3/envs/askcos/ASKCOSv2/askcos2_core`에 있다. 공개 문서의 구버전 대응표보다 설치본의 `wrappers/`, `utils/`, 활성 OpenAPI가 우선한다. 등록 여부만으로 모델 가동을 보장할 수 없다.

아래에서 **일반**은 `POST /api/<경로>/call-sync`, **탐색**은 `POST /api/tree-search/<경로>/call-sync-without-token`이다. **직접**은 적힌 경로에 그대로 요청한다. S는 단일 분자, R은 점으로 구분한 반응물, P는 생성물, X는 반응 SMILES다.

| 기능 | 호출 | 입력과 해석 |
|---|---|---|
| 연결 진단 | 직접 GET `/openapi.json`, `/api/admin/get-backend-status` | 경로 등록, 게이트웨이 연결, 모델별 상태를 구분 |
| 구조 확인 | 직접 POST `/api/rdkit/validate`, `/api/rdkit/canonicalize`, `/api/draw` | `smiles: S`. 입체화학 보존, 반응은 그림의 유형을 구분 |
| 시판·단가 | 직접 POST `/api/buyables/lookup`, `/api/pricer/lookup-smiles` | 전자는 JSON의 `smiles: [S]`, 후자는 쿼리 `smiles=S`. 가격 0과 누락을 구별 |
| 선례 | 직접 POST `/api/historian/lookup-smiles`, `/api/reactions/lookup-by-exact-product-smiles` | 쿼리 `smiles=S`. DB의 출현 건수와 정확히 일치하는 생성물 선례는 별도 |
| 구조 복잡도 | 일반 `scscore`, `molecular-complexity`, `value-network` | 첫 두 개는 `smiles: S`. 복잡도는 `complexity_metrics` 필요. Value Network는 배열 |
| 대화형 역합성 | 탐색 `expand-one` | `smiles: S`, `retro_backend_options`, `fast_filter_threshold`. 결과의 `outcome`, `precursor_rank`, `reaction_properties.plausibility`와 모델별 근거 확인 |
| 역합성 모델 | 일반 `retro/controller` | `smiles: [S]`, `backend`, `model_name`. 설치 스키마의 선택지는 템플릿 관련성·열거, 정확 일치, RetroSim, Graph2SMILES, Augmented Transformer다. 실제 모델 파일과 DB 존재 여부를 확인 |
| 자동 탐색 | 탐색 `mcts`, `retro-star`, `multi-target` | 단일은 `smiles: S`, 다중은 `targets: [S1,S2]`. `expand_one_options.filter_threshold`는 단일 단계의 이름과 다르다. `build_tree_options`와 `enumerate_paths_options`로 한도와 정렬을 정한다 |
| 경로 분석 | 일반 `pathway-ranker`, `tree-analysis/controller` | 전자는 올바른 트리 배열 `trees`를 받는다. 후자는 로그인과 저장된 `result_id`가 필요하다. 경로 순위·반응 분류·PMI·유사체 개수는 설치된 하위 서비스에 의존한다 |
| 반응 검사 | 일반 `fast-filter`, `atom-map/controller`, `reaction-classification` | Fast Filter는 `smiles: [R,P]` 두 문자열이다. 매핑·분류는 `smiles: [X]`. 분류는 한 번에 반응 1개 |
| 조건 | 일반 `context/quarc`, `context/quarc/single-query` | 전자는 `smiles: [X]`와 `top_k`, 후자는 `reactants: R`, `products: P`와 선택적 `reagents` |
| 정반응 | 일반 `forward/controller` | `smiles: [R]`, `reagents`, `solvent`. 대상별 예측 목록이 중첩될 수 있다 |
| 선택성·불순물 | 일반 `site-selectivity`, `general-selectivity/controller`, `impurity-predictor` | 각각 `smiles: [S]`, `smiles: X`, `rct_smi`와 `prd_smi`·`sol_smi`·`rea_smi` |
| 부가 물성 | 일반 `qm-descriptors`, `solubility/batch`, `fastsolv`, `solubility/fusion-cycle` | QM은 `smiles: [S]`. 용해도는 용질·용매·온도(K)를 사용하며 모델별 배열 형식이 다르다. 일반 소분자 값과 PI 필름 물성을 구별 |
| 구조 이미지·군집·선례 | 일반 `ocsr/molscribe`, `cluster`, 직접 POST `/api/template/lookup`, `/api/reactions/post` | 인식 입력은 이미지 데이터, 군집은 표적과 전구체 목록, 선례 조회는 반환된 ID를 사용 |

단일 단계 응답은 목록 또는 그룹별 사전이다. 다단계 `result.uds`에서 `pathways`의 간선은 `uuid2smiles`로 변환하고 `node_dict`의 메타데이터와 결합한다. `pathways_properties`는 경로 순서에 맞춘다. `graph`는 탐색 전체이므로 완결 경로 수를 그래프 간선 수로 대신하지 않는다. 사용자 계정의 금지 목록은 익명 호출에 자동 반영되지 않는다.

## 검토 기준

- **기준 조합**　TAHQ + TmBP를 선택하면 두 단량체가 정확하게 연결된다. 이 조합은 유전 특성의 저주파 의존성을 확인하는 사례이기도 하다. 기존 물성 점수를 합성 성공률로 전환하지 않는다.
- **구매와 경로**　판매 DB에 일치, 설정한 종단 조건 충족, 전구체 일부 발견, 제한 내 무결과, 오류, 미실행을 구별한다. 구매 기록이 없는 것은 조달 불가능의 증명이 아니다. 종단 조건이 가격·이력·사용자 지정이면 모든 출발물질이 시판된다고 표시하지 않는다.
- **신뢰도**　SA·SCScore는 구조 복잡도, Fast Filter는 개별 반응의 모델 점수, 경로 순위는 탐색 결과 간 비교다. 이를 곱해 실험 성공 확률로 제시하지 않는다.
- **연동 장애**　HTTP 오류, 본문의 `status_code` 실패, 미활성 모델, 빈 정상 결과를 구별한다. 한쪽 단량체 조회 실패로 다른 쪽 결과가 지워져서는 안 된다. 검색 중 대상을 바꿔도 이전 응답이 새 카드에 표시되지 않아야 한다.
- **실행 검증**　정상 예, 빈 응답, 잘못된 구조, 연결 실패, 시판 기록만 있는 표적과 여러 단계의 분기가 있는 경로를 구분해서 확인한다. 실서버 시험과 고정 응답을 사용한 화면 시험의 증거를 따로 남긴다.

## 공식 참고 자료

[ASKCOS의 구성과 탐색 방식](https://askcos-docs.mit.edu/guide/2-Basic-Usage/2.1-Playing-around-with-ASKCOS.html)에서 대화형 탐색과 자동 탐색의 차이를 확인했다. [UDS 경로 표현](https://askcos-docs.mit.edu/guide/11-References/11.2-Universal-Data-Structure-%28UDS%29.html)은 노드 속성과 경로 연결을 해석할 때의 기준이다. [모듈별 의존 관계](https://askcos-docs.mit.edu/guide/4-Deployment/4.2-Standalone-deployment-of-individual-modules.html)와 [v2 게이트웨이 저장소](https://gitlab.com/mlpds_mit/askcosv2/askcos2_core)도 함께 참고한다.
