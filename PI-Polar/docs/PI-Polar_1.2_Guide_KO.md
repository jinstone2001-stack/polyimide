# PI-Polar 1.2 사용 설명서

**Linux · SLURM g2 · Gaussian 16**　 |　 [배포 코드](https://github.com/jinstone2001-stack/polyimide/tree/feature/pi-polar-1.2/PI-Polar)

## 01　fast에서 standard로 전환

> **처음 등록할 때 `--mode standard`를 지정합니다.** 기존 fast 결과는 그대로 두고 새 프로젝트에 `--work work_standard`를 지정하세요. 이후 명령에도 같은 작업 폴더를 붙입니다.

### 1　입력 파일이 있는 폴더에서 준비

아래 예시는 설치 위치가 `~/python/PI-Polar`, 입력 파일명이 소문자 `input.csv`일 때입니다. 실제 경로와 대소문자에 맞춰 바꾸세요. Python 환경을 활성화한 뒤 실행합니다.

```bash
cd ~/calculation/PSPI
PI="$HOME/python/PI-Polar/main.py"
W=work_standard
ls -l "$PI" input.csv
command -v xtb
python "$PI" --version
```

`command -v xtb`가 경로를 출력해야 합니다. 경로가 없으면 2쪽의 환경 설정을 확인하세요. 새 터미널을 열면 위의 PI와 W 변수를 다시 지정해야 합니다.

### 2　전처리 후 Gaussian 입력 확인

아래는 CPU를 할당받은 계산 노드에서 실행하는 예시입니다. 로그인 노드에서 SLURM으로 전처리를 제출하려면 3쪽을 사용하세요. 같은 작업을 두 번 실행할 필요는 없습니다.

```bash
python "$PI" prepare --input input.csv --mode standard --work "$W"
grep '"mode"' "$W/settings.json"
python "$PI" submit --work "$W" --limit 1
```

`"mode": "standard"`와 `GJF_READY`를 확인하세요. 마지막 줄은 제출 미리보기입니다. 첫 계산을 실제로 제출할 때 아래 첫 줄을 한 번 실행합니다.

```bash
python "$PI" submit --work "$W" --limit 1 --execute
python "$PI" status --work "$W"
python "$PI" analyze --work "$W"
```

**결과 파일**　`work_standard/results/PI_Polarizability_DB.xlsx`

### 찾아보기

2쪽 설치·CSV/Excel　/　3쪽 SLURM 전처리　/　4쪽 명령 13개　/　5쪽 전체 옵션  
6쪽 conformer 설정　/　7쪽 Gaussian·서버 설정　/　8쪽 제출·재시도　/　9쪽 분석·오류　/　10쪽 말단기 설정　/　11쪽 전처리 중 제출

---

## 02　설치 위치와 CSV/Excel 입력

### 프로그램과 작업 폴더 분리

| 항목 | 읽거나 저장하는 위치 |
|---|---|
| 실행 파일 | `~/python/PI-Polar/main.py` |
| 기본 설정 | 설치 폴더의 `config.yaml` |
| SLURM 서식 | 설치 폴더의 `templates/g16.slurm` |
| 기본 입력 | Input.xlsx, input.xlsx, Input.csv, input.csv 중 하나. 여러 개면 --input 지정 |
| 기본 결과 | 명령을 실행한 폴더의 `work/` |
| 사용자 경로 | `--input`, `--work`, `--config`에 절대 경로 또는 실행 위치 기준 상대 경로 지정 |

**설치 폴더 전체를 유지하세요.** main.py는 pipolar 모듈과 templates를 참조합니다. 이미 정상 실행 중인 환경이면 아래 설치 명령은 생략합니다.

```bash
python -m pip install -r "$HOME/python/PI-Polar/requirements.txt"
python -c 'import rdkit, numpy, openpyxl, yaml; print(rdkit.__version__)'
command -v xtb
command -v crest
```

standard에는 xTB 실행 파일, accurate에는 xTB와 CREST 실행 파일이 필요합니다. 서버 모듈이나 설치된 conda 환경을 활성화하세요. 실행 파일의 위치를 알면 6쪽 설정에서 절대 경로를 지정해도 됩니다. 계산 노드에서도 같은 환경에 접근할 수 있어야 합니다.

### CSV 및 Excel 작성 규칙

```bash
python "$PI" init --input input.csv
```

CSV는 UTF-8, UTF-8 BOM, CP949를 지원합니다. 쉼표가 있는 값은 큰따옴표로 감쌉니다. 기존 파일은 init을 생략합니다. 새 양식의 예시 행을 실제 값으로 교체하세요. Excel은 Input 시트가 있으면 그 시트, 없으면 첫 시트를 읽습니다. 첫 행의 열 이름은 아래 표를 권장합니다.

| Diamine | Dianhydride | PI_SMILES |
|---|---|---|
| 디아민 이름 | 이무수물 이름 | 이미 고리화된 중성 PI 한 분자의 전체 SMILES |

열 순서는 자유입니다. 수식은 값으로 붙여 넣으세요. 같은 이름 조합에 서로 다른 구조가 있으면 이름을 구분합니다. 같은 구조의 중복 행은 최초 행만 유지합니다.

### 연결점이 여러 개일 때

original의 n=1은 Ar–CH₃와 imide NH를 보존합니다. n=2는 접합부의 CH₃와 상대편 NH의 H를 제거하고 방향족 탄소와 N을 직접 연결합니다. 후보가 여럿이면 결합에 쓸 탄소만 `[CH3:1]`, 질소만 `[NH:2]`로 표시합니다. 아래는 연결점을 지정한 예입니다.

```text
[CH3:1]c1ccc(cc1)Oc2ccc(cc2)N3C(=O)c4c(C3=O)ccc(c4)-c5cc6c(cc5)C(=O)[NH:2]C6=O
```

---

## 03　SLURM으로 전처리 실행

> **로그인 노드에서 무거운 계산을 피하려면 이 방법을 사용하세요.** 아래 파일은 전처리만 수행합니다. 전처리 중 제출하려면 11쪽을 참고하세요.

### 1　작업 폴더에 prepare_standard.slurm 저장

배포본의 `templates/prepare.slurm`은 제출한 폴더에서 `main.py`를 찾습니다. 설치 폴더와 계산 폴더를 분리했을 때는 아래처럼 실행 파일 경로를 지정하세요.

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --partition=g2
#SBATCH --job-name=PI_standard
#SBATCH -o prepare_%j.out
#SBATCH -e prepare_%j.err

set -e
cd "$SLURM_SUBMIT_DIR"
# 필요한 경우 이 위치에서 Python 환경과 xTB 모듈을 활성화
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS=1
command -v xtb
python -u "$HOME/python/PI-Polar/main.py" prepare \
  --mode standard --work work_standard "$@"
```

### 2　제출과 확인

```bash
sbatch prepare_standard.slurm --input input.csv
squeue -u "$USER"
ls -lt prepare_*.out prepare_*.err
```

`prepare_작업번호.out`에서 xTB 경로와 처리 개수를 확인하고 오류는 같은 번호의 .err에서 찾습니다. 전처리 중에도 status와 analyze를 실행할 수 있습니다.

```bash
tail -n 20 work_standard/pipeline.log
```

### 3　전처리가 종료된 뒤

```bash
python "$PI" status --work "$W"
python "$PI" submit --work "$W" --id PI00001 --n 1 --limit 1
```

마지막 줄은 미리보기입니다. 실제 제출은 8쪽을 따릅니다. 전처리를 중단했다면 위 스크립트의 마지막 두 줄을 `python -u "$HOME/python/PI-Polar/main.py" resume --work work_standard` 한 줄로 바꿔 제출할 수 있습니다.

---

## 04　명령어 13개 전체 목록

기본 형식은 `python "$PI" 명령 [옵션]`입니다. PI와 W는 1쪽에서 정의한 셸 변수입니다. 표의 명령 뒤에 5쪽에서 지원하는 옵션을 붙이세요.

| 명령 | 하는 일 | 사용 시점과 주의점 |
|---|---|---|
| `init` | CSV·Excel 양식 생성 | 기존 파일을 덮어쓰지 않음 |
| `validate` | 입력 등록, n=1·2 생성, 연결점 검증 | 구조도와 제외 행 확인. 최초 설정 저장 |
| `build` | validate와 동일 | 아직 3D conformer 탐색은 진행하지 않음 |
| `optimize` | 등록 구조에서 conformer 생성·최적화·선별 | selected.json, SDF, XYZ 저장 |
| `generate` | 선별 좌표로 GJF와 SLURM 파일 작성 | optimize를 먼저 완료해야 함 |
| `prepare` | 등록부터 최적화와 입력 생성까지 수행 | 이 단계에서 Gaussian은 제출되지 않음 |
| `resume` | 등록된 미완료 전처리 재개 | 완료한 입력 보존. 미완료 탐색은 해당 모델부터 재실행 |
| `run` | prepare 후 제출 대상 확인 | --execute가 있으면 실제 제출 |
| `submit` | 준비된 작업 확인 또는 제출 | 기본은 미리보기. --execute로 실제 제출 |
| `status` | SLURM과 로그를 확인해 DB 상태 갱신 | Excel 재작성은 analyze 사용 |
| `retry` | 실패 작업의 새 시도 준비 | --create로 입력 생성. 제출은 별도 |
| `analyze` | 현재 프로젝트 로그 재판정과 Excel 갱신 | 계산 도중에도 집계 가능 |
| `parse` | 지정한 로그 한 개를 JSON으로 진단 | 프로젝트 정보 없이 파일 경로 직접 지정 |

### 전처리를 한 단계씩 확인하는 방법

```bash
python "$PI" validate --input input.csv --mode standard --work "$W"
python "$PI" optimize --work "$W" --id PI00001 --n 2
python "$PI" generate --work "$W" --id PI00001 --n 2
python "$PI" resume --work "$W"
```

첫 줄은 전체 입력을 등록합니다. 가운데 두 줄은 PI00001의 이량체만 처리합니다. 마지막 줄은 미완료 모델을 모두 처리하므로 한 구조만 시험할 때는 생략하세요.

> **목록 교체 주의**　validate, build, prepare, run은 입력을 다시 등록합니다. 새 목록에서 빠진 항목은 다음 제출과 요약에서 제외됩니다. 기존 목록을 그대로 이어갈 때는 resume을 사용하세요.

---

## 05　옵션을 붙이는 위치와 조합

### 명령별로 사용할 수 있는 옵션

| 명령 | 지원 옵션 또는 필수 인수 |
|---|---|
| 프로그램 전체 | `-h`, `--help`, `--version` |
| init | `--input` |
| validate · build · prepare | `--input` `--work` `--config` `--mode` |
| optimize · generate · resume | `--work` `--id` `--n` |
| run | `--input` `--work` `--config` `--mode` `--all` `--stream` `--execute` `--limit` `--watch` `--interval` |
| submit | `--work` `--id` `--n` `--execute` `--limit` `--watch` `--interval` |
| status · analyze | `--work` |
| retry | `--work` `--id` `--n` `--conf` `--failed` `--create` |
| parse | 로그 파일 경로 한 개. `--log` 없이 직접 지정 |

각 명령 뒤에 `-h` 또는 `--help`를 붙이면 해당 명령의 도움말을 확인할 수 있습니다.

### 값과 기본 동작

| 옵션 | 입력값과 해석 |
|---|---|
| `--input` | 입력 파일 자동 탐색. init 기본값은 Input.xlsx |
| `--work` | 기본 work. 프로젝트 DB와 결과를 함께 관리하는 폴더 |
| `--config` | 완전한 YAML 설정 파일 경로. 생략하면 설치 폴더의 config.yaml |
| `--mode` | fast, standard, accurate 중 하나. YAML의 mode보다 우선 |
| `--id` · `--n` | 조합 ID 예시 PI00001, 반복수 1 또는 2. 생략한 범위는 전체 |
| `--conf` | retry에서만 c001과 같이 지정. 대소문자와 자리수 유지 |
| `--execute` | 실제 sbatch 제출을 허용하는 스위치 |
| `--limit` | 이번 호출에서 제출할 최대 작업 수. 1 이상의 정수 |
| `--watch` | 전체 프로젝트 반복 제출·집계. --execute 필수. --limit, --id, --n과 함께 쓸 수 없음 |
| `--interval` | 반복 확인 주기. 기본 300초. 양의 정수이며 watch 또는 stream에 적용 |
| `--create` | retry에서 새 시도 폴더와 입력 생성 |
| `--all` · `--failed` | 각각 run의 전체 처리와 retry의 실패 대상 지정. 둘 다 기본 동작과 동일 |

`--threads`, `--keep`, `--seed`, `--partition`은 v1.2 명령행 옵션에 없습니다. 6~7쪽의 YAML 설정에서 변경합니다.


---

## 06　Conformer 탐색 설정 전체

### 세 가지 모드의 차이

| 모드 | 계산 경로 | n별 기본 선별 상한 |
|---|---|---|
| fast | ETKDGv3 → MMFF94s → 에너지·중원자 RMSD 선별 | 3개 |
| standard | fast의 1차 후보 → GFN2-xTB tight 최적화 → 재선별 | 3개 |
| accurate | standard 최저 에너지 구조로 CREST 탐색 → 추가 후보를 xTB로 재최적화한 뒤 기존 후보와 함께 선별 | 5개 |

**standard는 CREST를 호출하지 않습니다.** n=1과 n=2 각각에 3개씩 남으면 한 조합에 Gaussian 작업이 6개입니다. 실제 후보 수가 부족하면 더 적게 생성됩니다.

### 프로젝트용 설정 파일 만들기

```bash
cp "$HOME/python/PI-Polar/config.yaml" custom.yaml
vi custom.yaml
```

복사본에서 원하는 항목만 바꾸세요. 아래는 기본값입니다. standard를 계속 사용하려면 복사본의 첫 줄을 `mode: standard`로 바꿉니다. 설치 폴더의 설정을 직접 바꾸면 이후 다른 신규 프로젝트에도 적용됩니다.

| YAML 키 | 기본값 | 의미 |
|---|---|---|
| mode | fast | 탐색과 재최적화 경로 |
| threads | 24 | RDKit과 외부 계산의 병렬 스레드 수 |
| seed | 42 | 초기 좌표 생성 난수 시드. 0 이상 2³¹ 미만 정수 |
| allow_uff | false | MMFF 파라미터가 없을 때만 UFF 대체 허용 여부 |
| xtb · crest | xtb · crest | 실행 파일 이름 또는 각 실행 파일의 절대 경로 |
| crest_limit | 20 | CREST 결과 앞에서부터 재최적화할 최대 후보 수 |
| external_timeout_seconds | 43200 | 외부 프로그램 호출 1건당 제한 시간. 기본 12시간 |
| keep.fast · keep.standard · keep.accurate | 3 · 3 · 5 | 모드별 Gaussian 입력 상한. 각 n에 따로 적용 |

### n1과 n2 안에 각각 있는 5개 키

| 하위 키 | n1 기본 | n2 기본 | 바꾸면 달라지는 점 |
|---|---:|---:|---|
| samples | 200 | 500 | 초기 좌표 생성 시도 수 |
| max_iters | 2000 | 3000 | 힘장 최적화 최대 반복 수 |
| rmsd | 0.50 | 0.75 | 중원자 RMSD 기준 Å. 높일수록 유사 구조를 더 많이 제외 |
| window | 10.0 | 15.0 | 단계별 최저 에너지에서 허용할 범위, kcal/mol |
| shortlist | 10 | 20 | 힘장 선별 후 남길 최대 수. standard의 xTB 계산량에 영향 |

---

## 07　Gaussian과 서버 설정 전체

### YAML에서 조절할 수 있는 항목

| YAML 키 | 기본값 | 의미 |
|---|---|---|
| gaussian.nproc | 24 | G16 NProcShared, Gaussian 배치의 노드당 task와 OMP 스레드 |
| gaussian.mem | 48GB | Gaussian %mem. SLURM 메모리 할당은 별도 |
| gaussian.opt_method | B3LYP/6-31G(d) | Opt Freq 계산의 방법과 기저 |
| gaussian.polar_method | B3LYP/6-31++G** | Link1 Polar 계산의 방법과 기저 |
| gaussian.partition | g2 | Gaussian 작업용 파티션. 전처리 배치 파일과 별도 |
| gaussian.setup | /TGM/Apps/GAUSSIAN/g16.sh | Gaussian 환경을 불러올 셸 파일 |
| imag_cutoff_cm1 | 0.0 | 이 값 미만의 진동수가 있으면 REVIEW. 단위 cm⁻¹ |
| max_active | 40 | 프로젝트에서 추적하는 대기·실행 등 활성 작업 수의 합계 상한 |
| max_retries | 2 | 최초 시도 외 추가로 만들 수 있는 재시도 횟수 |

### 예시 설정 파일의 사용법

동봉한 `standard.yaml`은 배포 기본값에서 mode만 standard로 바꿨습니다. 입력 파일과 같은 폴더에 두고 다음처럼 사용합니다. 새 폴더를 지정했으므로 기존 work_standard 결과는 유지됩니다.

```bash
python "$PI" prepare --input input.csv --config standard.yaml --work trial01
python "$PI" status --work trial01
```

**시간을 줄여 한 번 시험하려면** 복사한 YAML에서 n1과 n2의 samples를 각각 20과 40, shortlist를 2와 3, keep 안의 standard를 1로 바꾸세요. 이 값은 실행 확인용입니다. 본 계산은 별도 프로젝트에서 원래 조건으로 진행하세요.

### 변경할 때 자주 놓치는 점

- 표의 점은 YAML의 들여쓰기 관계입니다. 예를 들어 gaussian 아래의 mem을 바꾸세요. 파일 최상단에 gaussian.mem이라는 새 키를 추가하면 적용되지 않습니다.
- 전처리 CPU는 threads와 전처리 배치의 --cpus-per-task를 함께 맞춥니다. Gaussian CPU는 gaussian 아래의 nproc으로 따로 지정합니다.
- method 값은 공백이나 # 없이 방법/기저 한 덩어리로 씁니다. v1.2에서 전하·다중도는 0 1, Opt Freq와 Polar 경로, SCF=Tight, Int=UltraFine은 고정입니다.
- 설정은 처음 등록할 때 project.db에 보관합니다. settings.json은 확인용 파일입니다. 기존 프로젝트의 설정을 바꾸려면 새 --work를 사용하세요. 새 YAML은 기본값과 자동 병합되지 않습니다.

---

## 08　제출, 진행 확인, 실패 복구

### 한 건을 확인한 뒤 나머지 제출

```bash
python "$PI" submit --work "$W" --id PI00001 --n 1 --limit 1
python "$PI" submit --work "$W" --id PI00001 --n 1 --limit 1 --execute
python "$PI" status --work "$W"
python "$PI" analyze --work "$W"
```

미리보기에서 작업 폴더를 확인하세요. 실제 제출은 두 번째 줄입니다. 한 건이 끝나면 Monomer 시트의 iso_au를 마지막 Polar 표의 첫 번째 숫자와 대조하세요.

**다음 두 방식 중 하나를 선택하세요.**

```bash
# A. 이번에만 최대 5건 제출
python "$PI" submit --work "$W" --execute --limit 5

# B. 5분마다 남은 작업 제출과 결과 집계를 반복
python "$PI" submit --work "$W" --execute --watch --interval 300
```

watch는 남은 전체 작업을 제출합니다. 제출 상한은 max_active를 따릅니다. 관리 세션이 종료되면 자동 갱신은 멈추지만 이미 제출한 SLURM 작업은 계속됩니다. 같은 명령으로 모니터링을 재개하세요.

### 전처리부터 자동화할 때

```bash
python "$PI" run --input input.csv --mode standard --work batch02 \
  --execute --watch --interval 300
```

위 명령은 전처리도 직접 실행합니다. 계산 자원을 배정받고 해당 노드에서 sbatch를 사용할 수 있는 경우에 적합합니다. run에서 --execute를 빼도 전처리는 실제로 진행합니다.

### 실패한 입력 다시 만들기

```bash
python "$PI" retry --work "$W" --failed
python "$PI" retry --work "$W" --id PI00001 --n 2 --conf c001 --create
python "$PI" submit --work "$W" --id PI00001 --n 2 --limit 1
```

마지막 줄에서 원하는 attempt_02가 표시될 때만 같은 줄에 --execute를 추가하세요. submit에는 --conf가 없습니다. --limit 1은 제출 대상 목록의 첫 작업을 선택합니다.

> **retry는 동일 조건으로 처음부터 다시 계산할 입력을 만듭니다.** 대상은 FAILED와 SUBMIT_FAILED입니다. 자동으로 체크포인트에서 이어가거나 SCF 설정을 바꾸지 않습니다. REVIEW는 원인 검토가 먼저입니다.

---

## 09　결과 판독과 문제 해결

### 작업 폴더에서 확인할 파일

```bash
D="$W/PI00001/n2"
J="$D/gaussian/c001/attempt_01"
head "$D/conformers/energies.csv"
tail -n 30 "$J/opt_g16.log"
python "$PI" parse "$J/opt_g16.log"
python "$PI" analyze --work "$W"
```

로그는 Gaussian 실행 후 생성됩니다. parse는 단일 파일에서 JSON을 출력합니다. 발췌 표만으로는 수렴을 판정할 수 없습니다. analyze는 프로젝트의 원자 순서, 거리, 진동 모드 수와 계산 조건도 대조합니다.

| 상태 또는 증상 | 확인할 항목과 조치 |
|---|---|
| 계산 설정이 달라졌습니다 | fast로 validate만 실행해도 설정이 고정됩니다. 새 --work에 standard로 등록하세요. |
| xtb 없음 · PREP_FAILED | 계산 노드에서 command -v xtb와 프로젝트의 errors.log 확인. PATH를 바로잡은 뒤 resume 실행 |
| 입력 행 제외 | invalid_rows.csv에서 행 번호와 사유 확인. 입력을 고친 뒤 같은 모드와 설정으로 prepare 재실행 |
| BUILT · OPTIMIZED · GENERATED | 구조 등록, 후보 선별, Gaussian 입력 생성까지 각각 완료된 상태 |
| GJF_READY | 입력 준비 완료. submit --execute로 실제 제출 |
| SUBMITTING · SUBMITTED · PENDING · RUNNING | 제출 확인 중, 제출됨, 대기 중, 실행 중. squeue와 Job ID 대조 |
| INCOMPLETE | 최종 정상 종료 미확인. 실행 중인지 확인 후 g16.exit 및 오류 파일 검사 |
| FAILED · SUBMIT_FAILED | Gaussian·SLURM 오류 또는 sbatch 제출 실패. 원인을 바로잡고 retry 사용 |
| REVIEW | 허수 진동수, 모드 개수, 결합 거리, 분극률 표, 입력 변경 등을 Errors에서 확인 |
| COMPLETED · PARTIAL | 검증 통과 또는 일부 후보만 완료. PARTIAL의 대표값은 잠정값 |

### 결과 Excel의 7개 시트

**Summary**는 n별 COMPLETED 후보에서 Opt 전자 에너지가 가장 낮은 구조를 고릅니다. α₁, α₂, α₂/2, α₂−α₁ 및 후보 간 통계를 표시합니다. **Monomer · Dimer**는 세 단위 열과 텐서 성분을 보관합니다. **Structures**는 연결점과 선별 개수, **Errors**는 검토 사유, **History**는 시도별 작업 ID, **Settings**는 계산 조건을 담습니다.

최종 Polar 단계 Alpha(0;0)의 iso 첫 열이 원자단위 분극률입니다. dipole orientation을 우선하며 실제 좌표계를 orientation 열에 기록합니다. 음수 모드 개수와 최저 진동수도 확인하세요. analyze 실행 시 보고서가 갱신되므로 직접 편집한 결과는 다른 이름으로 보관합니다.

**기준 버전**　jinstone2001-stack/polyimide · feature/pi-polar-1.2 · 전처리 중 제출 지원판  
[사용 조건 및 출처 표시](https://github.com/jinstone2001-stack/polyimide/blob/feature/pi-polar-1.2/LICENSE)

---

## 10　말단기 설정과 검증

**입력 SMILES는 기존 그대로 사용합니다.** 프로그램이 원래의 방향족 CH₃ 및 imide NH를 식별하고, n=2의 내부 Ar–N 단일 결합을 만든 후 양쪽 바깥 말단만 변경합니다. 입력 단계에서 직접 N–CH₃로 바꾸면 imide NH를 인식할 수 없습니다.

| capping | 방향족 쪽 | imide 쪽 | 예제 n=1 | 예제 n=2 |
|---|---|---|---|---|
| original | Ar–CH₃ | N–H | C29H18N2O5 | C57H32N4O10 |
| H | Ar–H | N–H | C28H16N2O5 | C56H30N4O10 |
| CH3 | Ar–CH₃ | N–CH₃ | C30H20N2O5 | C58H34N4O10 |
| C6H5 | Ar–C₆H₅ | N–C₆H₅ | C40H24N2O5 | C68H38N4O10 |

### 방법 A　기본 파일에서 선택

설치 폴더 config.yaml의 최상위 키를 다음처럼 변경하세요. 다른 키는 유지합니다. capping을 생략한 기존 설정 파일의 기본값은 original입니다. mode는 탐색 방법을 독립적으로 지정합니다.

```yaml
mode: standard
capping: CH3
```

### 방법 B　제공된 CH₃ 설정으로 별도 프로젝트 만들기

```bash
APP="$HOME/python/PI-Polar"
CFG="$APP/docs/standard_CH3.yaml"
python "$APP/main.py" validate --input input.csv --config "$CFG" --work work_CH3
sbatch "$APP/docs/prepare_standard.slurm" --input input.csv \
  --config "$CFG" --work work_CH3
```

전처리가 종료되면 아래 두 명령으로 상태와 제출 대상을 확인하세요. 실제 제출에는 --execute를 추가합니다. xTB는 계산 노드의 PATH에서 실행 가능해야 합니다.

```bash
python "$APP/main.py" status --work work_CH3
python "$APP/main.py" submit --work work_CH3 --limit 1
```

### 결과 확인

- 각 모델의 structure.svg에서 청록색 말단과 주황색 내부 결합을 확인하세요. structure.json과 Gaussian 입력 제목에도 설정이 표시됩니다.
- 결과 Excel의 Summary, Monomer, Dimer, Structures에서 capping 열을 확인하세요. terminal_ar와 terminal_n은 말단의 방향족 탄소와 imide 질소 번호입니다.
- 말단기마다 새 --work를 지정합니다. 기존 1.0 프로젝트 전처리는 1.0에서 이어가세요. examples/ready는 original 설정의 예시입니다.

---

## 11　전처리 중 Gaussian 작업 제출

**두 방법 중 하나만 선택하세요.** 입력 파일이 있는 폴더에서 실행합니다. 두 방법 모두 실제 계산을 제출합니다.

### A　계산 노드에서 sbatch를 사용할 수 있을 때

~~~bash
sbatch ~/python/PI-Polar/docs/run_stream.slurm --input input.csv --interval 60
~~~

위 스크립트는 계산 노드에서 다음 명령을 실행합니다. 직접 실행할 때는 계산 자원을 먼저 확보하세요.

~~~bash
python ~/python/PI-Polar/main.py run --mode standard --work work_standard \
  --input input.csv --execute --stream --interval 60
~~~

각 n의 입력 파일이 모두 완성되면 바로 제출합니다. 예를 들어 n=2를 최적화하는 동안 n=1 계산을 시작할 수 있습니다. max_active 한도가 차면 60초마다 빈자리를 확인합니다. 기본 간격은 300초입니다.

마지막 제출 후 관리 프로세스가 종료됩니다. 계산 종료까지 추적하려면 --watch를 추가하세요. 이 경우 전처리용 자원도 계속 점유하므로 B 방법을 권장합니다. --stream은 run에서 --execute와 함께 사용하며 --limit과 함께 쓸 수 없습니다.

### B　전처리와 제출을 별도 세션에서 관리할 때

~~~bash
sbatch ~/python/PI-Polar/docs/prepare_standard.slurm --input input.csv
~~~

배치 작업이 시작되고 입력 목록이 등록된 후 같은 경로의 별도 터미널에서 실행하세요. 이미 v1.2로 prepare 중이라면 아래 명령만 실행합니다.

~~~bash
PI=~/python/PI-Polar/main.py
python "$PI" submit --work work_standard --execute --watch --interval 60
~~~

첫 입력이 없어도 전처리가 진행 중이면 기다립니다. --watch를 빼면 현재 제출 가능한 작업만 한 번 제출합니다. 이후 같은 명령을 반복해도 대기·실행·완료 작업은 건너뜁니다. 실패한 계산은 retry 절차를 따르세요.

### 진행 상황 확인과 재개

~~~bash
PI=~/python/PI-Polar/main.py
python "$PI" status --work work_standard
python "$PI" analyze --work work_standard
~~~

같은 폴더의 전처리는 한 번에 하나만 허용합니다. 관리 명령은 상태 갱신 중 잠시 기다릴 수 있습니다. 전처리가 중단되면 resume --work work_standard로 재개하고 필요하면 B의 제출 명령을 다시 실행하세요.

> **버전 전환**　v1.1 관리 프로세스를 종료한 후 같은 설정과 RDKit 환경에서 v1.2를 사용하세요. 공유 저장소는 노드 간 파일 잠금을 지원해야 합니다. SUBMITTING 상태가 남아 있으면 squeue와 sacct에서 제출 여부를 먼저 확인하세요.

