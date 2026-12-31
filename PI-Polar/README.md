# PI-Polar 1.2

**서버 사용 설명서**　[GitHub에서 읽기](docs/PI-Polar_1.2_Guide_KO.md) · [PDF 11쪽](docs/PI-Polar_1.2_Guide_KO.pdf) · [Standard 설정](docs/standard.yaml) · [전처리 SLURM](docs/prepare_standard.slurm)

## 전처리 중 Gaussian 작업 제출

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

examples/ready는 v1.1 호환성 확인용 예시입니다.

폴리이미드 반복단위의 SMILES에서 n=1·2 모델을 만들고, 각 모델에서 선별한 구조를 Gaussian 16으로 계산한 뒤 정적 분극률 α(0;0)을 정리하는 Linux용 Python 프로그램입니다. 사용자 예시의 **말단 Ar–CH₃와 imide N–H**를 기준으로 작성했습니다. 입력 SMILES는 이미 고리화된 중성 분자입니다.

## 말단기 설정과 검증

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

## 1. 설치 및 첫 실행

압축을 풀고 `PI-Polar` 디렉터리에서 실행합니다. Python 3.10 이상을 권장합니다. RDKit 계산은 할당받은 CPU에 맞춰 `config.yaml`의 `threads`를 조절하세요.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python main.py --help
python -m unittest discover -s tests -v
```

가상환경 대신 기존에 사용하는 conda 환경에서도 같은 의존성을 설치할 수 있습니다. 초기 설정은 RDKit만으로 전처리가 가능한 `fast`입니다. Gaussian과 SLURM은 해당 서버에 설치된 프로그램을 사용합니다.

### 바로 확인할 수 있는 예시

`examples/ready`에 제공받은 SMILES로 직접 생성한 두 모델의 좌표와 작업 6개를 넣었습니다. Gaussian 계산 결과는 포함하지 않습니다. `Example_DA`와 `Example_DAHD`는 임시 이름입니다. 실제 물질명은 사용자의 Excel 두 열에 적어 주세요.

| 항목 | n=1 | n=2 |
|---|---:|---:|
| 분자식 | C29H18N2O5 | C57H32N4O10 |
| 수소 포함 원자 수 | 54 | 103 |
| 비선형 분자의 정상 진동 모드 수 | 156 | 303 |
| ETKDGv3 생성 시도 | 200 | 500 |
| 생성 후 MMFF94s 수렴 및 거리 검사 통과 | 67 | 471 |
| Gaussian 입력 | 3 | 3 |

```bash
python main.py status --work examples/ready
python main.py submit --work examples/ready --limit 1
```

두 명령은 작업을 제출하지 않습니다. 위 예시의 `PI00001/n2/structure.svg`에서 주황색은 새 Ar–N 결합, 청록색은 남은 말단입니다. 예시 한 건을 서버에서 실제로 시험할 경우 다음과 같이 실행합니다. `--execute`가 실제로 sbatch를 호출합니다.

```bash
python main.py submit --work examples/ready --id PI00001 --n 1 --limit 1 --execute
python main.py status --work examples/ready
python main.py analyze --work examples/ready
```

첫 작업의 `opt_g16.log`에서 마지막 Polar 단계의 `iso` 첫 열과 결과 파일 `Monomer` 시트의 `iso_au`를 대조하세요. 검증한 후 전체 조합으로 확대하는 것을 권장합니다.

## 2. CSV 또는 Excel로 시작하기

[CSV 예시](examples/input.csv)에서 두 번째 행을 교체하세요. CSV는 UTF-8, UTF-8 BOM, CP949를 지원하며 쉼표가 들어가는 이름은 큰따옴표로 감쌉니다. 결과는 기존과 같이 Excel로 저장됩니다.

```bash
# 새 CSV 양식이 필요할 때만 실행
python main.py init --input input.csv
# 기존 CSV로 standard 전처리
python main.py prepare --input input.csv --mode standard --work work_standard
```

validate, build, prepare, run에서 --input을 생략하면 현재 폴더의 Input.xlsx, input.xlsx, Input.csv, input.csv 중 하나를 찾습니다. 여러 파일이 있으면 --input으로 지정하세요. init을 옵션 없이 실행하면 Input.xlsx를 만듭니다.

### Excel 예시

기존 파일을 사용할 경우 `init`은 건너뛸 수 있습니다. 입력 파일은 첫 시트 또는 `Input` 시트의 1행에 헤더, 2행부터 조합 한 개씩 입력합니다. 열 순서는 자유입니다. 수식 셀은 문자열 값으로 변환해 주세요.

```bash
python main.py init
```

`Input.xlsx`가 이미 있으면 보존합니다. 생성된 예제 행을 실제 데이터로 교체하세요.

| Diamine | Dianhydride | PI_SMILES |
|---|---|---|
| Example_DA | Example_DAHD | `Cc1ccc(cc1)Oc2ccc(cc2)N3C(=O)c4c(C3=O)ccc(c4)-c5cc6c(cc5)C(=O)NC6=O` |

아래 명령은 입력을 검증하고 구조도를 만듭니다. 프로젝트는 기본적으로 `work` 아래에 생성됩니다.

```bash
python main.py validate --input Input.xlsx
```

확인 후 아래 두 방식 중 하나를 선택합니다. 이미 검증한 프로젝트에 대해서도 같은 입력으로 `prepare`를 실행할 수 있습니다.

**계산 노드에 접속해 직접 실행할 경우**

```bash
python main.py prepare --input Input.xlsx
```

**전처리를 SLURM 작업으로 실행할 경우**

```bash
sbatch templates/prepare.slurm --input Input.xlsx
```

배치 파일은 현재의 Python 가상환경이 SLURM 작업에 전달된다고 가정합니다. 클러스터에서 환경을 초기화하면 `templates/prepare.slurm` 안에서 가상환경과 필요한 모듈을 활성화하세요. 전처리 중에도 이미 생성된 입력을 제출할 수 있습니다.

```bash
python main.py submit --limit 1
python main.py submit --limit 1 --execute
python main.py status
python main.py analyze
```

계산 도중에도 `analyze`로 현재까지의 결과를 저장할 수 있습니다. 남은 작업을 자동 제출하고 300초마다 결과를 업데이트하려면 다음 명령을 실행합니다.

```bash
python main.py submit --execute --watch --interval 300
```

관리 프로세스를 계속 실행할 수 있는 세션에서 사용하세요. 중단해도 제출한 작업은 계속 실행되며, 같은 명령으로 다시 모니터링할 수 있습니다. `--watch`는 전체 프로젝트를 대상으로 합니다. 제출 횟수를 한 번으로 제한할 때는 `--limit`만 사용하세요.

계산 노드에서 `sbatch` 사용이 허용되는 환경에서는 아래와 같이 신규 작업에 대해 전처리부터 분석까지 한 명령으로 실행할 수도 있습니다.

```bash
python main.py run --input Input.xlsx --work batch_01 --mode fast --execute --watch
```

## 3. 결합 규칙 및 입력 오류

- original의 n=1은 원래 SMILES의 Ar–CH₃, imide N–H를 유지합니다. 3D 생성 전 전체 수소를 명시적으로 추가합니다.
- n=2는 첫 단위의 imide N에서 H 하나를 제거하고 두 번째 단위의 연결용 CH₃ 탄소를 제거합니다. 그 메틸이 붙었던 방향족 탄소와 첫 단위의 N 사이에 단일 결합을 만듭니다. 이후 capping에 따라 바깥쪽 말단을 처리합니다.
- original의 원자 수 계산에서 이량체는 단량체 2개에서 C 1개, H 4개를 뺀 조성입니다. 이는 모델에서 제거한 말단 원자 수를 나타냅니다.
- 선택 기준은 방향족 탄소에 단일 결합된 CH₃와 두 고리 카르보닐 사이의 중성 imide N–H입니다. 후보가 하나씩이면 SMILES의 작성 순서와 관계없이 인식합니다.
- 치환기가 많아 후보가 여럿인 경우, 실제 연결용 methyl 탄소만 `[CH3:1]`, imide N만 `[NH:2]`로 표시합니다. 다른 치환기의 메틸은 그대로 둡니다. 두 더미 원자를 사용할 때는 방향족 C에 `[*:1]`, imide N에 `[*:2]`를 붙입니다. 더미를 자동으로 CH₃와 H로 변환합니다.
- 후보가 불명확한 행, 원자가 오류, 다중 성분, 비중성 분자, 라디칼, 중복 항목을 `invalid_rows.csv`와 `Errors` 시트에 남깁니다. 같은 이름 쌍에 다른 SMILES가 있는 경우 두 행 모두 확인 대상으로 남깁니다. 구조가 동일한 별칭은 최초 행을 사용합니다.
- `structure.json`의 원자 번호는 입력을 읽은 순서에서 연결용 탄소를 제거한 뒤 수소를 추가하기 전의 1부터 시작하는 번호입니다. 재정렬된 canonical SMILES의 문자 위치와는 다를 수 있습니다.

예시에서 연결점을 명시한 표기는 아래와 같습니다.

```text
[CH3:1]c1ccc(cc1)Oc2ccc(cc2)N3C(=O)c4c(C3=O)ccc(c4)-c5cc6c(cc5)C(=O)[NH:2]C6=O
```

## 4. Conformer 탐색

| 모드 | 처리 순서 | Gaussian 후보 상한 |
|---|---|---:|
| fast | ETKDGv3 → MMFF94s → RMSD·에너지 선별 | 3 |
| standard | fast의 1차 후보 → GFN2-xTB tight 최적화 → 재선별 | 3 |
| accurate | standard → 최저 xTB 에너지 후보로 CREST 탐색 → 추가 후보를 GFN2-xTB로 다시 최적화하고 기존 xTB 후보와 함께 선별 | 5 |

`standard`에는 `xtb`, `accurate`에는 `xtb`와 `crest` 실행 파일이 필요합니다. 실행 파일 이름 또는 절대경로를 설정합니다. CREST 입력은 최적화한 구조 한 개이며 `crest_conformers.xyz` 앞에서부터 최대 20개를 사용합니다. 외부 프로그램이 실패하면 원인을 로그에 기록합니다. 사용자가 정한 모드를 유지하며, 해당 단계에서 유효한 후보가 하나도 남지 않은 경우 그 모델의 입력 생성을 중단합니다.

```bash
command -v xtb
command -v crest
python main.py prepare --input Input.xlsx --work project_xtb --mode standard
```

모드, 힘장, seed 또는 계산 조건을 바꿀 때는 다른 `--work` 경로를 사용합니다. `--config my_config.yaml`로 기본 설정 파일의 복사본을 지정할 수 있습니다. 준비 이후의 `submit`, `status`, `analyze`, `resume`은 저장된 설정을 사용합니다.

1. ETKDGv3로 좌표를 만들고 중원자 RMSD로 유사 구조를 줄입니다. 하나도 생성되지 않으면 random coordinates로 한 번 더 시도합니다.
2. MMFF94s 최적화가 수렴한 구조 중 원자 간 거리 검사를 통과한 것만 사용합니다. 파라미터가 없을 때 기본 동작은 해당 구조 중단입니다. `allow_uff: true`로 허용했을 때만 UFF를 사용하고 실제 힘장을 기록합니다.
3. 에너지 오름차순으로 대칭성을 고려한 중원자 정렬 후 이미 선택된 후보와 충분히 다른 구조를 남깁니다. 1차 후보 상한은 10/20개, 에너지 창은 10/15 kcal/mol, RMSD는 0.50/0.75 Å입니다. 숫자는 각각 n=1/2에 해당합니다.
4. xTB/CREST 모드에서는 xTB 수렴 표시, 좌표의 원소 순서, 원자 간 거리를 다시 확인합니다. xTB 에너지끼리 순위를 정합니다. 서로 다른 단계의 에너지는 합산하지 않습니다.

후보 수는 상한이며 실제 생성 개수는 분자와 RDKit 버전에 따라 달라집니다. 힘장 에너지만으로 전역 최저점이나 DFT 안정성을 보장할 수 없습니다. 입체화학이 있는 경우 입력에 입체 표기를 지정하세요.

## 5. Gaussian 및 SLURM 설정

| 항목 | 설정 |
|---|---|
| 구조 최적화와 진동수 | `#p B3LYP/6-31G(d) Opt Freq` |
| Link1 정적 분극률 | `#p B3LYP/6-31++G** Polar` |
| 전달 | `%OldChk=polyimide.chk`, `%Chk=polyimide_polar.chk`, `Geom=AllCheck Guess=Read` |
| 분극률 단계 옵션 | `SCF=Tight Int=UltraFine` |
| 전하와 다중도 | `0 1` |
| 계산 자원 | 노드 1개, g2, 24개 프로세서, Gaussian `%mem=48GB` |
| Gaussian 초기화 | `source /TGM/Apps/GAUSSIAN/g16.sh` |
| 실제 명령 | `g16 < opt_g16.gjf > opt_g16.log` |

원문 Polar 단계의 `B#LYP`는 `B3LYP`로 수정했습니다. 각 제목의 분자식과 ID는 구조에서 만듭니다. Gaussian의 `%mem`은 SLURM 메모리 요청과 별개이므로 클러스터에서 별도 지시문이 필요하면 프로젝트 생성 전에 `templates/g16.slurm`을 수정하세요.

각 작업은 별도 디렉터리를 사용합니다. `sbatch --parsable`의 Job ID를 저장하고 `sacct`, `squeue`, `g16.exit`, 표준 오류 파일과 계산 로그를 확인합니다. 기본 `max_active`는 이 프로젝트의 대기·실행 중 작업을 합해 40건입니다. 사용자의 전체 계정 사용량은 포함하지 않습니다. `--limit 1`로 1건만 시험할 수 있습니다.

`SUBMITTING` 상태에서 연결이 끊어진 경우 실제 제출 여부를 `squeue` 및 `sacct`에서 확인하세요. 정확한 ID를 모르는 작업은 자동 중복 제출하지 않습니다. 상태 조회 명령이 없고 노드가 비정상 종료되어 `g16.exit`도 없으면 수동 확인이 필요할 수 있습니다.

## 6. 수렴 확인과 분극률

`python main.py analyze`는 `work/results/PI_Polarizability_DB.xlsx`를 새로 작성합니다. 파일을 직접 편집했다면 분석 전에 별도 복사본을 저장하세요.

| 시트 | 포함된 정보 |
|---|---|
| Summary | n별 대표 conformer, α₁, α₂, α₂/2, α₂−α₁, 유효 개수, 평균·최솟값·최댓값·CV |
| Monomer, Dimer | 계산별 Opt 및 Polar 에너지, 진동수, α의 8개 값 × 3개 단위, 원본 경로 |
| Structures | 실제 생성 분자식과 SMILES, 결합 원자 번호, 후보 수, 구조 및 에너지 파일 경로 |
| Errors | 입력 오류, 전처리 실패, 계산 실패, 검토 사유 |
| History | 각 제출 시도, SLURM Job ID, 디렉터리 |
| Settings | 계산 조건, Python 및 RDKit 버전, 판정·집계 기준 |

### 대표값 채택 조건

- `Optimization completed`와 해당 Opt의 SCF 에너지, 정상 진동 모드 3N−6개를 확인합니다.
- 허수 진동수는 기본적으로 크기에 관계없이 `REVIEW`로 보냅니다. `imag_cutoff_cm1`에 예를 들어 −5를 지정하면 −5 cm⁻¹ 미만만 제외합니다. 음수 모드 개수와 최솟값은 항상 저장합니다.
- 생성한 입력과 출력 route가 일치하고 Opt → Freq → Polar 순서, Polar의 SCF 에너지 및 최종 정상 종료가 확인되어야 합니다. 앞 단계에서만 정상 종료된 로그를 제외합니다.
- 정적 `Alpha(0;0)`에서 `dipole orientation`을 우선하고 없으면 `input` 또는 `standard`를 표시합니다. 좌표계에 따라 tensor 성분이 달라질 수 있으므로 `orientation`을 함께 확인하세요.
- `iso`, `aniso`, `xx`, `yx`, `yy`, `zx`, `zy`, `zz`의 세 숫자를 모두 보존합니다. `_au`는 첫 열, `_esu24`와 `_SI40`은 각각 표에 표시된 10⁻²⁴ esu와 10⁻⁴⁰ SI 단위 값입니다. D 지수도 읽습니다. 대각합의 1/3과 iso를 대조합니다.
- 원자 순서와 최종 좌표의 거리 이상을 검사합니다. 거리 검사는 결합 손실과 원자 충돌을 선별하는 근사 기준입니다. 구조가 의심스러우면 `final.xyz`를 직접 검토하세요.
- `COMPLETED` 후보 중 n별로 **Opt 단계 전자 에너지**가 가장 낮은 구조를 선택합니다. Polar 단일점 에너지 및 Gibbs 자유에너지는 별도 저장합니다. `PARTIAL`은 완료된 후보만으로 계산된 잠정값입니다. 실패 결과는 평균에서 제외하며 미계산 값은 공란입니다.
- CV는 유효한 구조가 둘 이상일 때 모집단 표준편차 ÷ 산술평균 × 100으로 구합니다. DFT 최적화 중 여러 후보가 같은 구조로 수렴할 수도 있습니다. 평균과 CV는 투입한 후보 간 비교용입니다. 열역학적 평균이 아닙니다.
- α₂−α₁은 유한 모델에서 반복단위가 하나 증가했을 때의 차이입니다. 긴 사슬의 수렴이나 10 GHz 유전율은 별도 검증이 필요합니다.

로그 한 개나 발췌한 표는 아래처럼 로컬에서 확인할 수 있습니다. 일부 표만 있으면 파싱한 수치를 출력하되 계산 수렴을 확정하지 않습니다. 독립 파싱에는 원래 분자 정보가 없으므로 구조 대조 및 3N−6 검사에는 프로젝트 분석 명령을 사용하세요.

```bash
python main.py parse /path/to/opt_g16.log
```

## 7. 중단 및 재시도

| 명령 | 동작 |
|---|---|
| `python main.py optimize --id PI00001 --n 2` | 등록된 이량체 전처리만 실행 |
| `python main.py generate` | 최적화된 좌표에서 Gaussian 입력 생성 |
| `python main.py resume` | 미완료 전처리 재개, 완성된 Gaussian 입력 보존 |
| `python main.py retry` | 실패한 작업의 재시도 대상 확인 |
| `python main.py retry --id PI00001 --n 2 --conf c001 --create` | 새 시도 디렉터리와 입력 생성 |
| `python main.py submit --id PI00001 --n 2 --limit 1 --execute` | 해당 그룹의 준비된 작업 중 첫 건 제출 |

재시도는 `FAILED` 또는 `SUBMIT_FAILED`를 대상으로 최초 시도 외 최대 두 차례 같은 입력을 새 디렉터리에 복사합니다. 기존 체크포인트는 보존하며 새 시도는 처음부터 계산합니다. SCF 옵션 변경, 허수 모드 변위, 체크포인트 재시작은 자동으로 수행하지 않습니다. 입력과 템플릿을 직접 변경하면 무결성 검사가 `REVIEW`로 분류하므로 조건 변경은 새 프로젝트로 진행하세요.

프로젝트를 이동할 때는 `project.db`를 포함한 전체 폴더를 함께 옮깁니다. 고유 ID는 두 이름과 원래 SMILES를 기준으로 유지합니다. 같은 프로젝트에 새 목록을 등록하면 현재 목록의 항목만 다음 제출과 결과 요약에 포함됩니다. 이전 디렉터리는 보존합니다. 같은 폴더에서는 전처리 하나만 실행됩니다. 제출·조회·분석은 상태 갱신 시 잠시 서로 기다릴 수 있습니다. 파일 잠금을 지원하는 저장소를 사용하세요.

## 8. 구성과 검증 범위

- `pipolar/chemistry.py`에서 연결점, 원자 수, 결합, 구조도 및 거리 검사를 담당합니다.
- `pipolar/conformers.py`에서 ETKDGv3, 힘장, 외부 프로그램 및 후보 선별을 처리합니다.
- `pipolar/gaussian.py`에서 Gaussian 입력과 단계별 로그를 처리합니다.
- `pipolar/project.py`, `pipolar/scheduler.py`에서 Excel/CSV 입력, 상태 DB와 SLURM을 관리합니다.
- `pipolar/report.py`에서 최종 보고서를 만듭니다. `pipolar/cli.py`에 명령행 설정이 있습니다.

실제 RDKit으로 예시 n=1·2를 생성했습니다. 테스트의 Gaussian 로그는 사용자가 제공한 형식에 맞춘 합성 데이터입니다. SLURM, G16 실행 스크립트, xTB와 CREST 연동은 모의 실행 파일로 검증했습니다. 실제 서버의 프로그램 버전과 로그로 첫 작업을 확인하세요.

참고 문서

- [RDKit Python 문서](https://rdkit.org/docs/GettingStartedInPython.html)
- [xTB 구조 최적화](https://xtb-docs.readthedocs.io/en/latest/optimization.html)
- [CREST conformer 탐색](https://crest-lab.github.io/crest-docs/page/examples/example_1.html)
- [Gaussian 체크포인트 옵션](https://gaussian.com/wp-content/uploads/dl/gv6.pdf)
- [Gaussian 16 정적 분극률 표의 공개 예시](https://ccl.net/chemistry/resources/messages/2021/02/11.004-dir/index.html)
