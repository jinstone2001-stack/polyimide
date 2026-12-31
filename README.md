# Polyimide

## PI-Polar 1.2

**서버 사용 설명서**　[GitHub에서 읽기](PI-Polar/docs/PI-Polar_1.2_Guide_KO.md) · [PDF 11쪽](PI-Polar/docs/PI-Polar_1.2_Guide_KO.pdf) · [Standard 설정](PI-Polar/docs/standard.yaml) · [전처리 SLURM](PI-Polar/docs/prepare_standard.slurm)

전처리 도중 준비된 입력을 자동으로 제출할 수 있습니다. [실행 방법 두 가지](PI-Polar/README.md) · [SLURM 예제](PI-Polar/docs/run_stream.slurm)

[한국어 사용법](PI-Polar/README.md) · [소스 코드](PI-Polar/) · [v1.2 ZIP 내려받기](https://github.com/jinstone2001-stack/polyimide/raw/refs/heads/feature/pi-polar-1.2/PI-Polar_1.2.zip)

Excel 또는 CSV의 반복단위 SMILES에서 n=1·2 구조를 만들고 conformer를 선별합니다. Gaussian 16 입력 생성, SLURM 작업 관리, 계산 수렴 판정, 정적 분극률 Excel 집계를 지원합니다.

![이량체의 주황색 Ar–N 결합과 청록색 말단](PI_dimer_ArN.png)

### 말단기 선택

[config.yaml](PI-Polar/config.yaml)의 `capping` 값은 `original`(기본), `H`, `CH3`, `C6H5`입니다. [양쪽 CH₃ 전용 설정](PI-Polar/docs/standard_CH3.yaml)은 standard 모드로 동작합니다. [설정 예시와 분자식](PI-Polar/docs/PI-Polar_1.2_Guide_KO.md)

### 시작하기

```bash
cd PI-Polar
python -m pip install -r requirements.txt
python main.py init --input input.csv
python main.py validate --input input.csv
```

예제 행을 실제 데이터로 교체하고 계산 환경에 맞게 설정값을 확인하세요. [예시 작업 6개](PI-Polar/examples/ready/)는 Gaussian 계산 전 단계입니다. 예시와 ZIP에도 이 브랜치의 [LICENSE](LICENSE)가 적용됩니다.

### 사용 조건

교육 목적으로만 무료 사용이 가능합니다. 그 외 사용, 코드 수정 및 재배포는 금지합니다. 사용 시 다음 출처를 표시하세요.

[jinstone2001-stack, polyimide](https://github.com/jinstone2001-stack/polyimide)
