# ΔΔG 예측 모델 — 평가용 저장소

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jaeohshin/ppi-ddg-boltz2/blob/main/demo.ipynb)
[![노트북 보기](https://img.shields.io/badge/노트북-출력_포함_열람-blue)](https://github.com/jaeohshin/ppi-ddg-boltz2/blob/main/demo.ipynb)
[![전체 기록](https://img.shields.io/badge/전체_기록-RESULTS.md-lightgrey)](../RESULTS.md)
[![License](https://img.shields.io/badge/license-MIT-green)](../LICENSE)

본 디렉토리는 **단백질–단백질 결합 자유에너지 변화(ΔΔG) 예측 모델**의 성능을 Google Colab
또는 로컬 환경에서 직접 재현하고 검증하기 위한 자료다. 확인 대상 주장은 하나다 —
**이 모델이 기존 방법인 mmCSM-PPI보다 정확하다.**

수록된 수치 중 신뢰를 전제로 하는 것은 없다. 전부 공개된 파일로 1분 이내에 재계산되며,
모델 적합 자체도 실행 시점에 수행된다.

## 바로 실행하기 (Google Colab)

GPU·설치·계정·다운로드가 모두 불필요하다. 링크를 열고 실행하면 된다.

| 노트북 | 용도 | 링크 |
|---|---|---|
| `demo.ipynb` (실행) | Colab에서 직접 실행. 저장소를 자동으로 내려받아 모든 표·그림을 재계산하고, 모델을 그 자리에서 적합시킨다 | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jaeohshin/ppi-ddg-boltz2/blob/main/demo.ipynb) |
| `demo.ipynb` (열람) | 실행 없이 결과만 확인. 출력이 포함되어 브라우저에서 바로 렌더링된다 | [GitHub에서 보기](https://github.com/jaeohshin/ppi-ddg-boltz2/blob/main/demo.ipynb) |

### Colab 실행 순서

1. 위 **Open In Colab** 배지를 연다. 런타임은 **CPU로 충분하다** (GPU 불필요).
2. **런타임 → 모두 실행**을 선택한다.
3. 첫 셀(Block 0)이 약 50초 소요된다 — 저장소 자동 클론과 구간당 10,000회 부트스트랩이
   포함된다. 이후 모든 셀은 즉시 출력된다.

## 구성 요소 및 리소스

| 구성 요소 | 위치 | 설명 |
|---|---|---|
| 시현 노트북 | [`demo.ipynb`](../demo.ipynb) | 5개 파트. 출력 포함 커밋 |
| 모델 입력 | [`pair_block.npz`](../pair_block.npz) | 변이당 128개 숫자, 5,817개 변이, 2.6 MB |
| 자체 추론 대조군 | [`pair_block_local.npz`](../pair_block_local.npz) | 같은 128차원을 **자체 Boltz 추론**으로 만든 것. 5,326개 변이, 1.1 MB. 별도 arm이며 노트북은 읽지 않는다 |
| 기존 모델 비교군 | [`mmcsm-ppi/data/release/`](../mmcsm-ppi/data/release) | mmCSM-PPI 저자 배포본 원본. 자사 모델·FoldX·Discovery Studio 예측값 포함 |
| 논문 신경망 예측값 | [`head_predictions/`](../head_predictions) | out-of-fold, 3 split × 3 seed, SHA-256 포함 |
| 본 모델 예측값 | [`reader_predictions/`](../reader_predictions) | out-of-fold, 3 split, SHA-256 포함 |
| 벤치마크 하네스 | [`mmcsm-ppi/`](../mmcsm-ppi) | 임의의 예측기를 동일 행에서 채점하는 독립 도구 |
| 전체 실험 기록 | [`RESULTS.md`](../RESULTS.md) | 수행 순서대로, **철회된 실험 포함** |

저장소 전체가 **9 MB**다. 특성 추출의 원본인 6.8 GB Boltz-2 표현은 포함되지 않으며,
검증에는 필요하지 않다 (재생성 방법은 아래 로컬 실행 절 참조).

## 데이터셋 요약

**SKEMPI 코호트** — 5,731개 변이, 333개 복합체. 단일 치환 71.9%, 나머지는 한 행에 최대 27개.
평가는 변이 10개 이상을 보유한 116개 복합체에서 수행된다.

세 가지 분할을 비교하며, 그 차이가 핵심이다.

| split | 그룹 기준 | 누출 |
|---|---|---|
| `rdenet` | PDB id — 해당 분야 통용 | 테스트 복합체의 **56%**가 학습 측에 근연 복합체 보유 |
| `hom99` | 사슬 서열 99% 동일성, 127개 그룹 | 미측정 |
| `holdoutprot` | SKEMPI 큐레이터의 `Hold_out_proteins` 열, 159개 그룹 | **0%** (같은 feature로 묶은 PPIformer fold에서 측정) |

**mmCSM-PPI 블라인드 세트** — 595개 변이, 68개 복합체. 본 모델이 예측 가능한 586개(66개
복합체)에서 전 방법을 동일 행으로 채점한다.

## 평가 지표

**Per-structure PCC** — 복합체 내부에서 Pearson 상관을 구한 뒤 복합체 단위로 평균한다.
복합체마다 난이도가 다르므로 전체를 섞어 계산한 상관(pooled)과는 다른 값이며, 후자는
일반적으로 더 높게 나온다.

**구간은 모두 복합체 단위 부트스트랩이다.** 변이 단위로 재표집하면 복합체 집합이 고정되어
분산이 과소평가된다. 두 모델의 차이는 항상 **쌍체(paired)** 로 계산한다 — 매 추출마다 두
모델을 동일한 복합체 집합에서 채점하므로, 구간은 차이에 귀속되며 개별 점수에 귀속되지 않는다.

mmCSM-PPI 비교에서는 Pearson·Spearman·RMSE·MAE를 함께 보고하며, 라벨 단위는 kcal/mol이다.
SKEMPI 측 라벨은 log10(Kd 비)이므로 **kcal/mol 환산 시 1.364를 곱한다.** 상관계수는 영향받지 않는다.

## 결과 요약

**1. mmCSM-PPI 블라인드 테스트** (동일 586개 변이, 저자 배포 예측값과 비교)

| | Pearson | RMSE |
|---|---|---|
| **본 모델** | **0.865** | **1.44 kcal/mol** |
| mmCSM-PPI | 0.702 | 2.04 kcal/mol |
| FoldX | 0.402 | 5.29 kcal/mol |

쌍체 차이 **+0.163, 95% CI [+0.06, +0.35]** — 구간이 0을 넘지 않는다.

**2. 58.4M 파라미터 신경망과의 비교** (동일 특성·동일 fold, split마다 재적합)

| split | 본 모델 | 신경망 | 차이 |
|---|---|---|---|
| `rdenet` | 0.6031 | 0.5893 | +0.0138 [−0.0236, +0.0539] (n.s.) |
| `hom99` | 0.5733 | 0.5049 | **+0.0684 [+0.0295, +0.1088]** |
| `holdoutprot` | 0.5788 | 0.5235 | **+0.0553 [+0.0212, +0.0877]** |

**3. 295,040개 중 128개** 특성만으로 동일 성능에 도달한다 (`pair block` 열, 노트북 Part 3).

## 검증 시 확인할 지점

아래는 본 프로젝트가 스스로 명시한 한계다. 독립적인 확인을 권한다.

**대표 수치는 느슨한 분할에서 산출됐다.** mmCSM-PPI는 블라인드 세트를 단백질이 아니라
**변이 개수**로 분할했다. 테스트 행의 88%가 학습 세트에도 존재하는 복합체 위에 있다.
비교 자체는 공정하나 — mmCSM-PPI도 동일 조건에서 학습했다 — 일반화 검정은 아니다.
엄격도를 높이면 우위는 단계마다 감소한다: +0.163 → +0.142 → +0.082 → **−0.388**.

**새로운 단백질 패밀리로는 일반화되지 않으며, mmCSM-PPI도 동일하다.** 패밀리를 제외하고
재적합하면 0.865에서 **0.555**로 하락한다. 패밀리가 새로운 7개 복합체에서는 두 방법 모두
실패한다 — mmCSM-PPI +0.306, 본 모델 −0.082. 다만 **이 7개에 판정을 붙이지 않았다.** 19개
행이고 그중 5개 복합체가 1행씩이며, 설계된 표본이 아니라 남의 블라인드 세트를 걸러 남은
것이기 때문이다. 서열 동일성을 직접 측정한 결과 6개는 학습 세트와 31~36%로 실제로 새롭고,
1XXM 하나는 98.9%라 애초에 새 패밀리가 아니었다(`mmcsm-ppi/identity_to_training.py`).
이를 제대로 측정할 데이터셋은 존재하지 않는다.

**`rdenet`의 우위는 유의하지 않다.** 13개 penalty 전부에서 구간이 0을 포함한다. 노트북은
두 차례 실행 중 유리한 쪽을 택하지 않고 `n.s.`로 표시한다 (`docs/SELECTION.md`).

**Discovery Studio의 공개 예측값은 실험값과 음의 상관을 보인다**, 파일 기재 그대로는.
부호 반전 시 논문 수치가 정확히 재현된다. 배포 상태 그대로 보고하며, 부호 오류의 귀속은
해당 파일로 판별할 수 없다.

**특성은 본 프로젝트가 생성한 것이 아니다.** 의존성 확인을 위해 Boltz 추론을 독립적으로
재수행했다. 전체 특성에서는 동등했고(+0.003 [−0.032, +0.022]), 128차원 블록에서는 재수행
쪽이 **0.03~0.04 낮았다.** 불리한 결과를 원인 복합체까지 포함해
[`docs/LOCAL_FEATURES.md`](../docs/LOCAL_FEATURES.md)에 기록했다.

## 로컬에서 직접 실행하기

```bash
git clone https://github.com/jaeohshin/ppi-ddg-boltz2.git
cd ppi-ddg-boltz2
pip install numpy pandas scipy matplotlib jupyter
jupyter notebook demo.ipynb        # 이후 Cell → Run All
```

임의의 다른 예측기를 **동일한 행**에서 mmCSM-PPI와 비교 (특성 불필요,
`pdb, mutations, prediction` 세 열 CSV):

```bash
cd mmcsm-ppi
python compare.py --release data/release --predictions yours.csv --name "your model"
```

원본 Boltz-2 표현에서 특성 캐시 재생성, 또는 295,040차원 전체 모델 재적합
([zenodo.org/records/20236663](https://zenodo.org/records/20236663), 6.8 GB):

```bash
python pair_block.py --pickles <dir>
python reproduce.py --pickles <dir> --split holdoutprot --verify-digest
```

2026-11-19 신규 실행이 커밋된 곡선을 13개 penalty 전부에서 3e-12 이내로 재현했다.

## 참고 문헌

- Rodrigues CHM, Pires DEV, Ascher DB. **mmCSM-PPI**: predicting the effects of multiple
  point mutations on protein–protein interactions. *Nucleic Acids Research*
  49(W1):W417–W424 (2021). doi:10.1093/nar/gkab273
- Jankauskaitė J, Jiménez-García B, Dapkūnas J, Fernández-Recio J, Moal IH. **SKEMPI 2.0**.
  *Bioinformatics* 35(3):462–469 (2019).
- Bushuiev A, Bushuiev R, Sedlar J, Pluskal T, Damborsky J, Mazurenko S, Sivic J.
  **Revealing data leakage in protein interaction benchmarks.** *ICLR 2024 Workshop on
  Generative and Experimental Perspectives for Biomolecular Design* (2024).
  arXiv:[2404.10457](https://arxiv.org/abs/2404.10457) — 위 표의 누출 비율(56%, 0%)은
  본 프로젝트가 아니라 이 논문의 **iDist** 측정값(iAlign의 alignment-free 근사)이다.
  단 **0%는 PPIformer가 릴리스한 fold**에 대한 측정이고, 우리 `holdoutprot`은 같은
  `Hold_out_proteins` feature로 묶었을 뿐 동일한 분할은 아니다(일치율 59%).
- Bushuiev A, Bushuiev R, Kouba P, Filkin A, Gabrielova M, Gabriel M, Sedlar J, Pluskal T,
  Damborsky J, Mazurenko S, Sivic J. **Learning to design protein-protein interactions
  with enhanced generalization.** *ICLR 2024*. arXiv:[2310.18515](https://arxiv.org/abs/2310.18515)
  — PPIformer 및 유사도 인지 분할(`data/split/ppiformer.csv`)의 출처.
  [PPIRef](https://github.com/anton-bushuiev/PPIRef) ·
  [PPIformer](https://github.com/anton-bushuiev/PPIformer)
- Park J, Kim D, Kim K, et al. **PreFold-dG**: estimating binding affinity of
  protein–protein interaction from intermediate representations of protein folding model.
  *Bioinformatics* 42(Suppl. 2):btag489 (2026). doi:10.1093/bioinformatics/btag489 —
  본 연구가 읽어 들이는 Boltz-2 표현의 출처.
  [github.com/LGAI-Research/PreFold-dG](https://github.com/LGAI-Research/PreFold-dG).
  정정 공지 *Bioinformatics* 42(12):btag850은 저자 각주만 바로잡은 것이며 수치는 바뀌지 않았다.
- Tao Y, et al. **Pythia-PPI**. *National Science Review* 12(6):nwaf231 (2025).
  doi:10.1093/nsr/nwaf231
- 위 두 논문에서 인용한 인쇄 수치와 그 평가 프로토콜은
  [`docs/PUBLISHED_FIGURES.md`](../docs/PUBLISHED_FIGURES.md)에 표째로 옮겨 두었다.
  **RMSE에는 두 논문 모두 단위를 적지 않았고**, Pythia-PPI는 폴드를 PDB 단위로 묶었다는
  서술이 없다 — 즉 그 행은 상동성이 통제된 결과가 아니다.

## 라이선스

본 저장소의 코드와 노트북은 **MIT**다 ([LICENSE](../LICENSE)).

`pair_block.npz`는 PreFold-dG 저자들이 Zenodo(record 20236663)에 공개한 데이터에서 파생된
특성값이다. 해당 Zenodo 레코드에는 **라이선스가 명시되어 있지 않으며**, PreFold-dG 코드의
BSD-3-Clause-LG 라이선스는 소프트웨어를 대상으로 하고 데이터를 언급하지 않는다. 어느 쪽도
파생 특성 파일의 재배포를 허용하거나 금지하지 않으므로, 이를 포함한 것은 판단에 따른 결정이며
그 경위는 [`docs/DEMO.md`](../docs/DEMO.md)에 기록했다.

같은 128차원을 **자체 Boltz 추론**으로 만든 `pair_block_local.npz`도 함께 포함했다. 이쪽은
라이선스 문제가 없다. 다만 성능이 0.03~0.04 낮아 시현에는 쓰지 않는다 — 노트북은
`pair_block.npz`만 읽는다. 두 파일은 같은 모델의 사본이 아니라 **서로 다른 arm**이며, 둘을
비교한 측정과 그 차이의 원인(복합체의 약 5분의 1에 국한된 파이프라인 결함)은
[`docs/LOCAL_FEATURES.md`](../docs/LOCAL_FEATURES.md)에 있다. 저자 배포본을 쓸 수 없게 되면
무엇을 치러야 하는지가 그 파일에 적혀 있다.

mmCSM-PPI 벤치마크 데이터는 원 저자(Rodrigues 외)가 정한 조건을 따른다.
