# paper/ — 투고 전에 알아두셔야 할 것

이 디렉터리는 *Bioinformatics Advances* (OUP) 투고용 원고의 **뼈대**입니다.
Introduction과 Discussion은 비워 두었고, Methods·Results·표·그림·캡션은 채워져 있습니다.
아래는 제가 내린 판단과, 투고 전에 직접 확인하거나 결정하셔야 할 항목입니다.

## 무엇이 있는지

| 파일 | 내용 |
|---|---|
| `main.tex` | 본문. 현재 5페이지 (Intro·Discussion 채우면 6–7페이지) |
| `si.tex` | 보충자료 S1–S8, 3페이지 |
| `refs.bib` | 레퍼런스 10개 |
| `fig1_method.py` … `fig4_external.py` | 그림 생성 스크립트 |
| `figstyle.py` | 공통 스타일과 `fit_width()` |
| `figures/*.pdf` | 생성된 그림 |
| `verify_numbers.py` | 원고와 README의 숫자 179개를 재계산하고 대조 |
| `verified_numbers.json` | 위 스크립트의 출력 |
| `verify_figures.py` | **그림이 실제로 그린 좌표** 100개를 artist에서 되읽어 대조 |
| `build.sh` | 숫자 검증 → 그림 재생성 → 좌표 검증 → 컴파일 |
| `oup-authoring-template.cls`, `oup-abbrvnat.bst` | OUP 공식 템플릿 (CTAN, 2026) |

빌드: `./build.sh` (TeX 없으면 `TEX=` 로 지정). `build/`는 `.gitignore` 대상이라
PDF는 커밋되지 않습니다.

## 1. 저널 선택 — 확인이 남아 있습니다

*Bioinformatics Advances*는 *Bioinformatics*의 자매지로 범위는 같고 기준은 낮으며,
새 방법론보다 **자원·벤치마크·재평가**를 명시적으로 받습니다. 우리 원고가 그 모양입니다.

다만 **공식 author guidelines 페이지를 받아오지 못했습니다.** 검색 결과가 자매지
*Bioinformatics*의 것으로 돌아왔습니다. 투고 전에 직접 확인하셔야 할 것:

- article type (Original Paper가 맞는지)
- 분량 제한 — 자매지 *Bioinformatics*는 Original Paper 7페이지(약 5,000단어)입니다.
  현재 원고는 그 범위 안입니다.
- 현재 APC. 2024년 기준 할인가 $1,750이라는 수치만 찾았고, 현재 값이 아닐 수 있습니다.
- `\documentclass` 옵션(`contemporary, large`)이 이 저널 조판과 맞는지

## 2. 숫자 검증 — 2026-12-22에 한 바퀴 돌렸습니다 ★

### 2a. 이제 `./build.sh`가 숫자를 먼저 검사합니다

`verify_numbers.py`가 **이 레포에서 재현 가능한 원고 숫자 102개를 전부 재계산해 원고에
인쇄된 값과 대조**하고, 하나라도 어긋나면 **빌드를 세웁니다**. 현재 **179/179 일치**.

```bash
cd paper && python3 verify_numbers.py     # 표로 출력 + verified_numbers.json 기록
```

덮는 범위: 본문 **Table 1·2·3 전부**(FoldX·RMSE·MAE·CI, head 3-seed ensemble, clear 칸,
블록 arm 15칸), abstract와 Results의 `wz − all` paired difference 3쌍, 계층별 paired
difference(586/516/70/19행), 1XXM 민감도, SI S3 선택 규칙 5행과 여섯 행 분해, SI S4 확장
그리드와 argmax 내부성, SI S5 LOFO 표, SI S6 부호 반전, 네 split의 fold 수와
`holdoutprot` ≠ 릴리스 `ppiformer` 확인, **`README.md` 헤드라인 표**, 코호트 개수
전부. 상관계수는 **레포 자체 harness**(`mmcsm_bench.score`)로
계산하므로 원고가 인용한 바로 그 구간입니다.

**주의 — bootstrap draw 수.** 계층별 구간은 `analyse_homology.py`의 루프(10,000 draws,
seed 0, early stop 없음)로 계산해야 재현됩니다. `mmcsm_bench.score.paired_delta`는
4,000 draws여서 가장 작은 층(19행/7복합체)의 하한이 0.013 움직입니다. 스크립트 안에
그 이유를 주석으로 적어 뒀습니다.

### 2b. 찾아서 고친 오류 18건 ★

**1차(표·산술):**

| # | 무엇이 틀렸나 | 어디 | 고친 값 |
|---|---|---|---|
| 1 | SI S3 1행이 **1,237행 피팅의 숫자**를 1,231행 선택 결과로 달아 놓음 | SI S3 표, `docs/SELECTION.md` | ρ 0.8197→**0.8146**, r 0.8697→**0.8683**, RMSE 1.402→**1.408** |
| 2 | 같은 절 산문이 분해의 시작점을 0.8697로 적어, −0.0049와 +0.0014가 서로 안 맞음 | SI S3, `docs/SELECTION.md` | "0.8683 → 0.8648", 총 −0.0035 = 데이터 +0.0014 + argmax −0.0049 |
| 3 | "0.12 below (0.492 against 0.590)" — **0.492 대 0.590은 0.098** | SI S1 | "0.10 below", 0.12는 ten recycles 쪽으로 |
| 4 | "All five printed values lie inside the corresponding intervals" — 표는 **6행**, 구간은 **HER2 하나뿐** | SI S1 | 정확히 다시 씀 + HER2의 9개 제외 규칙 명시 |
| 5 | `wsi`만 점값 0.025 (두 arm은 0.0215, 0.0249) | SI S2 | **0.022–0.025** |
| 6 | without-1XXM 하한 **−1.445가 레포 어디에도 없음** | SI S5 | 스크립트 값 **−1.532** |

**2차(내부 정합성·인용·부호):**

| # | 무엇이 틀렸나 | 어디 | 고친 값 |
|---|---|---|---|
| 7 | "Every other baseline reproduces its printed value to two decimals" — **mmCSM-PPI는 0.687 대 인쇄 0.70**, ZEMu는 2.134 대 2.11 | SI S6 | FoldX만 두 자리로 재현된다고 정확히 씀 |
| 8 | "the difference ... stays between **+0.0014** and +0.0370" — α=1~31.6 구간의 최솟값은 **+0.0138** | SI S3 | **+0.0138**, Table 1이 하단을 인용한다는 점 명시 |
| 9 | "adding wsi to ws changes the score by at most **0.002**" — holdoutprot에서 **0.0032** | 본문 Results | **0.003** (controlled 한정 문구도 제거 — 세 split 모두 해당) |
| 10 | Table 2의 `wsi+ws` / holdoutprot 칸: 실제 **0.491460** | 본문 Table 2 | 0.492 → **0.491** |
| 11 | 누출 수치를 "**iAlign** measurements"라고 적음 — 논문은 **iDist**로 측정 | 본문 Methods | iDist(iAlign의 alignment-free 근사)로 정정 |
| 12 | **0%를 `holdoutprot`의 측정값으로 제시** — 실제로는 릴리스 `ppiformer` fold에 대한 측정 | 본문 Methods, Table 1 주 | 같은 feature로 묶었을 뿐 "측정이 아니라 구성상 물려받은 성질"이라고 명시 |
| 13 | `ppiformer`를 "the similarity-aware split"이라 설명 — 실제로는 **같은 `Hold_out_proteins`** 기반 + ΔΔG 층화, **fold가 4개** | 본문 Methods, SI S4 | 정확히 다시 씀 |

1·2번은 `docs/SELECTION.md`가 상류 원인이라 거기도 고쳤습니다.
`selection_study/*_PLAN.md` 두 곳에도 같은 0.8697이 남아 있는데, **사전등록 문서라
일부러 두었습니다** — 기록을 소급해 고치면 안 되므로.

**9번과 10번은 presentational 정리도 같이 했습니다.** abstract는 "costs 0.038"(양수),
Results는 "costs −0.038"(부호값)으로 같은 양을 반대 부호로 적고 있었습니다. Results를
"changes the score by ... : a cost only on the leaked split"으로 바꿨습니다.

### 2b-1. 레퍼런스 — 1차 출처로 확인 ★

- **"56% 누출"은 정확합니다.** arXiv:2404.10457 본문: *"iDist identifies 0% leakage compared
  to **56% leakage with a PPI code-based split (Luo et al., 2023)**"*, 그리고 *"On average,
  iDist detects 56% (57%, 57%, and 54%) of the test PPIs as leaked"*. 단 **측정 도구는
  iDist**이고, **0%는 PPIformer의 fold**에 대한 것입니다 → 오류 11·12.
- **PPIformer의 SKEMPI 분할이 곧 `Hold_out_proteins`입니다.** arXiv:2310.18515 본문:
  *"we divide SKEMPI v2.0 into 3 cross-validation folds based on the Hold_out_proteins
  feature, as originally proposed by the dataset authors"* + ΔΔG 층화 + 5개 distinct PPI를
  테스트용으로 미리 분리. 그래서 `ppiformer.csv`는 **fold가 4개**이고 340 PDB를 덮으며,
  우리 `holdoutprot.csv`(333 PDB, 3-fold)와 **일치율 58.6%로 다른 분할**입니다.
- **Luo 외 ICLR 2023 확인.** 11th ICLR, Kigali, 2023-05-01~05. 저자 6명 일치.
  OpenReview `_X9Yl1K2mD`를 bib에 넣고 bioRxiv DOI는 note로 내렸습니다.
- **`bushuiev2024leakage`는 arXiv가 아니라 워크숍 논문입니다.** *ICLR 2024 Workshop on
  Generative and Experimental Perspectives for Biomolecular Design (GEM)*. `@article` →
  `@inproceedings`로 고쳤습니다.
- **arXiv:2404.10457은 여전히 맞습니다.** 웹 검색은 틀린 ID를 알려줍니다 — 아래 §3 참조.

### 2b-2. 레포 문서도 같이 고쳤습니다 (오류 14)

`README.md`의 헤드라인 표가 `rdenet`을 **0.604–0.626, +0.015 [−0.023, +0.055]**로 적고
있었습니다. 0.604는 작업 레포 `table2_comparison.py`의 실행값이고 0.626은 커밋된 JSON
값이라 **두 실행을 섞은 하이브리드**였는데, 바로 아래에서 "Every row recomputes from this
repository — `python compare.py`"라고 주장하고 있었습니다. 그 주장이 거짓이었던 셈입니다.

커밋된 `docs/comparison_rdenet.json` 값(**0.603 – 0.626, +0.014 [−0.024, +0.054]**)으로
맞췄고, `hom99`의 CI 하한도 +0.030 → **+0.029**로 고쳤습니다(JSON 0.029467). 예전 실행
쌍(0.6040 / 0.6216, +0.0147)은 `RESULTS.md`에 연혁으로 남겨 두었습니다.

오류 11·12·13도 레포 문서에 그대로 있어서 같이 고쳤습니다:
`README.md`, `RESULTS.md`, `prefold_probe/splits.py`, `docs/DEMO.md`,
`review/README.md`, `compare.py`.

**재발 방지.** `verify_numbers.py`가 이제 **`README.md`의 헤드라인 표를 직접 파싱해**
JSON과 대조합니다(reader 칸과 head 칸). 0.604로 되돌려 보는 음성 테스트로 실제로
빌드가 서는 것을 확인했습니다.

### 2c. 작업 레포 기록과 대조해 확인한 것 (오류 없음)

`/data/work/PreFold`의 **git 히스토리**에서 꺼내 확인했습니다. 작업 트리에는 없습니다
(커밋 `23fb061`에서 축약). ada의 `/gpfs/jaeohshin/work/prefold-dg-mechanism`에는
`analysis/reproduction_gap/results/` 128개 파일이 디스크에 그대로 있습니다(HEAD 동일,
clean) — 다만 로컬 git 히스토리로 충분합니다.

| 숫자 | 원 기록 | 결과 |
|---|---|---|
| 공유 페널티 0.53–0.56 / 폭 정규화 0.59–0.61 | `1b43bce`, 2026-10-07 (b)(c), `head_vs_ridge_equivalence.log` | ✓ 0.5304/0.5894 (own), 0.5588/0.6067 (author). α 3e4–1e5로 **그리드 내부** |
| frozen-head ablation | `c2596ac`, `branch_ablation.log` | ✓ wz 0.0820/0.0872, ws 0.0457/0.0464, wsi 0.0215/0.0249 (→ 오류 5) |
| 재현 표 0.622/0.597/0.744/0.798 | 2026-10-07 (e), `reproduce_for_report.py`, `report_numbers.json` | ✓ 0.6216/0.5968/0.7436/0.798, 코호트 5,731/333/116 — **본문과 같은 코호트** |
| HER2 0.546 [0.483, 0.606] / 0.542 | 2026-10-07 (e), `her2_bootstrap.log` | ✓ 단 **Table S4의 9개 제외 규칙**에 의존 → 오류 4에서 명시 |
| feature 갭 0.492 / 0.468 / 0.590 | 2026-10-05, 2026-10-07 | ✓ 값은 맞고 격차 산술이 틀림 → 오류 3 |
| 131/328, ipTM r 0.485, 0.159→0.451 = 77% | 2026-10-09 계열 | ✓ 전부 일치 (class A = 12 complexes) |
| 라벨 5,471/5,471 WT, 99.3% mutant | 2026-10-06 `label_identity.py` | ✓ 정확히 일치 |
| cosine 0.95 (저자 대비) / 0.92 (자체 두 run) | 2026-10-09 | ✓ 둘 다 wz 기준으로 맞음 |

### 2d. 그림 좌표 검증 — `verify_figures.py` ★

`verify_numbers.py`는 표와 산문을 봅니다. 이건 **기하**를 봅니다. 그림 스크립트를 import한
뒤 matplotlib **artist에서 좌표를 되읽어** 같은 JSON과 대조합니다. 현재 **100/100 일치**.

```bash
cd paper && python3 verify_figures.py
```

무엇을 보는가:

| 패널 | 되읽는 것 |
|---|---|
| fig2a | 점 6개의 x좌표 = JSON의 reader/head 값, 덤벨 선이 정확히 그 둘을 잇는지, 인쇄된 라벨이 자기 점과 같은지, 누출 거터 문구 |
| fig2b | 곡선이 **13개 (α, δ) 쌍 그대로**인지, 굵은 구간이 `interval_excludes_zero`인 penalty를 **정확히** 덮는지, rdenet에는 굵은 선이 없는지 |
| fig3a | **막대 15개의 높이** = 각 arm의 best score (`axvspan` 하이라이트는 폭으로 걸러냄) |
| fig3b | 점 = paired delta, 수염 = `[lo, hi]` 정확히, 인쇄된 ±0.000, 색이 "0을 벗어나는가"와 일치하는지 |
| fig4a | **scatter 586점 전부**가 (measured, predicted)인지, 인쇄된 r·RMSE가 그려진 점들의 값인지, 점선이 y=x인지 |
| fig4b | 사다리 5행의 점 10개, 각 선이 자기 두 점을 잇는지, y축 소제목의 행 수(586/516/70/19) |

`fig1`은 측정값이 하나도 없는 모식도라 대상이 아닙니다 — 캡션에도 그렇게 적혀 있습니다.

**음성 테스트 통과.** `wz` 막대를 0.004만큼 밀어 보니 세 split 모두에서 잡히고
exit 1로 빌드가 섰습니다.

### 2d-1. PreFold-dG 원문 대조 — 오류 15~18 ★

PMC(PMC13501319, doi `10.1093/bioinformatics/btag489`)에서 **전문을 받아** 대조했습니다.

**정확히 일치한 것:**

| 우리가 인용한 것 | 원문 |
|---|---|
| Table 2 PreFold-dG 행 0.6109 / 0.5732 / 0.7500 / 0.7901, RMSE 1.6023 | 다섯 개 전부 일치 |
| Table 4 ΔΔG 0.611 / 0.573 / 0.750 RMSE 1.602, ΔG RMSE 1.719 / overall PCC 0.711 | 일치 |
| §3.1.1 분할 규칙 verbatim 두 문장 | **한 글자도 다르지 않음** |
| §3.1 per-structure 정의 verbatim ("at least 10 data points") | **한 글자도 다르지 않음** |
| "nine HER2-containing PDB entries (Table S4)" | 일치, per-fold 값은 Table S5·S6 |
| 정오표 *Bioinformatics* 42(12) btag850 | PMC 기록으로 확인 |

**고친 오류:**

| # | 무엇이 틀렸나 | 어디 | 고친 값 |
|---|---|---|---|
| 15 | 56%를 **PreFold-dG §4.2** 출처로 적어 둠 — **그런 절이 없습니다**(§4는 Conclusion, 하위절 없음). 이 논문은 누출 수치를 아예 인쇄하지 않습니다 | `docs/PUBLISHED_FIGURES.md` | Bushuiev 외 §3.1로 출처 정정 + verbatim 인용 |
| 16 | "the SKEMPI 2.0 set **as released by** Park 외: 5,731 / 333" — 논문이 보고하는 것은 **5,817 / 334**(§2.3 verbatim) | 본문 Methods | 5,817/334를 적고, 5,731/333은 1KBH(86변이)를 fold 파일이 할당하지 않아 **그들의 학습 코드가 떨어뜨린 뒤** 남은 수라고 명시 |
| 17 | "the **published** 58.4M-parameter network \citep{park2026prefolddg}" — 논문은 **파라미터 수를 인쇄하지 않습니다**. 58.4M은 **우리가 체크포인트에서 센 값** | 본문 Baselines | "counted here from that checkpoint rather than quoted, as the paper reports no parameter count" |
| 18 | HER2를 419행으로 적었는데 논문 §2.2는 **"contains 417 mutations"** | SI S8 | 두 수가 2만큼 다르다는 것을 명시(419는 GearBind 배포 파일 그대로) |

`VERIFICATION.md`의 "5,731 variants over **334** structures"도 아티팩트(333)에 맞춰 고쳤습니다.

**되돌리지 마세요 (오류 13 관련).** PreFold-dG §3.1.2는 PPIformer 분할을
*"clusters complexes by interface structural similarity"*라고 **느슨하게** 적고 있습니다.
우리의 옛 "similarity-aware split" 표현이 여기서 왔습니다. 그러나 PPIformer **본인 논문**은
*"we divide SKEMPI v2.0 into 3 cross-validation folds based on the `Hold_out_proteins`
feature"*라고 씁니다. interface similarity 작업은 **라벨 없는 PPIRef 데이터의 중복 제거**
쪽이지 SKEMPI fold가 아닙니다. 원고는 1차 출처(PPIformer)를 따릅니다 —
`docs/PUBLISHED_FIGURES.md`에도 적어 뒀습니다.

### 2e. 재실행이 필요하면 — 막혀 있지 않습니다

- 피클은 로컬에 있고 **해시 검증까지 끝났습니다**:
  `/data/work/PreFold/processed_data/skempi_{mut,wt}.pkl`의 SHA-256이 `docs/PROVENANCE.md`의
  고정값과 일치. 저자 Zenodo 릴리스(record 20236663)이지 우리 추출본이 아닙니다.
- 시간: 쉬는 머신 **약 20분**, 부하 걸리면 8시간. RAM 약 25 GB.
- **그리드를 넓히세요.** `reader.py::_block_gram()`이 `G /= p`로 끝나므로 공유 페널티는
  `Σ_b p_b · G_b`이고 고윳값이 약 147,456배 큽니다. 13점 그리드(상한 1e3)를 벗어나니
  `10^-3…10^9`에 argmax 내부성 검사를 붙여야 합니다 — `pair_block.py`가 128폭 arm에 쓰는 패턴.

## 3. 레퍼런스 — 확인한 것과 못 한 것

10개 전부 출판사 기록이나 arXiv 메타데이터로 2026-12-22에 확인했습니다. 두 가지 주의:

- **`arXiv:2404.10457`은 맞습니다.** Bushuiev 외, *Revealing data leakage in protein
  interaction benchmarks* (ICLR 2024 GEM workshop). 웹 검색을 하면 "그건 2310.18515다"라고
  틀리게 알려줍니다 — 2310.18515는 같은 그룹의 **다른** 논문(PPIformer, ICLR 2024)이고,
  이 원고는 **둘 다** 인용합니다(누출 측정 / `ppiformer` split). 나중에 누가 "오타"라고
  고치지 않도록 적어 둡니다. 2026-12-22에 두 논문 **본문을 직접 받아** 확인했습니다 (§2b-1).
- **Luo 외 (RDE-Network)** 의 ICLR 2023 서지를 확인해 bib을 고쳤습니다 (§2b-1).
  OpenReview `_X9Yl1K2mD`, bioRxiv DOI는 note로.
- PreFold-dG 저자명은 PMC 기록에서 가져왔습니다. `docs/PUBLISHED_FIGURES.md`에 적힌
  **정오표(*Bioinformatics* 42(12), btag850)** 는 편집상 수정이라 인용하지 않았습니다.
  필요하면 추가하세요.

## 4. 제가 내린 판단 — 다시 보실 만한 것

- **Discovery Studio를 본문 Table 3에서 뺐습니다.** 릴리스에 실린 예측의 부호가 출판된 값과
  반대(−0.414 vs +0.39)인데, 어느 쪽 잘못인지 레포가 미해결로 남겨 둔 상태입니다. SI S6에
  사실만 적었습니다. 본문에 넣고 싶으시면 각주가 반드시 따라가야 합니다.
- **`rdenet`의 reader 점수를 범위(0.603–0.626)로 적었습니다.** 같은 선택 절차가 두 번
  다른 페널티를 골랐기 때문입니다. 심사자가 "왜 하나로 못 적느냐"고 물을 수 있습니다.
  Figure 2b가 페널티 전체 곡선을 보여주는 이유가 이것입니다 — 단일 α에 기대지 않습니다.
- **LOFO를 넣었습니다.** 발표자료와 demo에서는 뺐지만, 논문에서는 심사자가 반드시 묻는
  지점입니다. 비대칭(mmCSM-PPI는 해당 패밀리를 봤고 우리는 못 봤음)을 본문과 SI 양쪽에
  명시했습니다.
- **Figure 1에는 측정값이 하나도 없습니다.** 블록 폭만 표시하고, 캡션에 그 사실을 적었습니다.
- 제 해석·논증은 넣지 않았습니다. Results는 "무엇을 어떻게 재서 얼마가 나왔다"만 씁니다.
  Conclusion도 측정 결과의 요약입니다. 의미 부여는 Discussion에 남겨 두었습니다.

## 5. 그림을 수정하실 때 ★

`figstyle.py`의 `fit_width()`가 각 그림 PDF의 **폭을 정확히 6.93 in**으로 맞춥니다.
`main.tex`는 `width=\textwidth`로 넣는데, 두 값이 같아야 **폰트 크기가 설계한 pt 그대로**
지면에 올라갑니다. 그래서:

- 그림 스크립트에서 `figsize`를 직접 바꾸지 마세요. `fit_width()`가 알아서 맞춥니다.
- `\includegraphics`에 `scale=`이나 다른 `width=`를 쓰지 마세요. 쓰는 순간 폰트가 같이
  커지거나 작아집니다.
- 본문 글자는 9 pt입니다. 그림 글자는 8.3–13.5 pt로, 본문보다 크거나 같게 맞췄습니다.
- 색은 Okabe–Ito(색맹 안전)입니다. 파랑 = 우리 모델, 주황 = 비교 대상,
  파랑 명도 3단계 = split을 누출 정도 순으로.

## 6. 아직 비어 있는 것

- 저자명, 소속, 교신저자, ORCID
- Author contributions / Acknowledgments / Funding
- Introduction, Discussion
- `\received` / `\revised` / `\accepted` 날짜
- Graphical abstract — 이 저널이 요구하는지 확인 필요 (`\otherabstract`로 넣을 수 있고,
  Figure 1을 그대로 쓰면 됩니다)

## 7. 열려 있는 실험 하나

mmCSM-PPI 저자에게 **릴리스의 training-set 예측 컬럼이 out-of-fold인지** 물으면
LOFO 비교의 유일한 비대칭이 사라집니다. 답 하나로 SI S5의 "undetermined"가
제대로 된 양방향 비교가 됩니다. 투고 전에 메일 한 통 보낼 가치가 있습니다.
