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
| `build.sh` | 그림 재생성 + 컴파일 |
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

## 2. 이 레포에서 재현되지 않는 숫자가 있습니다 ★

본문과 SI의 대부분 숫자는 `docs/comparison_*.json`, `block_ablation.json`,
`pairblock_bootstrap.json`, `mmcsm-ppi/data/` 에서 **스크립트가 직접 계산**합니다.
제가 모든 그림 숫자를 레포에서 재계산해 `RESULTS.md`·`README.md`와 대조했고 전부 일치했습니다.

**그러나 다음은 작업 레포(`jaeohshin/prefold-dg-mechanism`)의 기록에서 옮겨 적은 것이고,
이 레포의 커밋된 아티팩트만으로는 다시 계산할 수 없습니다.** 원본 피클(6.8 GB)이 필요합니다.

| 숫자 | 어디에 쓰였나 |
|---|---|
| 공유 페널티 하나로 묶었을 때 ≈ 0.53, 폭 정규화로 0.59–0.62 (차이 0.049) | 본문 Methods, SI S2 |
| frozen-head branch ablation (`wz` −0.082/−0.087, `ws` −0.046, `wsi` −0.025) | SI S2 |
| 재현 표 (SKEMPI 0.622/0.597/0.744/0.798, HER2 0.546) | 본문 Reproduction, SI S1 |
| feature 추출 갭 추적 (0.492 → 0.451 → cosine 0.95 등) | SI S1 |
| 페널티 선택 표 5행 | SI S3 |
| LOFO 표와 weight sweep | SI S5 |

**이건 결정이 필요합니다.** 심사자가 "0.53은 어떻게 나온 수치냐"고 물으면 답이 있어야 합니다.
선택지는 (a) 투고 전에 원본 피클로 재실행해 JSON을 커밋, (b) SI에 "작업 레포 실험 기록,
`docs/EXPERIMENTS.md`의 해당 항목" 식으로 출처를 명시. 지금은 둘 다 안 되어 있습니다.
0.53은 Figure 1과 방법의 핵심 주장이라 (a)를 권합니다.

## 3. 레퍼런스 — 확인한 것과 못 한 것

10개 전부 출판사 기록이나 arXiv 메타데이터로 2026-12-22에 확인했습니다. 두 가지 주의:

- **`arXiv:2404.10457`은 맞습니다.** Bushuiev 외, *Revealing data leakage in protein
  interaction benchmarks*. 웹 검색을 하면 "그건 2310.18515다"라고 틀리게 알려줍니다 —
  2310.18515는 같은 그룹의 **다른** 논문(PPIformer/PPIRef, ICLR 2024)이고, 이 원고는
  **둘 다** 인용합니다(누출 측정 / `ppiformer` split). 나중에 누가 "오타"라고 고치지 않도록
  적어 둡니다.
- **Luo 외 (RDE-Network)** 는 bioRxiv DOI만 확인했고, ICLR 2023으로 인용했습니다.
  ICLR 서지정보를 한 번 확인해 주세요.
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
