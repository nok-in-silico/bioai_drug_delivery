# 뱀독(3FTx) 트랙 착수 가능성 조사

작성일: 2026-12-30
조사 방식: 웹 조사 자동 실행(야간 작업 3/3). 사람이 지켜보지 않는 상태에서 수행.
이 저장소는 학부생의 재현·검증 연습이며 새로운 발견을 주장하지 않습니다.

---

## 한 문단 결론

**측정값(Kd, IC50 등)이 기계가독 형태로 붙어 있는 공개 3FTx 결합체 자료는 없습니다.**
기준 논문(Vázquez Torres 외, Nature 2025)은 구조 3개를 PDB에 공개했으나
Source Data 파일이 없고 보충자료는 PDF뿐이며, 전용 코드/데이터 저장소도 없습니다.
손으로 뽑을 수 있는 친화도 값은 결합체 4개 수준이고 BLI·SPR가 섞여 있습니다.
따라서 **"서열·구조로 중화 효능을 예측"하는 과제는 현재 만들 수 없습니다.**
착수 가능한 것은 (1) 서열 수준 분류 과제와 (2) 측정값이 필요 없는 구조 재현 과제뿐입니다.
LNP 트랙의 교훈("구조는 많은데 측정값이 없다")이 뱀독 쪽에서도 그대로 재확인되었습니다.

---

## 0. 이번 조사의 한계 (먼저 읽을 것)

- 이번 실행 환경은 사용자 환경과 **다릅니다.** 샌드박스 프록시 허용목록 때문에
  `rest.uniprot.org`, `files.rcsb.org`, `huggingface.co`, `files.ipd.uw.edu`,
  `api.esmatlas.com`, `download.pytorch.org`가 전부 HTTP 403이었습니다.
  따라서 **"내려받을 수 있다"는 서술은 문서상 경로이지, 이번에 실제로 받아본 것이 아닙니다.**
  실제 수치 조회는 웹 도구(브라우저 경유)로 했습니다.
- 이번 실행에서 실제로 받아 돌려본 것은 ProteinMPNN 하나뿐입니다(4절 참조).
- 못 읽은 자료는 6절에 남겼습니다.

---

## 1. 3FTx 중화 결합체(de novo binder) 설계 논문

### 1.1 기준 논문 — Vázquez Torres 외 (2025)

| 항목 | 내용 |
|---|---|
| (a) 서지 | Vázquez Torres S, Benard Valle M, Mackessy SP, …, Jenkins TP, Baker D. *De novo designed proteins neutralize lethal snake venom toxins.* **Nature 639(8053):225–231 (2025-01-15).** doi:10.1038/s41586-024-08393-x · PMID 39814879 · PMCID PMC11882462 |
| (b) PDB | **9BK7** SHRT 설계체 apo · **9BK5** LNG 설계체 + α-cobratoxin 복합체 (X선, 2.68 Å, 2024-04-26 기탁 / 2024-10-09 공개) · **9BK6** CYTX_B10 + *N. pallida* 시토톡신 |
| (c) 저장소 | **전용 GitHub/Zenodo 없음.** Code availability는 범용 저장소 `RosettaCommons/RFdiffusion`의 binder-design 절만 가리킴 |
| (d) 라이선스 | 논문 본문 **CC BY 4.0** (초판 CC BY-NC-ND → CC BY로 변경됨) · PDB 좌표 **CC0 1.0** · RFdiffusion 코드 **BSD** |
| (e) 재배포 | PDB 좌표: 가능(CC0, 출처 표기 권장). 논문 PDF: 저장소에 넣지 않음(방침). 그림 속 수치: 기계가독 파일이 없어 **손으로 전사해야 하며, 전사본은 출처·측정법을 함께 적어야 함** |

**보충자료 구성 (중요):** Supplementary Information PDF(그림 1–10, 표 1), Reporting Summary PDF,
Peer Review File PDF. **Source Data 파일 없음.**

**논문이 보고한 측정값 (본문·그림에서 읽은 것, 전사 시 재확인 필요)**

| 결합체 | 표적 | 초기 Kd | 최적화 후 Kd |
|---|---|---|---|
| SHRT | ScNtx (단사슬 α-뉴로톡신 컨센서스) | 842 nM (BLI) | 0.9 nM (SPR) / 0.7 nM (BLI) |
| LNG | α-cobratoxin (*Naja kaouthia*, 장사슬) | 1.3 µM (BLI) | 1.9 nM (SPR) / 6.7 nM (BLI) |
| CYTX | *N. pallida* 시토톡신 | 271 nM (SPR) | — |
| CYTX_B10 | *N. pallida* 시토톡신 | 740 nM | — |

중화: SHRT·LNG는 1:1 몰비에서 전기생리 수준 완전 중화, 생쥐 전배양 1:10에서 각각 100% 보호.
독소 투여 15분 뒤 구제 투여 1:10에서도 둘 다 100%, 1:5에서 SHRT 100% / LNG 80%.
30분 뒤 1:10에서 SHRT 100% / LNG 60%. CYTX는 피부괴사 병변을 유의하게 줄이지 못함.

> **주의 — 점검표 2번(단위 호환성).** 위 표는 BLI와 SPR, 초기체와 최적화체가 섞여 있습니다.
> 이것들을 하나의 log 축에 올리는 순간 55단계(pmol + %-of-WT)의 오류를 반복하게 됩니다.
> 측정법별로 분리하지 않고 합치지 마십시오.

### 1.2 ToxBind (재현 시도 저장소)

| 항목 | 내용 |
|---|---|
| (a) | `github.com/hemeai/ToxBind` — "De novo antivenom minibinders using BindCraft" |
| (b) | 표적 구조 1QKD(에라부톡신), 1YI5(α-cobratoxin), 7Z14, 5NQ4(시토톡신), 9BK6 언급 |
| (c) | GitHub 공개. 설계 결과는 `final_results.csv`. 궤적 애니메이션·그림은 Google Drive(저장소 밖) |
| (d) | **MIT** |
| (e) | 재배포 가능(MIT). **단, 실험 검증이 전혀 없음** — 저장소 스스로 "NOT yet experimentally validated"라고 명시 |

**의미:** 설계 서열은 얻을 수 있으나 정답(측정값)이 없습니다.
이것을 "벤치마크"로 쓰면 in silico 지표를 정답으로 착각하는 전형적 함정에 빠집니다.
참고 자료로만 두십시오.

### 1.3 그 밖 — 미확인 단서

- Odin-Multi (bioRxiv 2026, specificity-driven binder design). 3FTx 포함 여부 **미확인**.
- Nature Biotechnology의 관련 항목(s41587-025-02575-2)은 연구 하이라이트로 보이며
  별도 1차 논문인지 **미확인**.

---

## 2. 공개 뱀독 독소 서열·주석 데이터베이스

### 2.1 UniProtKB (사실상 유일한 원천)

- "Animal Toxin Annotation Project(Tox-Prot)"는 별도 DB가 아니라
  **UniProtKB/Swiss-Prot 안의 큐레이션 프로그램**입니다. VenomZone은 그 열람용 포털입니다.
- **건수 (2026-12-30 조회, facet count):**
  질의 `cc_similarity:"three-finger toxin"` → **reviewed(Swiss-Prot) 537건 + unreviewed(TrEMBL) 106건 = 643건**
- 내려받는 법 (로그인 불필요, REST):
  ```
  # FASTA
  https://rest.uniprot.org/uniprotkb/stream?query=cc_similarity:%22three-finger%20toxin%22%20AND%20reviewed:true&format=fasta

  # 표(TSV) — 주석 열 포함
  https://rest.uniprot.org/uniprotkb/stream?query=cc_similarity:%22three-finger%20toxin%22%20AND%20reviewed:true&format=tsv&fields=accession,id,protein_name,organism_name,length,sequence,cc_function,ft_disulfid,xref_pdb

  # 건수만 확인
  https://rest.uniprot.org/uniprotkb/search?query=cc_similarity:%22three-finger%20toxin%22&size=0&facets=reviewed&format=json
  ```
- 형식: FASTA / TSV / JSON / XML
- 라이선스: **CC BY 4.0** (UniProt LICENSE 파일 명시). 재배포 가능, 출처 표기 필요.
- 질의 검증: 위 질의로 P83302(Neurotoxin Oh9-1, 킹코브라), U3FAE1(Fulditoxin),
  B3EWF8(Mipartoxin-1)이 반환됨을 확인했습니다.

> **주의.** `family:"snake three-finger toxin family"` 질의는 **0건을 반환합니다.**
> `cc_similarity:` 를 쓰십시오. 빈 결과를 "자료 없음"으로 오독하지 않도록 기록해 둡니다.

### 2.2 VenomZone (expasy.org)

- Swiss-Prot 독소 주석의 열람용 포털. 독소 작용 기전별(예: postsynaptic neurotoxin)로 분류.
- postsynaptic neurotoxin 페이지에 총 **660건** 표시, 종별 건수 제공, 과(family)별 재정렬 가능.
- **자체 다운로드 기능 없음** — 모든 링크가 uniprot.org 질의로 연결됨.
- 결론: 탐색·분류 확인용으로는 유용하나, 자료 취득은 2.1의 UniProt REST로 하면 됩니다.

### 2.3 구조

- PDB(RCSB/PDBe). 좌표는 **CC0 1.0 (공개 도메인)**, 재배포 가능.
  RCSB 프로그래밍 API 자료도 동일하되, 외부 자원에서 통합된 항목은 원 제공자 조건을 따름.
- UniProt TSV의 `xref_pdb` 열로 3FTx 항목에 연결된 PDB 코드를 한꺼번에 얻을 수 있습니다.

---

## 3. 중화 활성 측정값 — 핵심 질문 (결론: 쓸 만한 공개 자료 없음)

조사한 경로와 각각이 막힌 이유:

| 경로 | 측정값 유무 | 왜 못 쓰는가 |
|---|---|---|
| Vázquez Torres 2025 (Nature) | 있음 (Kd 4개 + 생체 내 보호율) | **Source Data 없음.** PDF 본문·그림에서 손 전사. n이 한 자리. BLI/SPR 혼재 |
| ToxBind (GitHub) | 없음 | 저장소 스스로 실험 검증 없음을 명시. in silico 지표뿐 |
| AChBP 친화도 프로파일링 (Palermo 외, *Int J Mol Sci* 24:16769, 2023) | **정성만** | 형광 감소량을 high/medium/low로 기술. 저자들도 정량화는 향후 과제라 명시. 독액 6종 |
| 안티센스 펩타이드 (Biruš 외, *Molecules* 2025, doi:10.3390/molecules30040903) | Kd 4개 | 표적이 ammodytoxin A(PLA2)로 **3FTx 아님**. 펩타이드–펩타이드 결합, 100% DMSO 조건. Zenodo 10.5281/zenodo.14524531 |
| 뱀독 LD50 자료 모음 | 있음 | **종 × 전체 독액** 단위. 독소×결합체 쌍 단위 예측에 쓸 수 없음 |
| BindingDB / SAbDab 계열 | 미확인 (6절) | 독소 항원 포함 여부 확인 못 함 |

**이것이 뜻하는 바.**
LNP 트랙에서 내린 결론 — 병목이 알고리즘이 아니라 **측정 표준화의 부재** — 가
뱀독 쪽에서도 성립합니다. 다만 성격이 다릅니다.
LNP에는 표준화되지 않은 측정값이 **많이** 있었습니다.
뱀독에는 표준화 이전에 **측정값 자체가 공개되어 있지 않습니다.**

따라서 다음 문장은 지금 시점에서 만들 수 없습니다.

> ~~"같은 조건에서 잰 여러 결합체 중 어느 쪽이 더 잘 중화하는지,
> 서열·구조만 보고 순위를 매길 수 있는가"~~

순위를 매길 대상(여러 결합체의 같은 조건 측정값)이 공개 자료에 존재하지 않습니다.
이 벽을 인정하고 과제 형태를 바꾸는 것이 5절의 작업안입니다.

---

## 4. CPU만으로 돌릴 수 있는 도구 현황

사용자 환경 전제: **CPU 2코어, GPU 없음.** `huggingface.co`와
`dl.fbaipublicfiles.com`이 차단된 적 있음.

| 도구 | 라이선스 | 가중치 위치 | CPU | 판정 |
|---|---|---|---|---|
| **ProteinMPNN** | **MIT** | **저장소 안에 동봉** (`vanilla_model_weights/` 등) | **가능 — 이번에 실제 확인** | **바로 쓸 수 있음** |
| RFdiffusion | BSD | `files.ipd.uw.edu/pub/RFdiffusion/` | README가 CUDA 전제(`--gpus all`, CUDA 11.1 환경파일). CPU 가부 미기재 | 2코어로는 비현실적 |
| Boltz (Boltz-2) | MIT | README에 호스트 미기재(설치 후 자동 취득 추정, 미확인) | 지원되나 "GPU보다 현저히 느림"이라 명시 | 보류 — 호스트 확인 필요 |
| ESMFold | — | huggingface / dl.fbaipublicfiles.com | — | **사용자 환경에서 차단된 바로 그 호스트**. 대안 미확인 |

### 4.1 ProteinMPNN — 이번 실행에서 실제로 확인한 것

```
git clone --depth 1 https://github.com/dauparas/ProteinMPNN.git
```

- 가중치가 저장소에 함께 들어옵니다. `vanilla_model_weights/` 전체 **26 MB**,
  기본 체크포인트 `v_48_020.pt` **6.7 MB**. **huggingface가 필요 없습니다.**
- 라이선스: MIT (재배포 가능, 다만 이 저장소에는 복사하지 말고 링크만 걸 것).
- **CPU 실행 확인 (2스레드):** 동봉 예제 `inputs/PDB_complexes/pdbs/4YOW.pdb`,
  사슬 A·B 재설계, 8서열 생성 → **20.4초** (전체 복합체 693잔기 기준, 벽시계 23.7초).
  3FTx 복합체는 훨씬 작으므로(α-cobratoxin 71잔기 + LNG 결합체 121잔기 ≒ 192잔기)
  수 초 안에 끝납니다.
- 주의: 실행 인자에 `--device cpu` 는 **없습니다**(인식 안 됨). 자동 감지합니다.

> 전제: torch가 설치되어 있어야 합니다. 이번 샌드박스에서는 `download.pytorch.org`가
> 차단되어 PyPI 기본 휠(CUDA 동봉)로 설치했습니다. 사용자 환경에서는
> `--index-url https://download.pytorch.org/whl/cpu` 로 CPU 전용 휠을 받는 편이
> 가볍습니다(해당 호스트 접근 가능할 때).

---

## 5. 첫 3단계 작업안

원칙: **각 단계는 CPU 2코어로 하루 안에 끝나야 하고, 사전 등록 가능한 예측
(맞았는지 틀렸는지 판정되는 문장)을 포함해야 한다.**
측정값이 없으므로 **효능 예측 과제는 넣지 않았습니다.**

### 단계 S1 — 3FTx 서열 집합 구축 + 지름길 감사 (반나절)

하는 일: UniProt REST로 537(+106)건을 받아 중복 제거, 70% 동일성으로 군집화,
기능 주석(α-뉴로톡신 단사슬/장사슬, 시토톡신, 무스카린성 등) 분포 집계.

사전 등록 예측:
- **P1.** reviewed 537건에서 완전 동일 서열 제거 후 남는 고유 서열 **≥ 450개**
- **P2.** 서열 길이 + 시스테인 개수 **두 특징만으로** 단사슬 대 장사슬 α-뉴로톡신을
  **MCC ≥ 0.80** 으로 가른다
- **P3.** 70% 동일성 군집 수 **≥ 150개**

판정의 의미: **P2가 맞으면 "서열로 아형을 분류한다"는 과제는 지름길로 풀리는 것이므로
S2를 그 형태로 진행하지 않고 버립니다.** 지름길을 먼저 찾는 것이 이 단계의 목적입니다.

점검표 연결: 1번(표본 독립성 — 같은 종·같은 연구에서 온 서열을 독립으로 세지 말 것),
3번(특징 분산 — 돌리기 전에 각 특징의 분산을 출력), 13번(기준선 대조).

### 단계 S2 — 아형 분류, 군집 단위 홀드아웃 + 섞기 대조 (하루)

하는 일: S1에서 P2가 기각된 경우에만 진행. 특징은 아미노산 조성 + 길이 +
시스테인 간격 패턴(**ESM 임베딩은 쓰지 않음** — 가중치 호스트 차단 위험 회피).
군집 단위 5-겹 교차검증, **군집 블록 안에서** 라벨 섞기 100회.

사전 등록 예측:
- **P4.** 실제 군집 단위 MCC가 블록 보존 섞기 분포의 **95퍼센타일을 넘는다**
- **P5.** 전역 섞기 기준으로 재면 P4의 분리폭이 **더 크게 나온다**
  (44단계에서 +0.344 → +0.286으로 줄었던 것과 같은 방향)

음성 결과도 그대로 기록합니다. 넘지 못하면 "서열만으로는 안 된다"가 결과입니다.

점검표 연결: 1번(무효 분포를 전역으로 섞지 말 것 — 블록 안에서), 3번, 5번, 13번.

### 단계 S3 — 9BK5 계면 재현: ProteinMPNN 서열 회복 (하루)

**이 단계가 측정값 벽을 우회하는 유일한 길입니다. 구조만으로 판정됩니다.**

하는 일: 9BK5 좌표를 받아(CC0) 독소 사슬 B(α-cobratoxin)를 고정한 채
결합체 사슬 A만 ProteinMPNN으로 재설계하고, 공개된 LNG 결합체의 실제 잔기와
얼마나 일치하는지(서열 회복률) 잽니다.

사전 등록 예측:
- **P6.** 계면 잔기(독소까지 4.5 Å 이내)의 회복률 **≥ 40%**
- **P7.** 계면 잔기 회복률이 **비계면 잔기 회복률보다 높다**
- **P8.** 결합체 사슬 A의 회복률이 독소 사슬 B(천연 단백질)보다 **높다.**
  LNG 결합체는 RFdiffusion + **ProteinMPNN으로 설계된** 단백질이므로, 같은 도구를
  다시 돌리면 자기가 고른 서열을 자기가 되찾는 구조다. 천연 단백질 회복률은 보통
  40~50% 선이지만 ProteinMPNN 설계 단백질은 그보다 높게 나오는 것이 알려져 있다
- **P8 이 맞으면 P6(계면 40%)은 의미가 없어진다.** 도구가 동작한다는 증거일 뿐
  계면을 이해했다는 증거가 아니다. 그 경우 S3는 "도구 동작 확인"으로만 적고 닫는다

음성 대조: 좌표를 무작위 회전시킨 입력, 그리고 계면 정의를 무작위 잔기 집합으로
바꾼 입력에서의 회복률.

점검표 연결: 4번(오라클 누수 — 실제 서열을 어떤 형태로도 입력에 넣지 말 것),
3번(nan 증상 기억), 9번(사전 등록 항목을 **실제로 구현했는지** 돌린 뒤 확인),
13번(기준선 대조 — 천연 단백질 회복률이 기준선).

금지: **"우리 설계가 원 논문보다 낫다"는 주장 금지.** 이 단계는 재현 연습입니다.
회복률은 설계 품질의 척도가 아니라 도구 동작 확인의 척도입니다.

### S3 이후에 열리는 것 / 열리지 않는 것

- 열림: 구조 기반 재현, 도구 동작 검증, 계면 특징 기술 통계
- **열리지 않음: 효능 예측, 결합체 순위 매기기, 신규 결합체 "성능" 주장**
  — 공개 측정값이 생기기 전까지는 불가능합니다. 이 문장을 다음 단계 계획에 그대로 옮기십시오.

---

## 6. 이번 실행에서 확인하지 못한 것

- **통합 항체/나노바디 친화도 데이터셋** (PMC12932709, "A Unified Dataset for Antibody and
  Nanobody Design Including Sequence, Structure, and Binding Affinity Data")에
  독소 항원이 포함되는지 — 페이지 요약 호출이 자동 거부되어 **읽지 못했습니다.**
  3절의 결론을 바꿀 수 있는 유일한 미확인 단서이므로 가장 먼저 확인하십시오.
- Odin-Multi (bioRxiv 2026)에 3FTx 표적이 포함되는지.
- Boltz 가중치의 실제 호스트 (huggingface 경유 여부).
- ESMFold 가중치의 차단 우회 경로 존재 여부.
- 9BK5 좌표 실제 내려받기 — 이번 샌드박스에서 `files.rcsb.org`가 차단되어
  **받아보지 못했습니다.** S3 착수 전 사용자 환경에서 먼저 확인할 것.
  (대안 경로: PDBe `https://www.ebi.ac.uk/pdbe/entry-files/download/pdb9bk5.ent` — 미검증)

---

## 7. 저장소 반입 규칙 (이 트랙에 적용)

- 논문 PDF: 넣지 않음. 링크와 DOI만.
- RFdiffusion(BSD)·ProteinMPNN(MIT) 코드: 복사하지 않음. 링크 + 설치 스크립트만 직접 작성.
- UniProt 자료(CC BY 4.0): 재배포 가능하나, 받는 스크립트만 두고 자료 자체는 두지 않음.
- PDB 좌표(CC0): 재배포 가능. 그래도 받는 스크립트 방식 유지.
- 논문 그림에서 전사한 수치: 전사본임을 명시하고 측정법(BLI/SPR)과 출처 쪽수를 함께 기록.
- ToxBind(MIT) 설계 서열: 쓰려면 출처 명시. **측정값이 아님을 같은 줄에 적을 것.**

---

## 출처

- Vázquez Torres S 외. Nature 639(8053):225–231 (2025). doi:10.1038/s41586-024-08393-x ·
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11882462/
- 프리프린트판: https://pmc.ncbi.nlm.nih.gov/articles/PMC11118692/
- PDB 9BK5: https://www.rcsb.org/structure/9BK5
- RCSB 이용 조건(CC0): https://www.rcsb.org/pages/policies
- UniProt LICENSE (CC BY 4.0): https://ddbj.nig.ac.jp/public/mirror_database/uniprot/knowledgebase/complete/LICENSE
- VenomZone: https://venomzone.expasy.org/2057
- ProteinMPNN: https://github.com/dauparas/ProteinMPNN
- RFdiffusion: https://github.com/RosettaCommons/RFdiffusion
- Boltz: https://github.com/jwohlwend/boltz
- ToxBind: https://github.com/hemeai/ToxBind
- Palermo G 외. Int J Mol Sci 24:16769 (2023). https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10706727/
- Biruš I 외. Molecules (2025). doi:10.3390/molecules30040903 ·
  https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11858715/
