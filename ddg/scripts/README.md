# ddg/ 분석 스크립트

PREREG_201 · 202 와 케이지 다리 타당성 검토의 수치를 낸 코드.
점검표 30번("수치를 낸 스크립트와 사전 등록은 그날 올린다")에 따라 올린다.

**2027-01-01 기록:** 201 의 스크립트 11개는 이날까지 저장소에 없었다.
점검표 30번 위반 상태였고, 여기서 해소한다.

## 실행 순서

### 201 — Tsuboyama 이중 변이 상위성의 도메인 간 전이

| 파일 | 하는 일 | 핵심 결과 |
|---|---|---|
| `pgym_family_check.py` | 64 도메인 쌍별 서열 동일성 | 최대 43.8% · 40% 기준 62/64 군집 → **계열 구조 없음** |
| `pgym_epistasis_check.py` | 구성 단일이 있는 이중 변이 세기 | 50,812 / 51,924 (97.9%) |
| `pgym_eps_compression.py` | eps 치우침이 측정 눌림인지 진단 | 단일합 십분위 eps +2.516 → +0.100 단조 |
| `ddg201_step3.py` | 포함 규칙(F_d + 0.5) 적용 | 26,359쌍 / 50 도메인 |
| `ddg201_ladder.py` | 사다리 L0·L1·L2G·L2Gq | **L2G 도메인 중앙 ρ 0.3883** |
| `ddg201_fetch_struct.py` | RCSB 에서 PDB 64개 | 실패 0 |
| `ddg201_map_check.py` | 서열↔구조 매핑 검증 | 64/64, 동일성 최소 97.1% |
| `ddg201_features.py` | L3-S 특징 6개 추출 | 26,359쌍 전부 |
| `ddg201_l3s.py` | L3-S 선형 적합·판정 | 0.4228 < 합격선 0.4383 **미달** |
| `ddg201_nonlinear.py` | L4-GB 비선형 재시험 | 0.3197, 부호검정 p=0.021 **더 나쁨** |

### 202 — 측정 오차로 eps 의 잡음 상한 정하기

| 파일 | 하는 일 | 핵심 결과 |
|---|---|---|
| `ddg202_sigma.py` | 등록된 판정: 트립신 vs 키모트립신 전역 SD | 55.3% → **예비 판정 철회** |
| `ddg202_sigma_within.py` | 사후 분해(도메인 간/안) + 50 도메인 제한 | 50 도메인: 전역 59.9% · 도메인 안 35.0% |
| `ddg202_l2g_resid.py` | L2G 잔차 실측 SD → 보조 철회선 | SD 0.5424 → 보조선 **17.7%** |

### 203 착수 전 조사

| 파일 | 하는 일 | 핵심 결과 |
|---|---|---|
| `ddg203_pair_census.py` | 원저자 전수 자리쌍 자료 조사 | 210,118행 · 559쌍 · 190도메인 (논문과 일치). 201 의 50 도메인에 **189쌍 · 커플링 약 71,551** |

### 케이지 다리

| 파일 | 하는 일 | 핵심 결과 |
|---|---|---|
| `bridge_power.py` | 조립 라벨 판별에 필요한 n | n=24 → 최소 AUC 0.708 (전수는 n≤30 까지만) |

## 경로

원본은 `/home/claude/...` 로 하드코딩돼 있었다. 저장소로 옮기며 맨 위
상수 블록으로 바꿨고, **환경변수로 덮어쓸 수 있다.** 그 블록 말고는
코드를 고치지 않았다.

| 환경변수 | 기본값 | 쓰는 곳 |
|---|---|---|
| `DDG201_PGYM` | `~/data/ProteinGym` | `reference_files/DMS_substitutions.csv` |
| `DDG201_PARQUET` | `~/data/pg_data` | `train-*.parquet` |
| `DDG201_PDB` | `ddg/work/pdb201` | 내려받은 PDB 구조 |

`ddg/data/` 는 저장소 안이라 환경변수가 없다.

## 다시 돌리려면 필요한 것 (저장소에 없음, 용량)

| 자료 | 크기 | 받는 법 |
|---|---|---|
| ProteinGym 저장소 | 265 MB | `git clone https://github.com/OATML-Markslab/ProteinGym.git` |
| Tsuboyama parquet 5개 | 106 MB | HuggingFace ProteinGym DMS 데이터셋 |
| PDB 구조 64개 | 약 40 MB | `ddg201_fetch_struct.py` 가 RCSB 에서 자동으로 받음 |
| Tsuboyama 원자료 (202용) | 1.0 GB | Zenodo `10.5281/zenodo.7992926` → `Processed_K50_dG_datasets.zip` (md5 `f7e8c553efee734cf161ee6f2b0a09cf`) |

`ddg/data/ddg201_feat.tsv` 는 위 중 앞의 셋이 다 있어야 재생성된다.
**그래서 저장소에 넣어 둔다.**

## 환경

- **주 환경**: `requirements.txt` — numpy 1.26.4 고정. 케이지 쪽 gemmi·Bio 가
  여기 묶여 있으므로 **numpy 를 올리지 않는다**
- **scikit-learn 환경**: `requirements-sk.txt` — `ddg201_nonlinear.py` 전용.
  scikit-learn 이 numpy 2.x 를 요구해 주 환경과 섞을 수 없다

```sh
python3 -m venv .venv_sk
.venv_sk/bin/pip install -r ddg/requirements-sk.txt
.venv_sk/bin/python ddg/scripts/ddg201_nonlinear.py
```

`ddg202_*.py` 는 **표준 라이브러리만** 쓴다. 어느 환경에서도 돈다.

> **주의 — 이 두 requirements 는 명세이지 현재 상태가 아니다.**
> 201 의 수치는 Python 3.13 샌드박스에서 나왔다. 2027-01-01 현재
> 작업용 맥은 **Python 3.10.3 이고 numpy·duckdb·gemmi·biopython·
> scikit-learn 이 하나도 설치돼 있지 않다.** 아래 검증 기록에서
> 돌려 본 것이 표준 라이브러리만 쓰는 스크립트뿐인 이유가 이것이다.

## 검증 기록 (2027-01-01, 맥 이식 후)

| 스크립트 | 결과 |
|---|---|
| `ddg201_l3s.py` | **재현됨.** L2G 0.3883 · L3-S 0.4228 · 차 +0.0346 · p=0.7428 · 씨 0~4 전부 201 13-3 과 일치 |
| `ddg202_l2g_resid.py` | **재현됨.** L2G 교차검증 MAE 0.4116 = 201 12-2 |
| `ddg203_pair_census.py` | **재현됨.** 210,118 · 559 · 190 이 논문 수치와 일치 |
| `bridge_power.py` | **부분 실행.** 아래 참조 |
| 나머지 | 원자료(ProteinGym·parquet·PDB)가 이 기기에 없어 미실행 |

### `bridge_power.py` 에서 발견한 것

(가) 순열 전수 절은 **n ≤ 30 까지만 끝난다.** n=60 은 조합 1.18×10¹⁷,
n=100 은 1.01×10²⁹ 이라 열거가 불가능하다. 150초 실행에서 (15,15)까지
나오고 (20,20)에서 멈췄다.

→ `BRIDGE_FEASIBILITY.md` 2-3 표가 네 줄 모두 "순열 전수"라고 적고 있었는데
**아래 두 줄(n=60 · n=100)은 정규근사 값**이다. 문서를 정정했다.
값 자체는 맞다 (0.6236 · 0.5954).

→ (나) 모의실험 절은 (가)가 끝나지 않아 **한 번도 실행된 적이 없다.**
그래서 "n 100~200 필요"는 경험칙이다. 문서에 그렇게 적혀 있다.
