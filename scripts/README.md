# scripts/

이 폴더는 `docs/EXPERIMENT_LOG.md`에 기록된 결과를 만든 코드와, 그 코드를
돌리는 데 필요한 환경·데이터 정보를 담는다.

## 솔직한 현황

스크립트는 두 종류다.

**(1) 통합 모듈** — `lnp_data.py`, `lnp_heads.py`, `lnp_transfer.py`,
`lnp_validate.py`, `cpp_core.py`, `cpp_source_holdout.py`, `cpp_ladder.py`.
2026-12-30에 정리했으며 **단독 실행을 확인했다.** 파일 맨 위의 경로 상수와
데이터 파일만 맞추면 돌아간다.

**(2) 그 밖의 일회용 분석 코드** — 경로가 하드코딩되어 있고 서로를
`exec(open(...).read())` 로 끼워 넣는 구조라 **그대로 실행하면 동작하지 않는다.**

실험 로그의 수치는 "이 저장소가 보고한 값"이며, 제3자가 독립 재현한 값이 아니다.
이 폴더의 목적은 "지금 당장 한 줄로 재현된다"가 아니라
**"어떤 데이터에 어떤 처리를 했는지 추적 가능하게 남긴다"**이다.

## 통합 모듈 실행법

```
python3 lnp_data.py            # LIFT 파싱 확인 (머리 721종 / 14개 라이브러리)
python3 lnp_heads.py           # 군집 LOO + 기술자 절제
python3 lnp_transfer.py        # 라이브러리 간 전이 + 선별 합치기
python3 lnp_validate.py <파일> <SMILES열> <라벨열> [low]
python3 cpp_source_holdout.py  # cpp_pool.csv, cand_sp.csv, cand_human.csv 필요
python3 cpp_ladder.py 0        # cpp_pool.csv 필요
```

`lnp_heads.py` 이하는 모두 `lnp_data.py` 를 불러 쓰므로 같은 폴더에 둔다.
`cpp_source_holdout.py` 는 `cpp_core.py` 를 불러 쓴다. `cpp_ladder.py` 는 자체 정의라 필요 없다.
`cpp_ladder.py` 는 파일 맨 위 `FASTA` 상수에 단백질 FASTA 경로를 넣어야 한다.

재현 확인된 수치 (2026-12-30 실행):

| 항목 | 값 | 대응 단계 |
|---|---|---|
| LIFT 파싱 | 머리 721종, 14개 라이브러리, 11,166행 | 68단계 |
| Wh HeLa 군집 LOO | +0.4793 (섞기 −0.0109, 군집 30개) | 67·68단계 |
| BCar 군집 LOO | +0.3525 (섞기 −0.0403, 군집 26개) | 67단계 |
| CPP 사다리 | L0 0.871 → L4 0.705 로 단조 하강 | CPP 48단계 |
| CPP 출처 홀드아웃 | ACC 0.737 / 0.759 (섞기 0.49) | CPP 48단계 |

## 실행 환경

- Linux, CPU 전용 (코어 2개). GPU 없이 전부 실행됐다.
- Python 3.11

```
pip install --break-system-packages rdkit xgboost scikit-learn pandas numpy scipy openpyxl
```

- 사용한 주요 버전: rdkit 2025.x, xgboost 3.x, scikit-learn 1.x, pandas 2.x
- 단백질 언어모델 실험(40단계)에는 torch가 필요하다.
  `pip install --break-system-packages torch --index-url https://pypi.org/simple` (2.16.0 설치됨)
  다만 모델 가중치 호스트(huggingface.co, dl.fbaipublicfiles.com)가 차단된 환경이었으므로,
  40단계는 **CPPpred-En 저장소에 미리 계산되어 들어 있는 임베딩 파일**을 사용했다.
  직접 임베딩을 계산한 것이 아니다.

## 데이터 출처

이 저장소는 원자료를 복사해 두지 않는다. 라이선스가 확인되지 않았거나
재배포 권리가 없는 자료가 있기 때문이다. 아래에서 직접 내려받아야 한다.

| 약칭 | 출처 | 받는 법 | 스크립트가 기대하는 경로 |
|---|---|---|---|
| LIFT | Gong 외, *Briefings in Bioinformatics* 27(2), 2026 | `git clone https://github.com/U12458/LIFT` | `LIFT/dataset/LNPs-TE/Total.xlsx` |
| LNPDB | Collins 외, *Nat Commun* 2026 | `git clone https://github.com/evancollins1/LNPDB` 또는 https://lnpdb.molcube.com | `LNPDB/data/LNPDB_for_LiON/LNPDB.csv` (19,797행 × 66열) |
| LUMI-lab | Cui·Xu 외, *Cell* 2026 / Zenodo 23928346 | `git clone https://github.com/bowenli-lab/LUMI-lab` | `LUMI-lab/mapping_table/General_mapping_sampler.csv` (성분 구조) + Zenodo 실측치 |
| AGILE | Xu 외, *Nat Commun* 2024, DOI 10.1038/s41467-024-50619-z | `git clone https://github.com/bowang-lab/AGILE` | 저장소 내 데이터 파일 |
| POSEIDON | Moreira Lab | `git clone https://github.com/MoreiraLAB/poseidon` | `poseidon/data/CPP_ML.csv` |
| CPPsite 2.0 | Raghava 그룹 | `git clone https://github.com/raghavagps/CPPsite` | 저장소 내 CSV |
| CPP924 / MLCPP | CPPpred-En 저장소에 포함 | `git clone https://github.com/YE-MJ/CPPpred-En` | `CPPpred-En/CPP_feature/` (저자 분할 + 사전계산 임베딩) |
| Swiss-Prot | UniProt REST | 아래 명령 참조 | `uniprot_sprot.fasta` |

Swiss-Prot 전체를 받는 명령:

```
curl -L -o sprot.fasta.gz \
 'https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true&format=fasta&compressed=true'
gunzip sprot.fasta.gz
```

내려받은 시점: 2026-12-29. 단백질 576,073개. UniProt는 수시로 갱신되므로
재실행 시 숫자가 달라질 수 있다. UniProt 데이터 이용 약관을 따를 것.

### 라이선스 주의

- 이 저장소의 **코드**는 MIT (`LICENSE` 참조).
- POSEIDON 저장소 코드는 GPL-3이다. 이 저장소에 POSEIDON 코드를 복사하지 않았다.
- LIFT는 라이선스를 확인하지 못했다. 원자료를 복사하지 않고 링크만 둔다.
- LipoBART / iPhos는 학술·비영리 제한이 있다. 재배포하지 않는다.
- 공개 저장소에 논문 PDF를 두지 않는다.
- 코드 라이선스와 데이터 재배포 권리는 별개다. 어느 데이터셋도 "공개 다운로드 가능 =
  자유 재배포 가능"으로 간주하지 않는다.

## 스크립트 목록

| 파일 | 하는 일 | 대응 단계 |
|---|---|---|
| `features.py` | LIFT 지질의 특징 행렬을 만들고 라이브러리별 백분위 순위 라벨을 붙인다. 다른 스크립트가 `exec`로 재사용한다. | 공통 기반 |
| `validate_transfer.py` | LIFT에서 학습해 외부 데이터셋 순위를 예측한다. 섞기 통제와 상위 20% 농축도를 함께 낸다. | 31단계 (PREREG_VAL) |
| `null_controls.py` | 라벨 섞기를 전역 / 블록 보존 두 방식으로 비교한다. | 44단계 (PREREG_NULL) |
| `cpp_ladder.py` | CPP 양성과 단백질체 후보 조각을 조성 단계별로 짝지어 분류 성능을 잰다. | 43단계 (PREREG_CPP12) |
| `cpp_source_holdout.py` | 출처 지문 검사와 양성 출처 홀드아웃. | 45단계 (PREREG_SRC) |

## 사전 등록 파일

각 실험은 **돌리기 전에** 예측과 기각 조건을 적었다. 원본은 `PREREG_*.txt`로
남아 있으며 실험 로그에 인용되어 있다. 결과를 본 뒤 기준을 바꾸지 않는 것이 규칙이다.
실패한 사전 등록(PREREG_CPP8, CPP9 등)도 지우지 않고 실패로 기록했다.

## 알려진 재현성 한계

1. 경로가 하드코딩되어 있다. 환경변수나 인자로 바꾸지 않았다.
2. 환경 잠금 파일(requirements.txt의 정확한 버전 고정)이 없다.
3. 중간 산출물(`.npy`, 캐시 CSV)을 저장소에 두지 않았다. 용량과 라이선스 때문이다.
4. 난수 시드는 스크립트 안에 고정되어 있으나, XGBoost의 스레드 수에 따라
   결과가 미세하게 달라질 수 있다. 보고된 수치는 `n_jobs=2` 기준이다.
5. LANTERN·POSEIDON 등 인용한 논문의 원본 코드를 실행해 재현한 적은 없다.
   우리가 한 것은 그들의 공개 데이터와 분할 설계를 우리 코드로 다시 평가한 것이다.
