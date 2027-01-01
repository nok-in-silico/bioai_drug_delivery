"""eps 가 +0.996 로 치우친 게 생물학인지 측정 동적 범위 눌림인지 가른다.

눌림이면: 단일 합이 아래로 갈수록(더 불안정할수록) eps 가 커진다.
          실측 이중이 어떤 바닥 근처에서 멈추기 때문.
생물학이면: eps 가 단일 합과 무관하게 흩어진다.
"""

# --- 경로 (맥 이식: /home/claude/... 하드코딩을 환경변수로 바꿈) ---
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _os.path.dirname(_os.path.dirname(_HERE))          # ddg/scripts -> ddg -> 저장소
PGYM = _os.environ.get("DDG201_PGYM", _os.path.expanduser("~/data/ProteinGym"))
PARQUET = _os.environ.get("DDG201_PARQUET", _os.path.expanduser("~/data/pg_data"))
PDBD = _os.environ.get("DDG201_PDB", _os.path.join(_REPO, "ddg", "work", "pdb201"))
DATA = _os.path.join(_REPO, "ddg", "data")
REF = _os.path.join(PGYM, "reference_files", "DMS_substitutions.csv")
PARQUET_GLOB = _os.path.join(PARQUET, "train-*.parquet")
# ---------------------------------------------------------------
import duckdb
import statistics as st

con = duckdb.connect()
Q = "read_parquet('%s')" % PARQUET_GLOB
rows = con.execute(f"""
    SELECT DMS_id, mutant, DMS_score FROM {Q} WHERE DMS_id LIKE '%Tsuboyama%'
""").fetchall()

by = {}
for dms, mut, s in rows:
    by.setdefault(dms, {})[mut] = s

rec = []   # (단일합, 실측이중, eps, dms)
for dms, d in by.items():
    for mut, s in d.items():
        p = mut.split(":")
        if len(p) == 2 and all(x in d for x in p):
            ssum = d[p[0]] + d[p[1]]
            rec.append((ssum, s, s - ssum, dms))

rec.sort()
n = len(rec)
print("쌍 수:", n)
print()
print("단일합 구간별 (각 구간 동일 개수로 10등분):")
print("  %-16s %7s  %8s  %8s  %8s" % ("단일합 범위", "개수", "단일합 평균", "실측 평균", "eps 평균"))
k = n // 10
for i in range(10):
    chunk = rec[i * k:(i + 1) * k] if i < 9 else rec[9 * k:]
    lo, hi = chunk[0][0], chunk[-1][0]
    print("  %+6.2f ~ %+6.2f  %7d  %+8.3f  %+8.3f  %+8.3f" % (
        lo, hi, len(chunk),
        st.fmean(c[0] for c in chunk),
        st.fmean(c[1] for c in chunk),
        st.fmean(c[2] for c in chunk)))

print()
# 실측 이중의 하한 근처에 얼마나 몰려 있나
doubles = sorted(c[1] for c in rec)
print("실측 이중 ΔΔG 하위 분포:")
for q in (0.01, 0.02, 0.05, 0.10, 0.25):
    print("  %4.0f%% 분위: %+.3f" % (q * 100, doubles[int(q * n)]))
print("  최솟값: %+.3f" % doubles[0])

# 도메인마다 바닥이 다른가
print()
print("도메인별 '실측 이중 최솟값' (이중 100개 이상):")
floors = []
for dms, d in by.items():
    v = [s for mut, s in d.items() if len(mut.split(":")) == 2]
    if len(v) >= 100:
        floors.append((min(v), dms.split("_Tsuboyama")[0]))
floors.sort()
print("  최소 %+.2f (%s)  중앙 %+.2f  최대 %+.2f (%s)" % (
    floors[0][0], floors[0][1], floors[len(floors) // 2][0], floors[-1][0], floors[-1][1]))

# 단일합이 도메인 바닥보다 아래인 쌍의 비율
floor_by = {dms: min((s for mut, s in d.items() if len(mut.split(":")) == 2), default=None)
            for dms, d in by.items()}
below = sum(1 for ssum, obs, e, dms in rec
            if floor_by.get(dms) is not None and ssum < floor_by[dms])
print()
print("단일합이 그 도메인의 실측 이중 최솟값보다 아래인 쌍: %d (%.1f%%)" % (
    below, 100.0 * below / n))
print("  → 이 쌍들은 더하기가 맞더라도 측정 범위 밖이라 eps 가 양수로 나올 수밖에 없음")
