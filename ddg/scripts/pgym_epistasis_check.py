"""Tsuboyama 다중 변이체 중 '구성 단일 변이가 같은 도메인 안에 다 있는' 것이
몇 개나 되는지 센다. 이게 있어야 상위성(더하기에서 벗어난 정도)을 계산할 수 있다.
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
import re

con = duckdb.connect()
Q = "read_parquet('%s')" % PARQUET_GLOB

cols = con.execute(f"SELECT * FROM {Q} LIMIT 0").description
print("열:", [c[0] for c in cols])
print()

# Tsuboyama 행만
ts = con.execute(f"""
    SELECT DMS_id, mutant, DMS_score
    FROM {Q}
    WHERE DMS_id LIKE '%Tsuboyama%'
""").fetchall()
print("Tsuboyama 행수:", len(ts))

by_dms = {}
for dms, mut, score in ts:
    by_dms.setdefault(dms, {})[mut] = score
print("도메인 수:", len(by_dms))
print()

n_single = n_multi = 0
n_double = 0
complete_double = 0
complete_by_dms = {}
for dms, d in by_dms.items():
    c = 0
    for mut, score in d.items():
        parts = mut.split(":")
        if len(parts) == 1:
            n_single += 1
        else:
            n_multi += 1
            if len(parts) == 2:
                n_double += 1
                if all(p in d for p in parts):
                    complete_double += 1
                    c += 1
    complete_by_dms[dms] = c

print("단일:", n_single)
print("다중:", n_multi, " (그중 이중:", n_double, ")")
print("구성 단일이 둘 다 같은 도메인에 있는 이중 변이:", complete_double,
      "(%.1f%% of 이중)" % (100.0 * complete_double / n_double if n_double else 0))
print()

vals = sorted(complete_by_dms.values(), reverse=True)
print("도메인당 쓸 수 있는 이중 변이 수: 최대 %d  중앙 %d  최소 %d" % (
    vals[0], vals[len(vals) // 2], vals[-1]))
print("0개인 도메인:", sum(1 for v in vals if v == 0))
print("100개 이상인 도메인:", sum(1 for v in vals if v >= 100))
print("1000개 이상인 도메인:", sum(1 for v in vals if v >= 1000))
print()
print("상위 8개 도메인:")
for dms, c in sorted(complete_by_dms.items(), key=lambda x: -x[1])[:8]:
    print("  %-34s %6d" % (dms.split("_Tsuboyama")[0], c))
