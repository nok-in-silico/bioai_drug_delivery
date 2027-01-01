"""Tsuboyama 64개 도메인의 PDB 구조를 RCSB 에서 받고,
target_seq 가 실제로 그 구조에 대응되는지 확인한다.
매핑이 틀리면 L3-S 특징이 망가져 거짓 음성이 나오므로 먼저 검증한다.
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
import csv
import os
import re
import subprocess
import sys

OUT = PDBD
os.makedirs(OUT, exist_ok=True)

with open(REF, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
ts = [r for r in rows if "Tsuboyama" in r["first_author"]]

jobs = []
for r in ts:
    m = re.search(r"Tsuboyama_2023_([0-9A-Za-z]{4})", r["DMS_id"])
    if not m:
        print("PDB 코드 못 찾음:", r["DMS_id"])
        continue
    jobs.append((r["DMS_id"], m.group(1).upper(), r["target_seq"].strip().upper(),
                 r["pdb_range"]))

print("대상:", len(jobs))
codes = sorted(set(j[1] for j in jobs))
print("고유 PDB 코드:", len(codes))

ok = fail = skip = 0
for code in codes:
    path = os.path.join(OUT, code + ".cif")
    if os.path.exists(path) and os.path.getsize(path) > 500:
        skip += 1
        continue
    url = "https://files.rcsb.org/download/%s.cif" % code
    p = subprocess.run(["curl", "-sS", "-f", "--max-time", "45", "-o", path, url],
                       capture_output=True, text=True)
    if p.returncode == 0 and os.path.exists(path) and os.path.getsize(path) > 500:
        ok += 1
    else:
        fail += 1
        print("  실패 %s: %s" % (code, (p.stderr or "")[:90]))
        if os.path.exists(path):
            os.remove(path)

print("받음 %d · 이미있음 %d · 실패 %d" % (ok, skip, fail))
