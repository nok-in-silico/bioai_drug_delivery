"""Tsuboyama 64개 도메인의 쌍별 서열 동일성을 재서
'계열'이라고 부를 구조가 있는지 확인한다.
없으면 계열 분할 = 무작위 분할이 되어 3단계 질문이 성립하지 않는다.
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
import itertools
import sys


with open(REF, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

ts = [r for r in rows if "Tsuboyama" in r["first_author"]]
assert len(ts) == 64, len(ts)

names = [r["DMS_id"].split("_Tsuboyama")[0] for r in ts]
seqs = [r["target_seq"].strip().upper() for r in ts]

try:
    from Bio import Align
except ImportError:
    print("biopython 없음")
    sys.exit(1)

aligner = Align.PairwiseAligner()
aligner.mode = "global"
# BLOSUM62 + affine gaps: 표준 설정
from Bio.Align import substitution_matrices
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -11
aligner.extend_gap_score = -1

def pct_identity(a, b):
    """정렬 후 동일 잔기 수 / 짧은 쪽 길이 (%)"""
    aln = aligner.align(a, b)[0]
    s1, s2 = aln[0], aln[1]
    ident = sum(1 for x, y in zip(s1, s2) if x == y and x != "-")
    return 100.0 * ident / min(len(a), len(b))

n = len(seqs)
pairs = []
for i, j in itertools.combinations(range(n), 2):
    pid = pct_identity(seqs[i], seqs[j])
    pairs.append((pid, names[i], names[j]))

pairs.sort(reverse=True)

print("쌍 개수:", len(pairs))
vals = [p[0] for p in pairs]
print("동일성 %%: 최소 %.1f  중앙 %.1f  최대 %.1f" % (
    min(vals), sorted(vals)[len(vals) // 2], max(vals)))
print()

for thr in (20, 25, 30, 40, 50, 60, 70, 80, 90):
    k = sum(1 for v in vals if v >= thr)
    print("  >= %2d%% 인 쌍: %4d  (%5.2f%%)" % (thr, k, 100.0 * k / len(vals)))

print()
print("상위 15쌍:")
for pid, a, b in pairs[:15]:
    print("  %5.1f%%  %-14s %-14s" % (pid, a, b))

# 단일 연결 군집화 (30% 기준)
print()
for thr in (25, 30, 40):
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for pid, a, b in pairs:
        if pid < thr:
            break
        ia, ib = names.index(a), names.index(b)
        ra, rb = find(ia), find(ib)
        if ra != rb:
            parent[ra] = rb
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(names[i])
    sizes = sorted((len(v) for v in groups.values()), reverse=True)
    multi = [v for v in groups.values() if len(v) > 1]
    print("%d%% 단일연결: 군집 %d개, 크기 %s" % (thr, len(groups), sizes[:8]))
    for v in multi:
        print("      묶임:", ", ".join(sorted(v)))
