"""사전 등록 13-7 — 비선형 재시험 1회. 이것이 마지막 시도.

모형: HistGradientBoostingRegressor(random_state=0), 기본값
특징: 13-2 의 6개 그대로
분할: 도메인 단위 5겹, 난수씨 0 (L2G·L3-S 와 동일)
합격선: 도메인 중앙 rho >= 0.4383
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
import math
import random
import statistics as st

try:
    from sklearn.ensemble import HistGradientBoostingRegressor
    from sklearn.linear_model import LinearRegression
except ImportError:
    print("scikit-learn 없음")
    raise SystemExit(1)

FEAT = _os.path.join(DATA, "ddg201_feat.tsv")
BAR = 0.4383
NFOLD = 5

rows = []
with open(FEAT, encoding="utf-8") as f:
    header = f.readline().rstrip("\n").split("\t")
    for line in f:
        p = line.rstrip("\n").split("\t")
        rows.append((p[0], [float(x) for x in p[1:7]], float(p[7])))

data = {}
for dms, x, y in rows:
    data.setdefault(dms, []).append((x, y))
doms = sorted(data)
print("쌍 %d · 도메인 %d · 특징 %s" % (len(rows), len(doms), header[1:7]))
print()


def spearman(x, y):
    n = len(x)
    if n < 3:
        return None
    def rank(v):
        idx = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[idx[j + 1]] == v[idx[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[idx[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(x), rank(y)
    mx, my = st.fmean(rx), st.fmean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den > 0 else None


rnd = random.Random(0)
order = doms[:]
rnd.shuffle(order)
folds = [order[i::NFOLD] for i in range(NFOLD)]

rho = {"L2G": {}, "L4-GB": {}}
mae = {"L2G": [], "L4-GB": []}

for fi in range(NFOLD):
    test = set(folds[fi])
    tr = [(x, y) for d in doms if d not in test for x, y in data[d]]
    Xtr = [r[0] for r in tr]
    Ytr = [r[1] for r in tr]

    lin = LinearRegression().fit([[x[0]] for x in Xtr], Ytr)
    gb = HistGradientBoostingRegressor(random_state=0).fit(Xtr, Ytr)

    for d in folds[fi]:
        xs = [p[0] for p in data[d]]
        ys = [p[1] for p in data[d]]
        for name, pr in (("L2G", lin.predict([[x[0]] for x in xs])),
                         ("L4-GB", gb.predict(xs))):
            pr = list(pr)
            r = spearman(pr, ys)
            if r is not None:
                rho[name][d] = r
            mae[name] += [abs(a - b) for a, b in zip(pr, ys)]

print("=" * 72)
print("%-8s %12s %10s %10s %10s" % ("모형", "도메인중앙rho", "1사분위", "3사분위", "MAE"))
for k in ("L2G", "L4-GB"):
    v = sorted(rho[k].values())
    print("%-8s %12.4f %10.4f %10.4f %10.4f" % (
        k, v[len(v) // 2], v[int(0.25 * len(v))], v[int(0.75 * len(v))],
        st.fmean(mae[k])))

m2 = sorted(rho["L2G"].values())[len(rho["L2G"]) // 2]
m4 = sorted(rho["L4-GB"].values())[len(rho["L4-GB"]) // 2]
print()
print("L4-GB − L2G : %+.4f" % (m4 - m2))
print("합격선 %.4f  →  %s" % (BAR, "통과" if m4 >= BAR else "미달"))
print()

common = set(rho["L2G"]) & set(rho["L4-GB"])
diffs = sorted(rho["L4-GB"][d] - rho["L2G"][d] for d in common)
k = sum(1 for x in diffs if x > 0)
n = sum(1 for x in diffs if x != 0)
p = 2 * sum(math.comb(n, i) for i in range(min(k, n - k) + 1)) / (2 ** n)
print("짝지은 차이 (n=%d): 중앙 %+.4f  1사분위 %+.4f  3사분위 %+.4f" % (
    len(diffs), diffs[len(diffs) // 2],
    diffs[int(0.25 * len(diffs))], diffs[int(0.75 * len(diffs))]))
print("  L4-GB 승 %d / %d · 부호검정 양측 p = %.4g" % (k, len(diffs), min(p, 1.0)))
print()

# 단일합만 준 GB (구조 정보의 순수 기여 분리)
rho_s = {}
for fi in range(NFOLD):
    test = set(folds[fi])
    tr = [(x, y) for d in doms if d not in test for x, y in data[d]]
    gb1 = HistGradientBoostingRegressor(random_state=0).fit(
        [[x[0][0]] for x in [(r[0], r[1]) for r in tr]], [r[1] for r in tr])
    for d in folds[fi]:
        xs = [[p[0][0]] for p in data[d]]
        ys = [p[1] for p in data[d]]
        r = spearman(list(gb1.predict(xs)), ys)
        if r is not None:
            rho_s[d] = r
v = sorted(rho_s.values())
print("참고 — 단일합만 준 GB: 도메인 중앙 rho %.4f" % v[len(v) // 2])
print("  → 구조 5개 특징의 순수 기여 = %.4f − %.4f = %+.4f" % (
    m4, v[len(v) // 2], m4 - v[len(v) // 2]))
