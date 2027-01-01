"""L3-S 적합과 Q2 판정.

L2G  : eps ~ 단일합
L3-S : eps ~ 단일합 + CA거리 + rsa_min + rsa_max + 접촉 + 서열거리

같은 겹(난수씨 0)으로 짝지어 비교. 합격선: 도메인 중앙 rho >= 0.4383
난수씨 민감도로 0~4 도 같이 본다 (주결론은 씨 0).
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
print("쌍 %d · 도메인 %d" % (len(rows), len(doms)))
print("특징:", header[1:7])
print()


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[piv] = M[piv], M[i]
        if abs(M[i][i]) < 1e-12:
            M[i][i] = 1e-12
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i, n + 1):
                M[r][c] -= f * M[i][c]
    out = [0.0] * n
    for i in range(n - 1, -1, -1):
        out[i] = (M[i][n] - sum(M[i][c] * out[c] for c in range(i + 1, n))) / M[i][i]
    return out


def fit(X, y):
    """절편 포함 최소제곱"""
    m = len(X[0]) + 1
    Z = [[1.0] + list(r) for r in X]
    A = [[sum(z[i] * z[j] for z in Z) for j in range(m)] for i in range(m)]
    b = [sum(z[i] * yy for z, yy in zip(Z, y)) for i in range(m)]
    return solve(A, b)


def predict(coef, x):
    return coef[0] + sum(c * v for c, v in zip(coef[1:], x))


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


SETS = {"L2G": [0], "L3-S": [0, 1, 2, 3, 4, 5]}


def run(seed, verbose=False):
    rnd = random.Random(seed)
    order = doms[:]
    rnd.shuffle(order)
    folds = [order[i::NFOLD] for i in range(NFOLD)]
    rho = {k: {} for k in SETS}
    mae = {k: [] for k in SETS}
    for fi in range(NFOLD):
        test = set(folds[fi])
        tr = [(x, y) for d in doms if d not in test for x, y in data[d]]
        for name, cols in SETS.items():
            X = [[r[0][c] for c in cols] for r in tr]
            Y = [r[1] for r in tr]
            coef = fit(X, Y)
            for d in folds[fi]:
                xs = [[p[0][c] for c in cols] for p in data[d]]
                ys = [p[1] for p in data[d]]
                pr = [predict(coef, x) for x in xs]
                r = spearman(pr, ys)
                if r is not None:
                    rho[name][d] = r
                mae[name] += [abs(a - b) for a, b in zip(pr, ys)]
    return rho, mae


rho, mae = run(0, verbose=True)
print("=" * 72)
print("난수씨 0 (주결론)")
print("%-8s %12s %10s %10s %10s" % ("모형", "도메인중앙rho", "1사분위", "3사분위", "MAE"))
for k in SETS:
    v = sorted(rho[k].values())
    print("%-8s %12.4f %10.4f %10.4f %10.4f" % (
        k, v[len(v) // 2], v[int(0.25 * len(v))], v[int(0.75 * len(v))],
        st.fmean(mae[k])))
med2 = sorted(rho["L2G"].values())[len(rho["L2G"]) // 2]
med3 = sorted(rho["L3-S"].values())[len(rho["L3-S"]) // 2]
print()
print("L3-S − L2G (도메인 중앙 rho 차): %+.4f" % (med3 - med2))
print("합격선 %.4f : %s" % (BAR, "통과" if med3 >= BAR else "미달"))
print()

# 짝지은 도메인별 차이
common = set(rho["L2G"]) & set(rho["L3-S"])
diffs = sorted(rho["L3-S"][d] - rho["L2G"][d] for d in common)
print("도메인별 짝지은 차이 (n=%d):" % len(diffs))
print("  중앙 %+.4f  1사분위 %+.4f  3사분위 %+.4f" % (
    diffs[len(diffs) // 2], diffs[int(0.25 * len(diffs))], diffs[int(0.75 * len(diffs))]))
print("  L3-S 가 더 나은 도메인: %d / %d" % (sum(1 for x in diffs if x > 0), len(diffs)))

# 부호검정 양측 p
k = sum(1 for x in diffs if x > 0)
n = sum(1 for x in diffs if x != 0)
p = 2 * sum(math.comb(n, i) for i in range(min(k, n - k) + 1)) / (2 ** n)
print("  부호검정 양측 p = %.4g" % min(p, 1.0))
print()

print("난수씨 민감도 (주결론 아님):")
for s in range(5):
    r2, m2 = run(s)
    a = sorted(r2["L2G"].values()); b = sorted(r2["L3-S"].values())
    print("  씨 %d: L2G %.4f · L3-S %.4f · 차 %+.4f" % (
        s, a[len(a) // 2], b[len(b) // 2],
        b[len(b) // 2] - a[len(a) // 2]))

# 전체 자료 계수 (해석용, 판정엔 안 씀)
print()
Xall = [[r[0][c] for c in SETS["L3-S"]] for r in rows]
Yall = [r[2] for r in rows]
coef = fit(Xall, Yall)
print("전체 적합 계수 (해석용):")
names = ["절편"] + header[1:7]
for nm, c in zip(names, coef):
    print("  %-10s %+.5f" % (nm, c))
