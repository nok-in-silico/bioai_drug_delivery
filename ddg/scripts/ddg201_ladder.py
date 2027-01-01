"""사전 등록 201 · 기준선 사다리 — 구조 불필요 층만.

층 정의 (결과 보기 전 확정, 11-5 로 기록):
  L0    eps_hat = 0                      (더하기)
  L1    eps_hat = 훈련 도메인 eps 평균     (상수)
  L2G   eps_hat = a + b * 단일합           (전역/수확 체감)
  L2Gq  eps_hat = a + b*단일합 + c*단일합^2 (민감도용, 주결론 아님)

분할: 도메인 단위 5겹, 난수씨 0
지표: 시험 도메인별 eps Spearman rho -> 도메인 중앙값 (주지표)
      MAE (부지표; 상수 예측은 rho 가 정의되지 않으므로 여기서 비교)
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
import math
import random
import statistics as st

MARGIN = 0.5
SEED = 0
NFOLD = 5

con = duckdb.connect()
Q = "read_parquet('%s')" % PARQUET_GLOB
rows = con.execute(f"""
    SELECT DMS_id, mutant, DMS_score FROM {Q} WHERE DMS_id LIKE '%Tsuboyama%'
""").fetchall()

by = {}
for dms, mut, s in rows:
    by.setdefault(dms, {})[mut] = s


def quantile(v, q):
    if len(v) == 1:
        return v[0]
    pos = q * (len(v) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(v) - 1)
    f = pos - lo
    return v[lo] * (1 - f) + v[hi] * f


# 포함 규칙 적용
data = {}   # dms -> [(단일합, eps)]
for dms, d in by.items():
    dbl = sorted(s for mut, s in d.items() if len(mut.split(":")) == 2)
    if not dbl:
        continue
    thr = quantile(dbl, 0.01) + MARGIN
    lst = []
    for mut, s in d.items():
        p = mut.split(":")
        if len(p) == 2 and all(x in d for x in p):
            ssum = d[p[0]] + d[p[1]]
            if ssum >= thr:
                lst.append((ssum, s - ssum))
    if lst:
        data[dms] = lst

doms = sorted(data)
print("포함 후: 쌍 %d · 도메인 %d" % (sum(len(v) for v in data.values()), len(doms)))

rnd = random.Random(SEED)
order = doms[:]
rnd.shuffle(order)
folds = [order[i::NFOLD] for i in range(NFOLD)]
print("겹당 도메인 수:", [len(f) for f in folds])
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


def fit_poly(xs, ys, deg):
    """최소제곱 다항 적합 (정규방정식, 가우스 소거)"""
    m = deg + 1
    A = [[sum(x ** (i + j) for x in xs) for j in range(m)] for i in range(m)]
    b = [sum(y * x ** i for x, y in zip(xs, ys)) for i in range(m)]
    for i in range(m):
        piv = max(range(i, m), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
        for r in range(i + 1, m):
            f = A[r][i] / A[i][i]
            for c in range(i, m):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    coef = [0.0] * m
    for i in range(m - 1, -1, -1):
        coef[i] = (b[i] - sum(A[i][c] * coef[c] for c in range(i + 1, m))) / A[i][i]
    return coef


def poly(coef, x):
    return sum(c * x ** i for i, c in enumerate(coef))


layers = ["L0", "L1", "L2G", "L2Gq"]
rho_by_layer = {k: {} for k in layers}
ae_by_layer = {k: [] for k in layers}

for fi in range(NFOLD):
    test_doms = folds[fi]
    train_doms = [d for d in doms if d not in set(test_doms)]
    tr = [t for d in train_doms for t in data[d]]
    tr_x = [t[0] for t in tr]
    tr_y = [t[1] for t in tr]
    mean_eps = st.fmean(tr_y)
    c1 = fit_poly(tr_x, tr_y, 1)
    c2 = fit_poly(tr_x, tr_y, 2)

    for d in test_doms:
        xs = [t[0] for t in data[d]]
        ys = [t[1] for t in data[d]]
        preds = {
            "L0": [0.0] * len(xs),
            "L1": [mean_eps] * len(xs),
            "L2G": [poly(c1, x) for x in xs],
            "L2Gq": [poly(c2, x) for x in xs],
        }
        for k, p in preds.items():
            r = spearman(p, ys)
            if r is not None:
                rho_by_layer[k][d] = r
            ae_by_layer[k] += [abs(a - b) for a, b in zip(p, ys)]

print("=" * 72)
print("%-6s %10s %10s %10s %10s" % ("층", "도메인중앙rho", "rho 1사분위", "rho 3사분위", "MAE"))
for k in layers:
    v = sorted(rho_by_layer[k].values())
    mae = st.fmean(ae_by_layer[k])
    if v:
        q1 = v[int(0.25 * len(v))]
        q3 = v[int(0.75 * len(v))]
        print("%-6s %10.4f %10.4f %10.4f %10.4f" % (
            k, v[len(v) // 2], q1, q3, mae))
    else:
        print("%-6s %10s %10s %10s %10.4f" % (k, "정의안됨", "-", "-", mae))
print()
print("(L0·L1 은 상수 예측이라 Spearman 이 정의되지 않음 — MAE 로만 비교)")
print()

v = sorted(rho_by_layer["L2G"].values())
print("L2G 도메인별 rho: 최소 %.3f  1사분위 %.3f  중앙 %.3f  3사분위 %.3f  최대 %.3f" % (
    v[0], v[int(0.25 * len(v))], v[len(v) // 2], v[int(0.75 * len(v))], v[-1]))
print("L2G IQR = %.3f  (사전등록 문턱: 0.3 이상이면 '전이가 고르지 않다')" % (
    v[int(0.75 * len(v))] - v[int(0.25 * len(v))]))
print("rho < 0 인 도메인: %d / %d" % (sum(1 for x in v if x < 0), len(v)))
print()
print("도메인별 L2G rho (전부):")
for d, r in sorted(rho_by_layer["L2G"].items(), key=lambda x: -x[1]):
    print("  %-16s %+.3f  (n=%d)" % (d.split("_Tsuboyama")[0], r, len(data[d])))
