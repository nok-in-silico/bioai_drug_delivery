"""사전 등록 201 · 3절 — 범위 밖 쌍 제외 규칙을 적용한 실제 숫자.

규칙(결과 보기 전 고정):
  F_d = 도메인 d 실측 이중 ΔΔG 의 1% 분위수
  포함 조건: 단일합 >= F_d + 0.5 kcal/mol
  민감도: 여유 0.0 / 1.0 도 같이 보고 (주결론에는 쓰지 않음)

진행 문턱: 남는 쌍 >= 5,000 그리고 도메인 >= 20 이어야 Q2 진행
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


def quantile(sorted_vals, q):
    """선형보간 분위수"""
    if not sorted_vals:
        return None
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q * (len(sorted_vals) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1 - frac) + sorted_vals[hi] * frac


# 도메인별 쌍 + 하한
pairs_by_dom = {}
floor_by_dom = {}
for dms, d in by.items():
    dbl_scores = sorted(s for mut, s in d.items() if len(mut.split(":")) == 2)
    if not dbl_scores:
        continue
    floor_by_dom[dms] = quantile(dbl_scores, 0.01)
    lst = []
    for mut, s in d.items():
        p = mut.split(":")
        if len(p) == 2 and all(x in d for x in p):
            lst.append((d[p[0]] + d[p[1]], s, s - d[p[0]] - d[p[1]]))
    if lst:
        pairs_by_dom[dms] = lst

total_pairs = sum(len(v) for v in pairs_by_dom.values())
print("제외 전: 쌍 %d · 도메인 %d" % (total_pairs, len(pairs_by_dom)))
print("도메인별 하한 F_d (1%% 분위수): 최소 %+.2f  중앙 %+.2f  최대 %+.2f" % (
    min(floor_by_dom.values()),
    sorted(floor_by_dom.values())[len(floor_by_dom) // 2],
    max(floor_by_dom.values())))
print()

print("=" * 66)
for margin in (0.0, 0.5, 1.0):
    kept = {}
    for dms, lst in pairs_by_dom.items():
        thr = floor_by_dom[dms] + margin
        k = [t for t in lst if t[0] >= thr]
        if k:
            kept[dms] = k
    n = sum(len(v) for v in kept.values())
    eps = [t[2] for v in kept.values() for t in v]
    tag = " ← 주결론" if margin == 0.5 else " (민감도)"
    print("여유 %+.1f kcal/mol%s" % (margin, tag))
    print("  남은 쌍 %6d (%.1f%%) · 도메인 %2d" % (
        n, 100.0 * n / total_pairs, len(kept)))
    dom100 = sum(1 for v in kept.values() if len(v) >= 100)
    print("  이중 100개 이상 남은 도메인: %d" % dom100)
    if eps:
        e = sorted(eps)
        print("  eps: 평균 %+.3f  SD %.3f  중앙 %+.3f  [5%%,95%%]=[%+.2f,%+.2f]" % (
            st.fmean(e), st.pstdev(e), e[len(e) // 2],
            e[int(0.05 * len(e))], e[int(0.95 * len(e))]))
        neg = sum(1 for v in e if v < 0)
        print("  eps<0 %.1f%% / eps>0 %.1f%%" % (
            100.0 * neg / len(e), 100.0 * (len(e) - neg) / len(e)))
    ok = (n >= 5000) and (len(kept) >= 20)
    print("  진행 문턱(쌍>=5000 & 도메인>=20): %s" % ("통과" if ok else "미달 → Q2 포기"))
    print()

# 주결론 여유 0.5 에서 잔여 추세 확인
print("=" * 66)
print("여유 +0.5 적용 후 단일합 십분위별 eps 평균 (인공물이 남아 있는지 확인)")
kept = []
for dms, lst in pairs_by_dom.items():
    thr = floor_by_dom[dms] + 0.5
    kept += [t for t in lst if t[0] >= thr]
kept.sort()
k = len(kept) // 10
print("  %-16s %7s  %9s  %9s" % ("단일합 범위", "개수", "단일합 평균", "eps 평균"))
for i in range(10):
    c = kept[i * k:(i + 1) * k] if i < 9 else kept[9 * k:]
    print("  %+6.2f ~ %+6.2f  %7d  %+9.3f  %+9.3f" % (
        c[0][0], c[-1][0], len(c),
        st.fmean(x[0] for x in c), st.fmean(x[2] for x in c)))
