#!/usr/bin/env python3
"""
s109.py — "머리 효과를 다른 실험으로 옮기는 방법" 여섯 가지를 시험한다.

  입력  : hamilton_s14_extracted.csv  (A3·A4·A5)
          LNPDB.csv                   (A1·A2·A6, 없으면 건너뜀)
  사용법: python3 s109.py [hamilton.csv] [LNPDB.csv]

  A1 흡수와 기능을 분리해 잰 자료가 있는가
  A2 공통 기준 지질로 척도를 맞춘다 (anchor / 심리측정 등화)
  A3 ICC — 머리 효과 중 조건 사이에서 공유되는 몫
  A4 환경에 덜 흔들리는 머리를 먼저 고른다
  A5 세포가 비슷하면 머리 효과도 비슷한가
  A6 세포를 쓰지 않는 물리화학 지표로 대신할 수 있는가
"""
import sys, itertools
import numpy as np, pandas as pd
from scipy import stats

TAILS = ["D4", "D6.2", "D8", "D8i", "D9.2", "D18"]
NH, NT = 20, 6
LNPDB_DEFAULT = "/home/claude/lnpdb/data/LNPDB_for_LiON/LNPDB.csv"


def load_hamilton(path):
    df = pd.read_csv(path)
    g = {}
    for k, s in df.groupby(["strain", "organ", "cell"]):
        M = np.full((NH, NT), np.nan)
        for _, r in s.iterrows():
            M[int(r["head"]) - 1, TAILS.index(r["tail"])] = r["value"]
        g[k] = M
    return g


def decompose(M, iters=250):
    obs = ~np.isnan(M)
    F = np.where(obs, M, np.nanmean(M))
    for _ in range(iters):
        gm = F.mean(); h = F.mean(1) - gm; t = F.mean(0) - gm
        fit = gm + h[:, None] + t[None, :]
        F = np.where(obs, M, fit)
    return h, t, np.where(obs, M - fit, np.nan)


def load_lnpdb(path):
    D = pd.read_csv(path, low_memory=False)
    D = D.dropna(subset=["Experiment_value", "Publication_PMID"]).copy()
    D["pub"] = D["Publication_PMID"].map(str)
    return D


def main():
    ham = sys.argv[1] if len(sys.argv) > 1 else "hamilton_s14_extracted.csv"
    lnp = sys.argv[2] if len(sys.argv) > 2 else LNPDB_DEFAULT
    G = load_hamilton(ham)
    keys = list(G)
    H = np.array([decompose(G[k])[0] for k in keys])          # 조건 x 머리
    Z = (H - H.mean(1, keepdims=True)) / H.std(1, keepdims=True)

    print("=== A3. ICC — 머리 효과 중 조건 사이에서 공유되는 몫 ===")
    # ICC(1): 조건 안에서 표준화한 뒤, 머리를 군으로 보는 일원 임의효과
    k_, n_ = Z.shape[0], Z.shape[1]
    gm = Z.mean()
    msb = k_ * ((Z.mean(0) - gm) ** 2).sum() / (n_ - 1)        # 머리 사이
    msw = ((Z - Z.mean(0)) ** 2).sum() / (n_ * (k_ - 1))       # 머리 안
    icc = (msb - msw) / (msb + (k_ - 1) * msw)
    print("  ICC(1) = %.4f   (조건 %d · 머리 %d)" % (icc, k_, n_))
    print("  주의: 조건 안에서 표준화한 뒤의 값이므로 '순위 일관도'이지 절대 일치도가 아니다")
    # 전체 분산 중 공유 가능한 몫의 상한
    mask = np.isfinite(G[keys[0]])
    sh = []
    for k in keys:
        h, t, R = decompose(G[k])
        v = [np.var(np.add.outer(h, np.zeros(NT))[mask]),
             np.var(np.add.outer(np.zeros(NH), t)[mask]), np.nanvar(R)]
        sh.append(v[0] / sum(v) * 100)
    print("  머리 분산 비중 중앙 %.1f%% x ICC %.4f = 전체 분산의 %.2f%% 가 상한"
          % (np.median(sh), icc, np.median(sh) * icc))

    print("\n=== A4. 환경에 덜 흔들리는 머리를 먼저 고른다 ===")
    sd = Z.std(0)
    order = np.argsort(sd)
    print("  가장 안정  머리 %2d  SD %.3f" % (order[0] + 1, sd[order[0]]))
    print("  가장 불안정 머리 %2d  SD %.3f" % (order[-1] + 1, sd[order[-1]]))
    print("  안정성 비 %.2f배 (표준화 효과의 최대/최소)" % (sd[order[-1]] / sd[order[0]]))
    sd_raw = H.std(0)
    print("  참고: 표준화 전 효과로 재면 %.2f배 (머리 %d / 머리 %d)"
          % (sd_raw.max() / sd_raw.min(),
             int(np.argmax(sd_raw)) + 1, int(np.argmin(sd_raw)) + 1))
    r_es = stats.spearmanr(sd, np.abs(Z.mean(0)))[0]
    print("  불안정성과 효과 크기의 상관 %+.3f  → %s"
          % (r_es, "효과가 큰 머리가 불안정한 것은 아니다" if abs(r_es) < .3 else "교란 가능"))
    # 결측이 불안정성을 만들지 않았는지 점검 (111단계 감수 지적)
    nmiss = np.array([int((~np.isfinite(G[keys[0]][i])).sum()) for i in range(NH)])
    print("  [교란 점검] 머리별 결측 수와 불안정성 상관 %+.4f (p=%.3f)"
          % stats.spearmanr(nmiss, sd)[:2])

    print("\n=== A5. 세포가 비슷하면 머리 효과도 비슷한가 ===")
    same, diff = [], []
    for a, b in itertools.combinations(range(len(keys)), 2):
        if keys[a][0] != keys[b][0]:
            continue
        r = stats.spearmanr(H[a], H[b])[0]
        (same if keys[a][1] == keys[b][1] else diff).append(r)
    print("  같은 기관 쌍 %3d개  중앙 %+.4f" % (len(same), np.median(same)))
    print("  다른 기관 쌍 %3d개  중앙 %+.4f" % (len(diff), np.median(diff)))
    print("  차이 %+.4f  → %s" % (np.median(same) - np.median(diff),
          "기관 분류로는 설명 안 됨" if abs(np.median(same) - np.median(diff)) < .1 else "설명됨"))
    IMM = {"Leukocyte", "Monocyte", "T", "B", "NK", "DC", "Kupffer"}
    si, di = [], []
    for a, b in itertools.combinations(range(len(keys)), 2):
        if keys[a][0] != keys[b][0]:
            continue
        r = stats.spearmanr(H[a], H[b])[0]
        ((si if (keys[a][2] in IMM) == (keys[b][2] in IMM) else di)).append(r)
    print("  면역/비면역 같은 쪽 %+.4f · 다른 쪽 %+.4f · 차이 %+.4f"
          % (np.median(si), np.median(di), np.median(si) - np.median(di)))

    # ---- LNPDB 가 필요한 세 가지 ----
    try:
        D = load_lnpdb(lnp)
    except Exception as e:
        print("\n[A1 · A2 · A6 건너뜀] LNPDB 를 열지 못했습니다: %s" % e)
        print("  경로를 두 번째 인자로 주거나 LNPDB_DEFAULT 를 고치세요.")
        return

    print("\n=== LNPDB %d행 · 논문 %d개 ===" % (len(D), D["pub"].nunique()))

    print("\n=== A1. 흡수와 기능을 같은 라이브러리에서 함께 잰 자료 ===")
    if "Experiment_method" in D.columns:
        kinds = D.groupby("pub")["Experiment_method"].nunique()
        multi = sorted(kinds[kinds > 1].index)
        print("  측정법이 둘 이상인 논문 %d개 %s" % (len(multi), multi[:6]))
        UP = ("uptake", "accumulation", "biodistribution")
        FN = ("luminescence", "protein", "expression", "editing", "knockdown")
        real = []
        for p in multi:
            ms = [m.lower() for m in D[D["pub"] == p]["Experiment_method"].dropna().unique()]
            has_u = any(any(w in m for w in UP) for m in ms)
            has_f = any(any(w in m for w in FN) for m in ms)
            print("    %-12s %s%s" % (p, sorted(set(ms))[:3],
                  "   <- 흡수+기능 둘 다" if (has_u and has_f) else ""))
            if has_u and has_f:
                real.append(p)
        print("  흡수와 기능을 함께 잰 논문 %d개 → %s" % (len(real),
              "판정 불가 (쌍이 부족하다)" if len(real) < 3 else "시험 가능"))
        print("  발광의 변형끼리는 둘 다 기능 측정이므로 쌍으로 세면 안 된다")
    else:
        print("  Experiment_method 열이 없습니다 → 판정 불가")

    print("\n=== A6. 세포를 쓰지 않는 물리화학 지표 ===")
    print("  입자 측정은 별도 열이 아니라 Experiment_method 의 값으로 들어 있다.")
    PHYS = ("diameter", "zeta", "pdi", "encapsul", "hemolysis", "uptake")
    FUNC = ("luminescence", "protein", "expression", "editing", "knockdown")
    KEY = "IL_head_name"   # 묻는 것은 "머리 효과"이므로 머리로 묶는다
    #   (LNP_ID 는 행 번호라 결합 키가 못 된다)
    piv = D.dropna(subset=["Experiment_method", "Experiment_value", KEY])
    found = False; rs_all = []
    for p, s_ in piv.groupby("pub"):
        ms = s_["Experiment_method"].unique()
        ph = [m for m in ms if any(w in m.lower() for w in PHYS)]
        fn = [m for m in ms if any(w in m.lower() for w in FUNC)]
        if not ph or not fn:
            continue
        found = True
        f = (s_[s_["Experiment_method"] == fn[0]]
             .groupby(KEY)["Experiment_value"].mean())
        for m in ph:
            x = (s_[s_["Experiment_method"] == m]
                 .groupby(KEY)["Experiment_value"].mean())
            j = x.index.intersection(f.index)
            if len(j) < 5:
                continue
            r, pv = stats.spearmanr(x[j], f[j])
            print("    논문 %-12s %-18s 머리 %2d종  r=%+.4f  p=%.4f"
                  % (p, m[:18], len(j), r, pv))
            rs_all.append(abs(r))
    if not found:
        print("    짝지을 수 있는 논문이 없습니다")
    elif rs_all:
        print("  절대 상관 중앙 %.2f" % np.median(rs_all))
    print("  주의: 이런 논문이 두 편뿐이다. 두 편으로는 유용성을 주장할 수 없다")
    print("  (109단계 판정: 약한 통과)")

    print("\n=== A2. 공통 기준 지질로 척도를 맞춘다 ===")
    print("  110단계에서 이 항목의 해석을 좁혔다 — s110.py 참조.")
    print("  요지: 27.7%% RMSE 감소는 '보정 안 함'과의 비교였고,")
    print("        z점수화와 비교하면 이득은 라이브러리가 서로 다른")
    print("        화학 구역을 볼 때에만 남는다.")


if __name__ == "__main__":
    main()
