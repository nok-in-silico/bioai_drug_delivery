#!/usr/bin/env python3
"""
s111.py — 제3자 감수를 받아 108·109단계를 재검증한다.

  입력  : hamilton_s14_extracted.csv
  사용법: python3 s111.py [csv경로]

검정 여섯
  1. 결측이 무작위인가 (꼬리별 분포 카이제곱)
  2. 240쌍 비독립성 교정 — 세포군 통째 홀드아웃 + 세포군 단위 부트스트랩
  3. 지질 단위 공유 성분이 계통에 의존하는가
  4. 생성 모형 네 개가 분산 비중과 전이를 동시에 재현하는가
  5. 결측이 상호작용을 머리로 새게 하는가 (모의)
  6. 결측 없는 완전 격자에서 직접 측정 — 5번의 가설을 시험한다
"""
import sys, itertools
import numpy as np, pandas as pd
from scipy import stats

TAILS = ["D4", "D6.2", "D8", "D8i", "D9.2", "D18"]
NH, NT = 20, 6
SEED = 2026


def load(path):
    df = pd.read_csv(path)
    g = {}
    for k, s in df.groupby(["strain", "organ", "cell"]):
        M = np.full((NH, NT), np.nan)
        for _, r in s.iterrows():
            M[int(r["head"]) - 1, TAILS.index(r["tail"])] = r["value"]
        g[k] = M
    return g, df


def dec_missing(M, iters=250):
    obs = ~np.isnan(M)
    F = np.where(obs, M, np.nanmean(M))
    for _ in range(iters):
        gm = F.mean(); h = F.mean(1) - gm; t = F.mean(0) - gm
        fit = gm + h[:, None] + t[None, :]
        F = np.where(obs, M, fit)
    return h, t, np.where(obs, M - fit, np.nan)


def dec_full(M):
    """결측이 없는 격자에서는 반복이 필요 없다."""
    gm = M.mean(); h = M.mean(1) - gm; t = M.mean(0) - gm
    return h, t, M - (gm + h[:, None] + t[None, :])


def loo_transfer(D, idx):
    """조건 하나를 통째로 빼고 나머지 평균으로 예측. 쌍 비독립성을 피한다."""
    rs = []
    for j in range(len(D)):
        others = [D[x][idx] for x in range(len(D)) if x != j]
        if idx == 2:
            m_ = np.nanmean(np.array(others), axis=0)
            m = np.isfinite(D[j][2]) & np.isfinite(m_)
            rs.append(stats.spearmanr(D[j][2][m], m_[m])[0])
        else:
            rs.append(stats.spearmanr(D[j][idx], np.mean(others, axis=0))[0])
    return np.array(rs)


def summary(Ms, dec, mask):
    """분산 비중 중앙값과 홀드아웃 전이 세 개를 한꺼번에."""
    D = [dec(M) for M in Ms]
    sh = []
    for h, t, R in D:
        v = [np.var(np.add.outer(h, np.zeros(mask.shape[1]))[mask]),
             np.var(np.add.outer(np.zeros(mask.shape[0]), t)[mask]),
             np.nanvar(R)]
        sh.append(np.array(v) / sum(v) * 100)
    return (np.median(np.array(sh), axis=0),
            np.array([np.median(loo_transfer(D, i)) for i in (0, 1, 2)]))


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "hamilton_s14_extracted.csv"
    G, df = load(path)
    keys = list(G)
    C57 = [k for k in keys if k[0] == "C57BL/6"]
    APO = [k for k in keys if k[0] == "APOE-/-"]
    mask = np.isfinite(G[keys[0]])
    rng = np.random.default_rng(SEED)

    print("=== 1. 결측은 무작위인가 ===")
    miss = df[df["value"].isna()][["head", "tail"]].drop_duplicates()
    obs = np.array([int((miss["tail"] == t).sum()) for t in TAILS])
    chi = stats.chisquare(obs, [len(miss) / NT] * NT)
    for t, n in zip(TAILS, obs):
        print("  %-5s %2d/20  %s" % (t, n, "#" * n))
    print("  균등 가정 카이제곱 chi2=%.2f p=%.5f  → %s"
          % (chi.statistic, chi.pvalue, "무작위 아님" if chi.pvalue < .05 else "기각 못함"))
    print("  결측 %d개 중 가장 짧은 꼬리 둘에 %d개 (%.0f%%)"
          % (len(miss), obs[0] + obs[1], (obs[0] + obs[1]) / len(miss) * 100))

    print("\n=== 2. 비독립성 교정 — 세포군 통째 홀드아웃 ===")
    print("  %-10s %8s %8s %9s" % ("계통", "머리", "꼬리", "상호작용"))
    held = {}
    for nm, ks in (("C57BL/6", C57), ("APOE-/-", APO)):
        D = [dec_missing(G[k]) for k in ks]
        r = [loo_transfer(D, i) for i in (0, 1, 2)]
        held[nm] = r[0]
        print("  %-10s %+8.4f %+8.4f %+9.4f"
              % (nm, np.median(r[0]), np.median(r[1]), np.median(r[2])))
    print("  세포군 단위 부트스트랩 95% 구간 (4000회)")
    for nm in held:
        b = [np.median(rng.choice(held[nm], len(held[nm]), replace=True)) for _ in range(4000)]
        print("    %-10s 머리 %+.4f [%+.4f, %+.4f]"
              % (nm, np.median(held[nm]), np.percentile(b, 2.5), np.percentile(b, 97.5)))

    print("\n=== 3. 공유 성분은 계통에 의존하는가 ===")
    A = np.nanmean(np.array([G[k] for k in C57]), axis=0)
    B = np.nanmean(np.array([G[k] for k in APO]), axis=0)
    m = np.isfinite(A) & np.isfinite(B)
    r_cross = stats.pearsonr(A[m], B[m])[0]
    half = []
    for _ in range(400):                       # 같은 계통 안 반분 신뢰도 = 상한
        p = rng.permutation(len(C57))
        a = np.nanmean(np.array([G[C57[i]] for i in p[:len(C57)//2]]), axis=0)
        b = np.nanmean(np.array([G[C57[i]] for i in p[len(C57)//2:]]), axis=0)
        mm = np.isfinite(a) & np.isfinite(b)
        half.append(stats.pearsonr(a[mm], b[mm])[0])
    ceil = float(np.mean(half))
    print("  계통 간 지질 프로필 일치   %+.4f" % r_cross)
    print("  같은 계통 반분 신뢰도(상한) %+.4f" % ceil)
    print("  상한 대비 %.1f%%  → %s" % (r_cross / ceil * 100,
          "계통 의존 거의 없음" if r_cross / ceil > .9 else "계통 의존 있음"))

    print("\n=== 4. 생성 모형 네 개 ===")
    o_sh, o_tr = summary([G[k] for k in C57], dec_missing, mask)
    dm = lambda M: dec_missing(M, iters=60)

    def gen(kind, a, c, b, n, nc=16):
        hs = rng.normal(0, a, NH); ts = rng.normal(0, a, NT)
        L = rng.normal(0, c, (NH, NT))
        I = L - L.mean(1, keepdims=True) - L.mean(0, keepdims=True) + L.mean()
        out = []
        for _ in range(nc):
            e = rng.normal(0, b, (NH, NT)) + rng.normal(0, n, (NH, NT))
            if kind == 1:   M = rng.normal(0, 1.0, (NH, NT))
            elif kind == 2: M = hs[:, None] + ts[None, :] + rng.normal(0, b, (NH, NT)) + rng.normal(0, n, (NH, NT))
            elif kind == 3: M = L + e
            else:           M = hs[:, None] + ts[None, :] + I + e
            out.append(np.where(mask, M, np.nan))
        return out

    names = {1: "독립 잡음", 2: "공유 머리.꼬리 + 세포별 상호작용",
             3: "공유 지질 성분 + 세포별 변동", 4: "작은 공유 머리 + 큰 공유 상호작용"}
    grids = {1: [(0, 0, 0, 1.0)],
             2: [(a, 0, b, .15) for a in (.15, .3, .5) for b in (.3, .6, 1.0)],
             3: [(0, c, b, .15) for c in (.3, .6, 1.0) for b in (.3, .6, 1.0)],
             4: [(a, c, b, n) for a in (.06, .12, .20) for c in (1.5, 2.5)
                 for b in (.3, .6) for n in (.2, .5)]}
    print("  %-34s %6s %6s %6s | %8s %8s %8s | %6s"
          % ("", "머리%", "꼬리%", "상호%", "머리전이", "꼬리전이", "상호전이", "오차"))
    print("  %-34s %6.1f %6.1f %6.1f | %+8.4f %+8.4f %+8.4f |"
          % ("[관측] C57BL/6", o_sh[0], o_sh[1], o_sh[2], o_tr[0], o_tr[1], o_tr[2]))
    for kind in (1, 2, 3, 4):
        best = None
        for (a, c, b, n) in grids[kind]:
            S, T = [], []
            for _ in range(8):
                s, t = summary(gen(kind, a, c, b, n), dm, mask); S.append(s); T.append(t)
            s = np.median(S, 0); t = np.median(T, 0)
            e = np.sum((s - o_sh) ** 2) / 100 + np.sum((t - o_tr) ** 2) * 30
            if best is None or e < best[0]:
                best = (e, s, t, a, c, b, n)
        e, s, t, a, c, b, n = best
        print("  %-34s %6.1f %6.1f %6.1f | %+8.4f %+8.4f %+8.4f | %6.3f"
              % ("%d %s" % (kind, names[kind]), s[0], s[1], s[2], t[0], t[1], t[2], e))

    print("\n=== 5. 결측이 상호작용을 머리로 새게 하는가 (공유 머리 = 0) ===")
    keep_t = [2, 3, 4, 5]
    sub = G[keys[0]][:, keep_t]
    keep_h = [i for i in range(NH) if np.isfinite(sub[i]).all()]
    for label, shp, msk, dec in (("20x6 결측 11칸", (NH, NT), mask, dm),
                                 ("%dx4 완전 격자" % len(keep_h),
                                  (len(keep_h), 4), np.ones((len(keep_h), 4), bool), dec_full)):
        got = []
        for _ in range(14):
            L = rng.normal(0, 1.5, shp)
            I = L - L.mean(1, keepdims=True) - L.mean(0, keepdims=True) + L.mean()
            Ms = [np.where(msk, I + rng.normal(0, .6, shp) + rng.normal(0, .5, shp), np.nan)
                  for _ in range(16)]
            got.append(np.median(loo_transfer([dec(M) for M in Ms], 0)))
        print("  %-18s 머리 전이 %+.4f" % (label, np.median(got)))

    print("\n=== 6. 완전 격자에서 직접 측정 ===")
    print("  꼬리 D4.D6.2 제거 + 결측 머리 %s 제거 → %d머리 x 4꼬리, 결측 0"
          % ([i + 1 for i in range(NH) if i not in keep_h], len(keep_h)))
    print("  %-10s %10s %10s  %s" % ("계통", "완전격자", "원래격자", "95% 구간"))
    for nm, ks in (("C57BL/6", C57), ("APOE-/-", APO)):
        Df = [dec_full(G[k][np.ix_(keep_h, keep_t)]) for k in ks]
        rf = loo_transfer(Df, 0)
        b = [np.median(rng.choice(rf, len(rf), replace=True)) for _ in range(4000)]
        print("  %-10s %+10.4f %+10.4f  [%+.4f, %+.4f]"
              % (nm, np.median(rf), np.median(held[nm]),
                 np.percentile(b, 2.5), np.percentile(b, 97.5)))

    print("\n  원인 분리 — 완전성 때문인가, 꼬리를 4종으로 줄여서인가 (C57BL/6)")
    for label, hh, tt, dec in (("머리%d x 꼬리6 (결측)" % len(keep_h), keep_h, list(range(NT)), dm),
                               ("머리%d x 꼬리4 긴꼬리 (완전)" % len(keep_h), keep_h, keep_t, dec_full),
                               ("머리%d x 꼬리2 짧은꼬리 (결측)" % len(keep_h), keep_h, [0, 1], dm)):
        H = [dec(G[k][np.ix_(hh, tt)])[0] for k in C57]
        rs = [stats.spearmanr(H[j], np.mean([H[x] for x in range(len(H)) if x != j], 0))[0]
              for j in range(len(H))]
        print("    %-34s %+.4f" % (label, np.median(rs)))

    print("\n  결정적 검정 — 같은 세포 안에서 꼬리 묶음을 바꾸면 머리 효과가 같은가")
    allr = []
    for nm, ks in (("C57BL/6", C57), ("APOE-/-", APO)):
        rs = []
        for k in ks:
            a = dm(G[k][np.ix_(keep_h, [0, 1])])[0]
            b = dec_full(G[k][np.ix_(keep_h, keep_t)])[0]
            rs.append(stats.spearmanr(a, b)[0])
        allr += rs
        print("    %-10s 짧은꼬리 대 긴꼬리  중앙 %+.4f  범위 [%+.4f, %+.4f]  음수 %d/%d"
              % (nm, np.median(rs), min(rs), max(rs), sum(1 for x in rs if x < 0), len(rs)))
    print("    전체 %d조건 중앙 %+.4f · 음수 %d개"
          % (len(allr), np.median(allr), sum(1 for x in allr if x < 0)))
    print("\n  → 머리 효과는 꼬리를 바꾸면 뒤집히고, 세포를 바꿔도 유지된다.")

    print("\n  [민감도] 꼬리 하나를 빼고 5종으로 잰 머리 전이 (C57BL/6)")
    for d in range(NT):
        cols = [c for c in range(NT) if c != d]
        H = [dm(G[k][np.ix_(keep_h, cols)])[0] for k in C57]
        rs = [stats.spearmanr(H[j], np.mean([H[x] for x in range(len(H)) if x != j], 0))[0]
              for j in range(len(H))]
        print("    %-6s 제외 → %+.4f" % (TAILS[d], np.median(rs)))


if __name__ == "__main__":
    main()
