#!/usr/bin/env python3
"""
s108.py — Hamilton 복원 자료로 머리/꼬리/상호작용의 세포 간 전이를 독립 재현한다.

  입력  : hamilton_s14_extracted.csv  (extract_s14.py 의 출력)
  사용법: python3 s108.py [csv경로]

하는 일
  1. 조건(계통x세포군) 32개 각각에서 가법 분해 (머리 + 꼬리 + 상호작용)
  2. 조건 쌍의 스피어만 상관으로 전이성 측정
  3. 분산 비중을 신호 없는 경우의 기준선과 대조 (103단계 점검표 16번)
  4. 저자가 본문에 지목한 예외 두 개가 복원 자료에서 재현되는지 확인
"""
import sys, itertools
import numpy as np, pandas as pd
from scipy import stats

TAILS = ["D4", "D6.2", "D8", "D8i", "D9.2", "D18"]
NH, NT = 20, 6


def load(path):
    df = pd.read_csv(path)
    g = {}
    for k, s in df.groupby(["strain", "organ", "cell"]):
        M = np.full((NH, NT), np.nan)
        for _, r in s.iterrows():
            M[int(r["head"]) - 1, TAILS.index(r["tail"])] = r["value"]
        g[k] = M
    return g


def decompose(M, iters=250):
    """결측이 있는 격자에서 가법 분해. 결측은 현재 적합값으로 채우며 반복한다."""
    obs = ~np.isnan(M)
    F = np.where(obs, M, np.nanmean(M))
    for _ in range(iters):
        gm = F.mean()
        h = F.mean(axis=1) - gm
        t = F.mean(axis=0) - gm
        fit = gm + h[:, None] + t[None, :]
        F = np.where(obs, M, fit)
    return h, t, np.where(obs, M - fit, np.nan)


def pair_transfer(D, idx):
    """조건 쌍마다 성분 상관을 낸다. idx 0=머리 1=꼬리 2=상호작용"""
    out = []
    for a, b in itertools.combinations(range(len(D)), 2):
        if idx == 2:
            x, y = D[a][2].ravel(), D[b][2].ravel()
            m = np.isfinite(x) & np.isfinite(y)
            out.append(stats.spearmanr(x[m], y[m])[0])
        else:
            out.append(stats.spearmanr(D[a][idx], D[b][idx])[0])
    return np.array(out)


def shares(h, t, R, mask):
    v = [np.var(np.add.outer(h, np.zeros(NT))[mask]),
         np.var(np.add.outer(np.zeros(NH), t)[mask]),
         np.nanvar(R)]
    return np.array(v) / sum(v) * 100


def noise_baseline(mask, reps=400, seed=0):
    """같은 결측 패턴에서 신호가 전혀 없을 때의 분산 비중 기대값."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(reps):
        M = np.where(mask, rng.normal(0, 1, mask.shape), np.nan)
        h, t, R = decompose(M, iters=60)
        out.append(shares(h, t, R, mask))
    return np.median(np.array(out), axis=0)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "hamilton_s14_extracted.csv"
    G = load(path)
    keys = list(G)
    mask = np.isfinite(G[keys[0]])
    print("조건 %d개 · 격자 %dx%d · 결측 %d칸\n" % (len(G), NH, NT, (~mask).sum()))

    D = {k: decompose(G[k]) for k in keys}
    print("=== 1. 같은 계통 안 세포군 쌍의 전이 ===")
    print("%-10s %8s %8s %9s %6s" % ("계통", "머리", "꼬리", "상호작용", "쌍"))
    for st in ("C57BL/6", "APOE-/-"):
        ks = [k for k in keys if k[0] == st]
        Dl = [D[k] for k in ks]
        v = [np.median(pair_transfer(Dl, i)) for i in (0, 1, 2)]
        print("%-10s %+8.4f %+8.4f %+9.4f %6d"
              % (st, v[0], v[1], v[2], len(ks) * (len(ks) - 1) // 2))
    # 계통 내 쌍만 합친 것 = 108단계가 보고한 240쌍
    within = [np.concatenate([pair_transfer([D[k] for k in keys if k[0] == st], i)
                              for st in ("C57BL/6", "APOE-/-")]) for i in (0, 1, 2)]
    wv = [np.median(x) for x in within]
    print("%-10s %+8.4f %+8.4f %+9.4f %6d"
          % ("계통 내 합", wv[0], wv[1], wv[2], len(within[0])))
    Dall = [D[k] for k in keys]
    allv = [np.median(pair_transfer(Dall, i)) for i in (0, 1, 2)]
    print("%-10s %+8.4f %+8.4f %+9.4f %6d"
          % ("전체", allv[0], allv[1], allv[2], len(keys) * (len(keys) - 1) // 2))
    print("  P3 (꼬리가 머리보다 잘 전이) 격차 — 계통 내 %+.4f · 전체 %+.4f"
          % (wv[1] - wv[0], allv[1] - allv[0]))
    print("  주의: 이 240쌍은 서로 독립이 아니다. 111단계에서 세포군 홀드아웃으로 고쳤다")

    print("\n=== 2. 분산 비중 대 신호 없는 경우의 기준선 ===")
    base = noise_baseline(mask)
    print("  기준선 (머리/꼬리/상호작용): %.1f / %.1f / %.1f %%" % tuple(base))
    obs = np.array([shares(*D[k], mask) for k in keys])
    med = np.median(obs, axis=0)
    print("  관측 중앙     : %.1f / %.1f / %.1f %%" % tuple(med))
    for i, nm in enumerate(("머리", "꼬리", "상호작용")):
        n = int((obs[:, i] > base[i]).sum())
        print("  %-5s 기준선 초과 %2d/%d 조건 (중앙 차이 %+.1f%%p)"
              % (nm, n, len(keys), med[i] - base[i]))

    print("\n=== 3. 저자 서술과의 외부 검산 ===")
    print("  논문 본문이 지목한 예외 두 개가 복원 자료에서도 최저인가")
    for st, organ, cell in (("C57BL/6", "Liver", "Endothelial"),
                            ("APOE-/-", "Lungs", "Leukocyte")):
        ks = [k for k in keys if k[0] == st]
        means = {k: np.nanmean(G[k]) for k in ks}
        lo = min(means, key=means.get)
        hit = (lo[1], lo[2]) == (organ, cell)
        print("    %-9s 최저 조건 = %s %s (%.3f)  기대 %s %s  → %s"
              % (st, lo[1], lo[2], means[lo], organ, cell, "일치" if hit else "불일치"))


if __name__ == "__main__":
    main()
