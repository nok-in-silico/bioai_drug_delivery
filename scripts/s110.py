#!/usr/bin/env python3
"""
s110.py — 기준 지질(anchor)을 몇 개 넣어야 하는가. 설계 모의.

  이것은 설계 모의이지 생물학 모의가 아니다. 모든 모수를 실제 자료에서 추정해
  넣고, 바꾸는 것은 "기준 지질을 몇 개 넣는가"와 "라이브러리가 서로 얼마나 다른
  화학 구역을 보는가"뿐이다.

  입력  : hamilton_s14_extracted.csv  (머리 SD · 잔차 SD · ICC)
          LNPDB.csv                   (연구 간 척도 차이, 실제 라이브러리 비동등성)
  사용법: python3 s110.py [hamilton.csv] [LNPDB.csv]
"""
import sys, itertools
import numpy as np, pandas as pd
from scipy import stats

TAILS = ["D4", "D6.2", "D8", "D8i", "D9.2", "D18"]
NH, NT = 20, 6
LNPDB_DEFAULT = "/home/claude/lnpdb/data/LNPDB_for_LiON/LNPDB.csv"
SEED = 110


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


def params(G):
    keys = list(G)
    H, R = [], []
    for k in keys:
        h, t, res = decompose(G[k])
        H.append(h); R.append(res[np.isfinite(res)])
    H = np.array(H)
    Z = (H - H.mean(1, keepdims=True)) / H.std(1, keepdims=True)
    k_, n_ = Z.shape
    gm = Z.mean()
    msb = k_ * ((Z.mean(0) - gm) ** 2).sum() / (n_ - 1)
    msw = ((Z - Z.mean(0)) ** 2).sum() / (n_ * (k_ - 1))
    icc = (msb - msw) / (msb + (k_ - 1) * msw)
    return float(np.median(H.std(1))), float(np.median([r.std() for r in R])), float(icc)


def simulate(rng, n_studies, n_heads, per_study, k_anchor, width, reps=200,
             sd_shared=0.131, sd_err=0.196, anchor_reps=1):
    """비동등성 width(0~1)에서 기준 지질 보정과 z점수화를 겨룬다.
       width=1 이면 모든 연구가 효과 분포 전체를 본다(동등).
       작을수록 연구마다 좁은 구역만 본다(비동등)."""
    za, zz = [], []
    for _ in range(reps):
        mu = rng.normal(0, sd_shared, n_heads)        # 공유 머리 효과(참값)
        rank = np.argsort(np.argsort(mu))            # 효과 순위
        anchors = list(rng.choice(n_heads, k_anchor, replace=False))
        pool = [i for i in range(n_heads) if i not in anchors]
        obs, seen = {}, {}
        for s in range(n_studies):
            lo = rng.uniform(0, max(1e-9, 1 - width))
            sel = [i for i in pool if lo <= rank[i] / n_heads < lo + width]
            if len(sel) > per_study:
                sel = list(rng.choice(sel, per_study, replace=False))
            if len(sel) < 3:
                continue
            a, b = rng.normal(0, 1.0), np.exp(rng.normal(0, 1.024))   # 연구별 이동·배율
            ids = sel + anchors
            v = {}
            for i in ids:
                n = anchor_reps if i in anchors else 1
                v[i] = a + b * mu[i] + rng.normal(0, sd_err / np.sqrt(n))
            obs[s] = v; seen[s] = sel
        if len(obs) < 2:
            continue
        # (1) z점수화 — 그 연구가 잰 전부로 척도를 잡는다
        est_z = {}
        for s, v in obs.items():
            x = np.array(list(v.values())); m, sd = x.mean(), x.std() or 1
            for i in v:
                est_z.setdefault(i, []).append((v[i] - m) / sd)
        # (2) 기준 지질 — 기준 지질만으로 척도를 잡는다
        est_a = {}
        for s, v in obs.items():
            x = np.array([v[i] for i in anchors]); m, sd = x.mean(), x.std() or 1
            for i in v:
                if i in anchors:
                    continue
                est_a.setdefault(i, []).append((v[i] - m) / sd)
        for est, out in ((est_z, zz), (est_a, za)):
            ks = [i for i in est if i not in anchors and len(est[i]) >= 1]
            if len(ks) < 5:
                continue
            out.append(stats.spearmanr([np.mean(est[i]) for i in ks], [mu[i] for i in ks])[0])
    return (float(np.median(zz)) if zz else np.nan,
            float(np.median(za)) if za else np.nan)


def main():
    ham = sys.argv[1] if len(sys.argv) > 1 else "hamilton_s14_extracted.csv"
    lnp = sys.argv[2] if len(sys.argv) > 2 else LNPDB_DEFAULT
    rng = np.random.default_rng(SEED)
    G = load_hamilton(ham)
    sd_h, sd_r, icc = params(G)

    print("=== 실제 자료에서 고정한 모수 ===")
    print("  머리 효과 SD (조건 내)  %.4f" % sd_h)
    print("  잔차 SD                %.4f" % sd_r)
    print("  ICC (조건 간 공유 비율)  %.4f" % icc)
    sd_shared = sd_h * np.sqrt(icc)
    sd_err = sd_r / np.sqrt(NT)
    print("  → 공유 성분 SD %.3f  대  머리 하나의 추정 오차 %.3f" % (sd_shared, sd_err))
    print("  %s" % ("측정 오차가 신호보다 크다" if sd_err > sd_shared else "신호가 오차보다 크다"))

    print("\n=== 비동등성에 따른 두 방법의 성적 (연구 10 · 머리 100 · 각 20종 · k=10) ===")
    print("  %-14s %10s %10s %9s" % ("탐색 구간 폭", "z점수화", "기준지질", "차이"))
    for w, nm in ((1.00, "전체 (동등)"), (0.67, "67%"), (0.44, "44%"), (0.28, "28%")):
        z, a = simulate(rng, 10, 100, 20, 10, w, reps=150,
                        sd_shared=sd_shared, sd_err=sd_err)
        print("  %-14s %+10.4f %+10.4f %+9.4f" % (nm, z, a, a - z))

    print("\n=== 강한 비동등(28%)에서 기준 지질 수 ===")
    print("  %-6s %10s %10s %9s" % ("k", "z점수화", "기준지질", "차이"))
    for k in (5, 10, 20, 30):
        z, a = simulate(rng, 10, 100, 20, k, 0.28, reps=150,
                        sd_shared=sd_shared, sd_err=sd_err)
        print("  %-6d %+10.4f %+10.4f %+9.4f" % (k, z, a, a - z))

    print("\n=== 기준 지질을 반복측정하면 (k=10 · 28%) ===")
    for nrep in (1, 6, 30):
        z, a = simulate(rng, 10, 100, 20, 10, 0.28, reps=150,
                        sd_shared=sd_shared, sd_err=sd_err, anchor_reps=nrep)
        print("  %2d회 측정 → 차이 %+.4f" % (nrep, a - z))

    # ---- 실제 라이브러리는 얼마나 비동등한가 ----
    try:
        D = pd.read_csv(lnp, low_memory=False)
    except Exception as e:
        print("\n[실제 라이브러리 측정 건너뜀] LNPDB 를 열지 못했습니다: %s" % e)
        return
    D = D.dropna(subset=["Experiment_value", "Publication_PMID"]).copy()
    D["pub"] = D["Publication_PMID"].map(str)
    # 측정법을 하나로 고정하지 않으면 nm·mV·% 가 섞여 척도 비교가 무의미해진다
    L = D[D["Experiment_method"] == "luminescence_normalized"]
    print("\n=== 연구 간 척도 차이 (LNPDB · luminescence_normalized) ===")
    mu = L.groupby("pub")["Experiment_value"].mean()
    sdv = L.groupby("pub")["Experiment_value"].std()
    print("  논문 %d개 · 값 범위 %.2f ~ %.2f (이미 로그 척도로 보인다)"
          % (len(mu), L["Experiment_value"].min(), L["Experiment_value"].max()))
    print("  논문별 평균: SD %.4f · 범위 %+.3f ~ %+.3f" % (mu.std(), mu.min(), mu.max()))
    print("  논문별 산포: 중앙 SD %.3f · 범위 %.3f ~ %.3f"
          % (sdv.median(), sdv.min(), sdv.max()))
    if abs(mu.std()) < 0.01:
        print("  → 논문 평균이 모두 0 이다. 이 열은 이미 논문별로 정규화돼 있어서")
        print("     연구 간 척도 차이를 여기서 잴 수 없다.")
        print("     110단계 기록의 'log 척도 SD 1.024 · 최대/최소 91배' 는 이 열로는")
        print("     재현되지 않는다. 그 수치의 출처를 재확인해야 한다.")
        print("     아래 모의는 척도 차이를 SD 1.024 로 가정하고 돌린 것이다.")

    # ---- 머리 LogP 로 라이브러리 비동등성을 잰다 ----
    print("\n=== 실제 라이브러리의 비동등성 (머리 LogP 기준) ===")
    try:
        from rdkit import Chem
        from rdkit.Chem import Crippen
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
    except Exception as e:
        print("  rdkit 이 없어 건너뜁니다: %s" % e)
        return
    H = L.dropna(subset=["IL_head_SMILES"]).drop_duplicates(["pub", "IL_head_SMILES"])
    smi = sorted(H["IL_head_SMILES"].unique())
    lp = {}
    for sm in smi:
        m = Chem.MolFromSmiles(sm)
        if m is not None:
            lp[sm] = Crippen.MolLogP(m)
    H = H[H["IL_head_SMILES"].isin(lp)].copy()
    H["hlogp"] = H["IL_head_SMILES"].map(lp)
    cnt = H.groupby("pub")["IL_head_SMILES"].nunique()
    pubs = sorted(cnt[cnt >= 10].index)
    allv = H["hlogp"].values
    spans = {}
    for p in pubs:
        v = H[H["pub"] == p]["hlogp"].values
        spans[p] = (stats.percentileofscore(allv, v.min()),
                    stats.percentileofscore(allv, v.max()))
    if len(pubs) < 2:
        print("  머리 10종 이상인 논문이 둘 미만입니다")
        return
    w = [(b - a) / 100 for a, b in spans.values()]
    print("  머리 구조를 아는 논문 %d개 · 머리 %d종 · 머리 10종 이상 %d개"
          % (H["pub"].nunique(), len(lp), len(pubs)))
    print("  각 논문이 덮는 전체 분포 폭: 중앙 %.0f%% (범위 %.0f~%.0f%%)"
          % (np.median(w) * 100, min(w) * 100, max(w) * 100))
    ov = []
    for a, b in itertools.combinations(pubs, 2):
        x, y = spans[a], spans[b]
        inter = max(0, min(x[1], y[1]) - max(x[0], y[0]))
        ov.append(inter / max(x[1] - x[0], y[1] - y[0], 1e-9))
    print("  논문 쌍 %d개의 범위 겹침: 중앙 %.0f%% · 최소 %.0f%%"
          % (len(ov), np.median(ov) * 100, min(ov) * 100))

    # 측정한 폭을 모의 결과에 대입해 이득을 읽는다 (하드코딩하지 않는다)
    med_w = float(np.median(w))
    z, a = simulate(rng, 10, 100, 20, 10, med_w, reps=150,
                    sd_shared=sd_shared, sd_err=sd_err)
    z2, a2 = simulate(rng, 10, 100, 20, 10, float(min(w)), reps=150,
                      sd_shared=sd_shared, sd_err=sd_err)
    print("\n  측정한 폭을 모의에 대입하면")
    print("    전형(폭 %.0f%%)       기준지질 이득 %+.4f" % (med_w * 100, a - z))
    print("    가장 좁은(폭 %.0f%%)  기준지질 이득 %+.4f" % (min(w) * 100, a2 - z2))
    print("\n  ★ 109단계 A2 의 27.7%% RMSE 감소는 '보정 안 함'과의 비교였다.")
    print("     그 중 대부분은 단순 z점수화로도 얻어진다. 위 표가 그것을 보여준다.")
    print("     기준 지질의 고유한 값어치는 라이브러리가 서로 다른 화학 구역을")
    print("     볼 때에만 남는다.")


if __name__ == "__main__":
    main()
