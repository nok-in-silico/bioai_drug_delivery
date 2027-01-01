#!/usr/bin/env python3
"""PREREG_202 14절 — 트립신/키모트립신 차이로 ΔG 측정 오차 σ 를 추정한다.

사전 등록: ddg/PREREG_202.md 14절 (자료 열기 전 고정).

  d            = deltaG_t - deltaG_c
  주추정량      sigma_dG = SD(d) / 2          (합친 dG_ML 의 오차)
  민감도 ①     sigma_dG = SD(d) / sqrt(2)     (합쳐도 나아지지 않는다고 봄)
  민감도 ②     SD 대신 1.4826 * MAD
  sigma_eps    = 2 * sigma_dG                 (202 11-1 정정 공식)

판정: sigma_eps^2 가 eps 관측 분산 0.3576 (SD 0.598) 중 몇 %인가.
  < 25%   양쪽 기준 유지
  25~50%  주기준 유지 / 보조기준 철회 → 결론 약하게
  >= 50%  양쪽 철회

표준 라이브러리만 쓴다 (주 환경의 numpy 1.26.4 를 건드리지 않기 위해).

사용법:
  python3 ddg202_sigma.py <Tsuboyama2023_Dataset2_Dataset3_20230416.csv>
"""
import csv
import math
import sys
from collections import Counter, defaultdict

EPS_VAR = 0.3576          # 201 11-1: eps 관측 SD 0.598 의 제곱
EPS_SD = 0.598
CLIP_LO, CLIP_HI = -1.0, 5.0
CLIP_TOL = 1e-6           # 경계에 '붙은' 값으로 볼 여유
CI_TO_SD = 3.92           # 95% CI 폭 -> SD
MAD_TO_SD = 1.4826
MIN_N_DOMAIN = 100        # 점검표 32번: 그룹당 최소 표본 수를 미리 정한다


def fnum(s):
    """빈 칸·비수치는 None."""
    if s is None:
        return None
    s = s.strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def sd(xs):
    n = len(xs)
    if n < 2:
        return None
    m = sum(xs) / n
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))


def median(xs):
    if not xs:
        return None
    ys = sorted(xs)
    n = len(ys)
    return ys[n // 2] if n % 2 else 0.5 * (ys[n // 2 - 1] + ys[n // 2])


def quantile(xs, q):
    if not xs:
        return None
    ys = sorted(xs)
    if len(ys) == 1:
        return ys[0]
    pos = q * (len(ys) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(ys) - 1)
    return ys[lo] + (ys[hi] - ys[lo]) * (pos - lo)


def at_clip(v):
    return v is not None and (v <= CLIP_LO + CLIP_TOL or v >= CLIP_HI - CLIP_TOL)


def main(path):
    total = 0
    mut_types = Counter()
    dgml_markers = Counter()

    n_missing_tc = 0
    n_clipped = 0
    kept = []                      # (WT_name, d)
    ci_widths = []                 # 방법 B: deltaG_95CI (제외 후 행만)
    by_dom = defaultdict(list)

    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        for row in rd:
            total += 1
            mut_types[row.get("mut_type", "") or "(empty)"] += 1

            dgml_raw = (row.get("dG_ML") or "").strip()
            if dgml_raw in ("<-1", ">5"):
                dgml_markers[dgml_raw] += 1

            t = fnum(row.get("deltaG_t"))
            c = fnum(row.get("deltaG_c"))
            if t is None or c is None:
                n_missing_tc += 1
                continue

            # 14-2 제외: 클리핑 경계에 닿은 행
            g = fnum(row.get("deltaG"))
            if dgml_raw in ("<-1", ">5") or at_clip(t) or at_clip(c) or at_clip(g):
                n_clipped += 1
                continue

            dom = (row.get("WT_name") or "").strip()
            d = t - c
            kept.append((dom, d))
            by_dom[dom].append(d)
            w = fnum(row.get("deltaG_95CI"))
            if w is not None:
                ci_widths.append(w)

    ds = [d for _, d in kept]

    print("=" * 72)
    print("PREREG_202 14절 — 방법 A: 트립신 vs 키모트립신")
    print("=" * 72)
    print(f"전체 행                         {total:,}")
    print(f"dG_ML 경계 표시 '<-1'           {dgml_markers['<-1']:,}")
    print(f"dG_ML 경계 표시 '>5'            {dgml_markers['>5']:,}")
    print(f"제외: deltaG_t/c 결측           {n_missing_tc:,}")
    print(f"제외: 클리핑 경계               {n_clipped:,}")
    print(f"남은 행                         {len(ds):,}"
          f"  ({100.0 * len(ds) / total:.1f}%)")
    print(f"도메인(WT_name) 수              {len(by_dom):,}")

    print("\nmut_type 분포 (상위 10)")
    for k, v in mut_types.most_common(10):
        print(f"  {k:24s} {v:,}")

    if len(ds) < 2:
        print("\n표본 부족. 중단.")
        return

    sd_d = sd(ds)
    med_d = median(ds)
    mad_d = median([abs(x - med_d) for x in ds])
    sd_from_mad = MAD_TO_SD * mad_d

    print("\n" + "-" * 72)
    print("d = deltaG_t - deltaG_c")
    print("-" * 72)
    print(f"n            {len(ds):,}")
    print(f"평균         {sum(ds)/len(ds):+.4f}")
    print(f"중앙         {med_d:+.4f}")
    print(f"SD           {sd_d:.4f}")
    print(f"MAD          {mad_d:.4f}   (1.4826*MAD = {sd_from_mad:.4f})")
    print(f"1사분위      {quantile(ds,0.25):+.4f}")
    print(f"3사분위      {quantile(ds,0.75):+.4f}")

    print("\n" + "-" * 72)
    print("판정 (사전 등록 14-3 · 14-3-1)")
    print("-" * 72)
    print(f"{'추정량':<28}{'sigma_dG':>10}{'sigma_eps':>11}"
          f"{'분산비중':>10}")
    rows = [
        ("주추정량  SD(d)/2", sd_d / 2.0),
        ("민감도①  SD(d)/sqrt2", sd_d / math.sqrt(2.0)),
        ("민감도②  1.4826MAD/2", sd_from_mad / 2.0),
    ]
    for name, s_dg in rows:
        s_eps = 2.0 * s_dg
        frac = 100.0 * (s_eps ** 2) / EPS_VAR
        print(f"{name:<28}{s_dg:>10.4f}{s_eps:>11.4f}{frac:>9.1f}%")

    s_dg_main = sd_d / 2.0
    s_eps_main = 2.0 * s_dg_main
    frac_main = (s_eps_main ** 2) / EPS_VAR
    nonnoise = EPS_SD * math.sqrt(max(0.0, 1.0 - frac_main))
    print(f"\n주추정량 기준 비잡음 SD        {nonnoise:.4f}"
          f"   (관측 {EPS_SD})")
    if frac_main < 0.25:
        verdict = "양쪽 기준 유지 — 예비 판정이 선다"
    elif frac_main < 0.50:
        verdict = "주기준 유지 / 보조기준(25%) 철회 — 결론을 약하게 쓴다"
    elif frac_main < 1.00:
        verdict = "양쪽 철회 — eps 의 절반 이상이 측정 잡음"
    else:
        verdict = "eps 는 전부 잡음"
    print(f"판정                            {verdict}")

    # 방법 B 교차검산
    if ci_widths:
        med_ci = median(ci_widths)
        s_dg_b = med_ci / CI_TO_SD
        print("\n" + "-" * 72)
        print("방법 B 교차검산 (deltaG_95CI, 같은 제외 적용)")
        print("-" * 72)
        print(f"CI 폭 중앙                     {med_ci:.4f}")
        print(f"sigma_dG (B)                   {s_dg_b:.4f}")
        print(f"sigma_dG (A, 주추정량)         {s_dg_main:.4f}")
        if s_dg_b > 0:
            print(f"A/B 배수                       {s_dg_main/s_dg_b:.2f}"
                  f"   (3절: 2배 이상이면 큰 쪽을 쓰고 배수를 싣는다)")

    # 도메인별 (점검표 32번)
    print("\n" + "-" * 72)
    print(f"도메인별 sigma_dG = SD(d)/2   (n >= {MIN_N_DOMAIN} 인 도메인만)")
    print("-" * 72)
    per = []
    for dom, xs in by_dom.items():
        if len(xs) >= MIN_N_DOMAIN:
            s = sd(xs)
            if s is not None:
                per.append((dom, len(xs), s / 2.0))
    if per:
        vals = [v for _, _, v in per]
        print(f"도메인 수                      {len(per):,}")
        print(f"최소 / 1사분위 / 중앙 / 3사분위 / 최대")
        print(f"  {min(vals):.4f} / {quantile(vals,0.25):.4f} /"
              f" {median(vals):.4f} / {quantile(vals,0.75):.4f} /"
              f" {max(vals):.4f}")
        iqr = quantile(vals, 0.75) - quantile(vals, 0.25)
        print(f"IQR                            {iqr:.4f}")
        print(f"IQR > 중앙값 인가              "
              f"{'예 — 전역 sigma 하나로 판정 불가 (14-5)' if iqr > median(vals) else '아니오'}")
        worst = sorted(per, key=lambda r: -r[2])[:5]
        print("\nsigma 가 큰 도메인 5개")
        for dom, n, s in worst:
            print(f"  {dom:34s} n={n:6,}  sigma_dG={s:.4f}")
    else:
        print("해당 도메인 없음")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
