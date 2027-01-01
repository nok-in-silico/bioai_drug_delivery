#!/usr/bin/env python3
"""PREREG_202 14절 보조 — d 의 분산을 도메인 간 치우침과 도메인 안 흩어짐으로 가른다.

**사후 분석이다.** 사전 등록(14-1)은 주추정량을 SD(d)/2 로만 적었고
전역이냐 도메인 안이냐를 적지 않았다. 이 스크립트는 그 빈칸을 드러내려고
쓴 것이고, 결과는 ddg202_sigma.py 의 등록된 숫자를 대체하지 않는다.

왜 가르는가:
  eps = ΔG_d − ΔG_1 − ΔG_2 + ΔG_WT  의 계수 합은 (+1−1−1+1) = 0 이다.
  따라서 네 측정에 **공통으로** 실린 치우침은 eps 에서 정확히 상쇄된다.
  트립신/키모트립신의 도메인 수준 평균 차이가 그런 치우침이다.
  eps 에 남는 것은 **변이마다 따로 흔들리는 성분**뿐이다.

  → 이 논리는 잡음 추정치를 줄이므로 **예비 판정에 유리한 방향**이다.
    그래서 등록값을 바꾸지 않고 따로 싣는다.

사용법:
  python3 ddg202_sigma_within.py <Dataset2_Dataset3.csv> [feat.tsv mapping.tsv]

feat.tsv 와 mapping.tsv 를 주면 **201 의 50 도메인으로 좁혀** 같은 계산을
한 번 더 낸다 (202 15-8 1번: 모집단 불일치 해소).
"""
import csv
import math
import re
import sys
from collections import defaultdict

EPS_VAR = 0.3576
EPS_SD = 0.598
CLIP_LO, CLIP_HI = -1.0, 5.0
CLIP_TOL = 1e-6
MIN_N_DOMAIN = 100

SINGLE = re.compile(r"^[A-Z]\d+[A-Z]$")
MULTI = re.compile(r"^[A-Z]\d+[A-Z](?:[:,][A-Z]\d+[A-Z])+$")


def fnum(s):
    if s is None:
        return None
    s = s.strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def at_clip(v):
    return v is not None and (v <= CLIP_LO + CLIP_TOL or v >= CLIP_HI - CLIP_TOL)


def quantile(xs, q):
    ys = sorted(xs)
    if not ys:
        return None
    if len(ys) == 1:
        return ys[0]
    pos = q * (len(ys) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(ys) - 1)
    return ys[lo] + (ys[hi] - ys[lo]) * (pos - lo)


def median(xs):
    return quantile(xs, 0.5)


def report(label, by_dom):
    """by_dom: dict 도메인 -> [d ...]"""
    allv = [x for xs in by_dom.values() for x in xs]
    n = len(allv)
    if n < 2:
        print(f"\n[{label}] 표본 부족 (n={n})")
        return
    gmean = sum(allv) / n
    total_var = sum((x - gmean) ** 2 for x in allv) / (n - 1)

    # 도메인 안 흩어짐 (합동)
    ss, df = 0.0, 0
    dom_means, per_sigma = [], []
    for dom, xs in by_dom.items():
        if len(xs) < 2:
            continue
        m = sum(xs) / len(xs)
        dom_means.append((dom, len(xs), m))
        s2 = sum((x - m) ** 2 for x in xs) / (len(xs) - 1)
        ss += s2 * (len(xs) - 1)
        df += len(xs) - 1
        if len(xs) >= MIN_N_DOMAIN:
            per_sigma.append(math.sqrt(s2) / 2.0)
    within_var = ss / df if df else float("nan")

    # 도메인 간 평균 치우침의 흩어짐
    ms = [m for _, _, m in dom_means]
    between_sd = None
    if len(ms) > 1:
        mm = sum(ms) / len(ms)
        between_sd = math.sqrt(sum((x - mm) ** 2 for x in ms) / (len(ms) - 1))

    sd_total = math.sqrt(total_var)
    sd_within = math.sqrt(within_var)

    print("\n" + "=" * 72)
    print(f"[{label}]  n = {n:,}  도메인 {len(by_dom):,}")
    print("=" * 72)
    print(f"d 전역 평균 (프로테아제 계통 치우침)   {gmean:+.4f}")
    print(f"d 전역 SD                              {sd_total:.4f}")
    print(f"d 도메인 안 SD (합동)                  {sd_within:.4f}")
    if between_sd is not None:
        print(f"도메인별 평균 치우침의 SD              {between_sd:.4f}")
    frac_between = 1.0 - (within_var / total_var) if total_var else 0.0
    print(f"전역 분산 중 도메인 간 성분            {100*frac_between:.1f}%")

    print(f"\n{'기준':<34}{'sigma_dG':>10}{'sigma_eps':>11}{'분산비중':>10}")
    for name, s_d in (("전역 SD(d)/2  (등록된 주추정량)", sd_total / 2.0),
                      ("도메인 안 SD(d)/2  (사후)", sd_within / 2.0)):
        s_eps = 2.0 * s_d
        frac = (s_eps ** 2) / EPS_VAR
        nn = EPS_SD * math.sqrt(max(0.0, 1.0 - frac))
        print(f"{name:<34}{s_d:>10.4f}{s_eps:>11.4f}{100*frac:>9.1f}%"
              f"   비잡음SD={nn:.4f}")

    if per_sigma:
        print(f"\n도메인별 sigma_dG (도메인 안, n>={MIN_N_DOMAIN}, "
              f"{len(per_sigma)} 개)")
        print(f"  최소 {min(per_sigma):.4f} / 1Q {quantile(per_sigma,0.25):.4f}"
              f" / 중앙 {median(per_sigma):.4f} /"
              f" 3Q {quantile(per_sigma,0.75):.4f} / 최대 {max(per_sigma):.4f}")
        s_eps_med = 2.0 * median(per_sigma)
        print(f"  중앙값으로 본 분산 비중  "
              f"{100*(s_eps_med**2)/EPS_VAR:.1f}%")


def load_50(feat, mapping):
    """feat.tsv 의 DMS_id 50개 -> mapping.tsv 로 PDB -> Tsuboyama WT_name."""
    ids = set()
    with open(feat) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i = h.index("DMS_id")
        for line in fh:
            ids.add(line.split("\t")[i])
    want = set()
    with open(mapping) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i_id, i_pdb = h.index("DMS_id"), h.index("pdb")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[i_id] in ids:
                want.add(p[i_pdb].strip() + ".pdb")
    print(f"201 의 도메인 {len(ids)} 개 -> WT_name {len(want)} 개로 매핑")
    return want


def main(path, feat=None, mapping=None):
    want = load_50(feat, mapping) if feat else None
    by_50 = defaultdict(list)
    n_hit = n_miss = 0
    by_all = defaultdict(list)
    by_sub = defaultdict(list)
    n_sub = n_other = 0

    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            t = fnum(row.get("deltaG_t"))
            c = fnum(row.get("deltaG_c"))
            if t is None or c is None:
                continue
            dgml_raw = (row.get("dG_ML") or "").strip()
            g = fnum(row.get("deltaG"))
            if dgml_raw in ("<-1", ">5") or at_clip(t) or at_clip(c) or at_clip(g):
                continue
            dom = (row.get("WT_name") or "").strip()
            mt = (row.get("mut_type") or "").strip()
            d = t - c
            by_all[dom].append(d)
            if want is not None:
                if dom in want:
                    n_hit += 1
                    if SINGLE.match(mt) or MULTI.match(mt):
                        by_50[dom].append(d)
                else:
                    n_miss += 1
            if SINGLE.match(mt) or MULTI.match(mt):
                by_sub[dom].append(d)
                n_sub += 1
            else:
                n_other += 1

    print("치환형(단일·다중) 행", f"{n_sub:,}", " / 그 외(wt·ins·del)",
          f"{n_other:,}")
    report("전체 (치환 + 삽입/결손/야생형)", by_all)
    report("치환형만 — 201 과 같은 종류", by_sub)
    if want is not None:
        tot = n_hit + n_miss
        print(f"\n201 의 50 도메인에 들어간 행 {n_hit:,} / {tot:,}"
              f" ({100.0*n_hit/tot:.1f}%)")
        report("201 의 50 도메인 · 치환형만", by_50)


if __name__ == "__main__":
    if len(sys.argv) == 2:
        main(sys.argv[1])
    elif len(sys.argv) == 4:
        main(sys.argv[1], sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
