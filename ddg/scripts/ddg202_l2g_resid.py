#!/usr/bin/env python3
"""PREREG_202 14-3-1 — L2G 잔차의 **실측 SD** 로 보조 철회선을 다시 계산한다.

14-3-1 에 등록한 대로 **한 번만** 돌린다.
등록 당시에는 201 12-2 의 MAE 0.4116 밖에 없어서 정규 가정으로
SD ≈ 0.516 을 환산해 썼다. 번들의 `ddg201_feat.tsv` 가 도착했으므로
가정을 없애고 직접 잰다.

분할·적합은 `ddg201_ladder.py` 와 **글자 그대로 같게** 맞춘다:
  도메인 정렬 -> random.Random(0).shuffle -> folds = order[i::5]
  L2G: eps_hat = a + b * ssum (훈련 도메인 전체로 1차 최소제곱)

검산: 재현된 MAE 가 201 12-2 의 0.4116 과 맞는지 먼저 본다.
      안 맞으면 분할이 달라진 것이므로 멈춘다.

사용법:
  python3 ddg202_l2g_resid.py <ddg201_feat.tsv>
"""
import math
import random
import statistics as st
import sys
from collections import defaultdict

SEED = 0
NFOLD = 5
EPS_SD_201 = 0.598       # 201 11-1
MAE_201 = 0.4116         # 201 12-2 L2G


def fit_line(xs, ys):
    n = len(xs)
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    return a, b


def main(path):
    data = defaultdict(list)           # DMS_id -> [(ssum, eps)]
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_id = header.index("DMS_id")
        i_ss = header.index("ssum")
        i_ep = header.index("eps")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            data[p[i_id]].append((float(p[i_ss]), float(p[i_ep])))

    doms = sorted(data)
    allpairs = [t for d in doms for t in data[d]]
    eps_all = [e for _, e in allpairs]

    print("=" * 70)
    print("자료 검산 (201 과 맞는지)")
    print("=" * 70)
    print(f"쌍 수        {len(allpairs):,}      (201 11-1: 26,359)")
    print(f"도메인 수    {len(doms)}          (201 11-1: 50)")
    print(f"eps 평균     {st.fmean(eps_all):+.4f}   (201 11-1: +0.444)")
    print(f"eps SD       {st.stdev(eps_all):.4f}    (201 11-1: 0.598)")
    print(f"eps 중앙     {st.median(eps_all):+.4f}   (201 11-1: +0.363)")

    rnd = random.Random(SEED)
    order = doms[:]
    rnd.shuffle(order)
    folds = [order[i::NFOLD] for i in range(NFOLD)]

    resid = []
    for fi in range(NFOLD):
        test = set(folds[fi])
        tr = [t for d in doms if d not in test for t in data[d]]
        a, b = fit_line([t[0] for t in tr], [t[1] for t in tr])
        for d in folds[fi]:
            for ssum, eps in data[d]:
                resid.append(eps - (a + b * ssum))

    mae = st.fmean(abs(r) for r in resid)
    sd = st.stdev(resid)
    mean = st.fmean(resid)

    print("\n" + "=" * 70)
    print("L2G 교차검증 잔차 (겹 밖 예측)")
    print("=" * 70)
    print(f"n            {len(resid):,}")
    print(f"평균         {mean:+.4f}")
    print(f"MAE          {mae:.4f}      (201 12-2: {MAE_201})")
    print(f"**SD**       {sd:.4f}")
    print(f"MAE/SD       {mae/sd:.4f}      (정규라면 0.7979)")

    ok = abs(mae - MAE_201) < 0.002
    print(f"\nMAE 재현     {'맞음' if ok else '★ 안 맞음 — 분할이 다르다. 멈춘다'}")
    if not ok:
        return

    print("\n" + "=" * 70)
    print("보조 철회선 재계산 (14-3-1)")
    print("=" * 70)
    assumed = MAE_201 / math.sqrt(2 / math.pi)
    f_assumed = 1 - (assumed / EPS_SD_201) ** 2
    f_meas = 1 - (sd / EPS_SD_201) ** 2
    print(f"등록 당시 환산 SD (정규 가정)   {assumed:.4f} -> 보조선 {100*f_assumed:.1f}%")
    print(f"**실측 SD**                     {sd:.4f} -> 보조선 {100*f_meas:.1f}%")
    print(f"\n환산이 실측보다 {'작았다' if assumed < sd else '컸다'}"
          f" (차 {abs(assumed-sd):+.4f})")

    print("\n15절 결과를 이 보조선으로 다시 읽으면:")
    for name, frac in (("전역 (등록된 주추정량)", 0.553),
                       ("도메인 안 (사후)", 0.284),
                       ("도메인별 중앙값 (사후)", 0.236)):
        v = "철회" if frac >= f_meas else "유지"
        print(f"  {name:<26} {100*frac:5.1f}%  -> 보조기준 {v}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
