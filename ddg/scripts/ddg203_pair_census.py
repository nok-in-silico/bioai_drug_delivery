#!/usr/bin/env python3
"""203 착수 전 자료 조사 — 원저자의 '전수 자리쌍' 자료가 얼마나 있는가.

**사전 등록이 아니다.** 203 을 등록하기 전에 점검표 31번
("자료가 있다고 쓴 것을 쓰기 전에 열어 본다")을 적용한 것이다.

세는 것:
  1. `pair_name` 이 붙은 행 = 20x20 전수 분석 대상
  2. 자리쌍 수와 자리쌍당 조합 수 (400 이 안 차는 쌍이 얼마나 되는가)
  3. **201 의 50 도메인과 겹치는 자리쌍 수** — 203 의 성립 여부가 여기 달렸다

사용법:
  python3 ddg203_pair_census.py <Dataset2_Dataset3.csv> <feat.tsv> <mapping.tsv>
"""
import csv
import sys
from collections import Counter


def load_50(feat, mapping):
    ids = set()
    with open(feat) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i = h.index("DMS_id")
        for line in fh:
            ids.add(line.split("\t")[i])
    want = {}
    with open(mapping) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        a, b = h.index("DMS_id"), h.index("pdb")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[a] in ids:
                want[p[b].strip() + ".pdb"] = p[a]
    return want


def spread(label, counts):
    c = sorted(counts)
    if not c:
        print(f"  {label}: 없음")
        return
    print(f"  {label}: n={len(c)}  최소 {c[0]} · 1Q {c[len(c)//4]} · "
          f"중앙 {c[len(c)//2]} · 3Q {c[3*len(c)//4]} · 최대 {c[-1]}")
    for thr in (400, 300, 200, 100):
        print(f"      >= {thr} 조합: {sum(1 for v in c if v >= thr)}")


def main(csv_path, feat, mapping):
    want = load_50(feat, mapping)
    print(f"201 의 도메인 {len(want)} 개를 WT_name 으로 매핑")

    per = Counter()
    doms = set()
    n_pair_rows = 0
    with open(csv_path, newline="") as fh:
        for row in csv.DictReader(fh):
            pn = (row.get("pair_name") or "").strip()
            if not pn:
                continue
            n_pair_rows += 1
            w = (row.get("WT_name") or "").strip()
            per[(w, pn)] += 1
            doms.add(w)

    print(f"\npair_name 이 붙은 행      {n_pair_rows:,}   (논문: 210,118)")
    print(f"고유 자리쌍               {len(per):,}   (논문: 559)")
    print(f"걸친 도메인               {len(doms):,}   (논문: 190)")

    print("\n전체 559 자리쌍")
    spread("조합 수", per.values())

    inter = doms & set(want)
    mine = [k for k in per if k[0] in want]
    print(f"\n201 의 50 도메인과 겹치는 도메인  {len(inter)} / {len(want)}")
    print(f"그 도메인 안의 자리쌍              {len(mine)} / {len(per)}")
    print("\n201 의 50 도메인 안 자리쌍")
    spread("조합 수", [per[k] for k in mine])

    tot = sum(per[k] for k in mine)
    print(f"\n203 의 표적 후보 크기  약 {tot:,} 개 커플링"
          f"  (201 의 eps 는 26,359)")

    bydom = Counter(k[0] for k in mine)
    v = sorted(bydom.values())
    if v:
        print(f"도메인당 자리쌍  최소 {v[0]} · 중앙 {v[len(v)//2]} · 최대 {v[-1]}")
        print(f"자리쌍이 없는 도메인  {len(want) - len(bydom)}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
