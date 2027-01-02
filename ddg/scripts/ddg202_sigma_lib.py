"""202 17-8 — 라이브러리 간 중복 측정으로 sigma 재추정.

등록: ddg/PREREG_202.md 17-8 (계산 전 등록 완료).
17-3 의 d_t (트립신 rep1/rep2) 는 자료에 반복 열이 없어 쓸 수 없었다 (17-7-1).

추정량: d_lib = deltaG(lib A) - deltaG(lib B), 같은 name.
        sigma_dG = SD(d_lib) / sqrt(2)
        sigma_eps = 2 * sigma_dG          (11-1 정정 공식)
        비중 = sigma_eps^2 / 0.3576       (eps 관측분산, 16-1)

표준 라이브러리만 쓴다.
"""
import csv, math, os, sys, zipfile, io
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "ddg", "data")

ZIP = os.environ.get("DDG202_K50ZIP",
                     os.path.expanduser("~/Downloads/zenodo_tsuboyama/K50_dG_tables.zip"))
DS23 = os.environ.get("DDG202_DS23",
                      os.path.expanduser("~/Downloads/zenodo_tsuboyama/extracted/"
                                         "Tsuboyama2023_Dataset2_Dataset3_20230416.csv"))
EPS_VAR = 0.3576          # 16-1 의 eps 관측분산 (SD 0.5977^2)
LIBS = [1, 2, 3, 4]


def sd(xs):
    n = len(xs)
    m = sum(xs) / n
    return m, math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))


def mad_sd(xs):
    s = sorted(xs)
    med = s[len(s) // 2]
    dev = sorted(abs(x - med) for x in xs)
    return 1.4826 * dev[len(dev) // 2]


def pct(xs, p):
    s = sorted(xs)
    return s[min(len(s) - 1, int(p * len(s)))]


# ---- 1. 201 의 50 도메인 -> WT_name 집합 -------------------------------
def domain_set():
    pdbs = set()
    with open(os.path.join(DATA, "ddg201_feat.tsv")) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            pdbs.add(row["DMS_id"].rsplit("_", 1)[1])
    return pdbs, {p + ".pdb" for p in pdbs}


# ---- 2. lib CSV 에서 name -> deltaG ------------------------------------
def read_lib(zf, lib, want=None):
    """want 가 주어지면 그 name 만 담는다."""
    out = {}
    with zf.open(f"K50_dG_tables/Lib{lib}_K50dG.csv") as fh:
        r = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""))
        head = next(r)
        i_name, i_dg = head.index("name"), head.index("deltaG")
        for row in r:
            nm = row[i_name]
            if want is not None and nm not in want:
                continue
            v = row[i_dg]
            if not v or v in ("NA", "nan", "NaN"):
                continue
            try:
                out[nm] = float(v)
            except ValueError:
                continue
    return out


def main():
    print("=== 202 17-8 — 라이브러리 간 중복 측정 ===\n")
    pdbs, wt_want = domain_set()
    print(f"201 의 도메인: {len(pdbs)}개")

    zf = zipfile.ZipFile(ZIP)

    # 이름 목록 (겹침 찾기용)
    names = {}
    for L in LIBS:
        with zf.open(f"K50_dG_tables/Lib{L}_K50dG.csv") as fh:
            r = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""))
            i_name = next(r).index("name")
            s = set()
            for row in r:
                s.add(row[i_name])
            names[L] = s
        print(f"  Lib{L}: {len(s):,} 서열")

    multi = set()
    for a in LIBS:
        for b in LIBS:
            if a < b:
                multi |= (names[a] & names[b])
    print(f"\n두 개 이상 라이브러리에 나오는 서열: {len(multi):,}개")

    dg = {L: read_lib(zf, L, multi) for L in LIBS}

    # name -> WT_name (50 도메인 제한용). 겹치는 서열만 담는다.
    name2wt = {}
    allnames_wt = defaultdict(int)
    with open(DS23, newline="") as f:
        r = csv.reader(f)
        head = next(r)
        i_name, i_wt = head.index("name"), head.index("WT_name")
        for row in r:
            w = row[i_wt]
            allnames_wt[w] += 1
            if row[i_name] in multi:
                name2wt[row[i_name]] = w
    print(f"WT_name 을 찾은 겹침 서열: {len(name2wt):,}개 "
          f"(전체 WT_name 종류 {len(allnames_wt):,})")
    hit = wt_want & set(allnames_wt)
    print(f"50 도메인 중 Dataset2_3 에서 확인된 것: {len(hit)}/{len(wt_want)}")

    # ---- 3. 쌍 만들기 -------------------------------------------------
    rows = []          # (name, wt, dgA, dgB, libA, libB)
    for a in LIBS:
        for b in LIBS:
            if a >= b:
                continue
            for nm in (names[a] & names[b]):
                if nm in dg[a] and nm in dg[b]:
                    rows.append((nm, name2wt.get(nm), dg[a][nm], dg[b][nm], a, b))
    print(f"\nΔG 가 양쪽에 다 있는 쌍: {len(rows):,}")

    def boundary(v):
        return v <= -1.0 + 1e-9 or v >= 5.0 - 1e-9

    kept = [r for r in rows if not boundary(r[2]) and not boundary(r[3])]
    print(f"클리핑 경계(≤-1 또는 ≥5) 제외 후: {len(kept):,} "
          f"({len(rows)-len(kept):,} 제외, {100*(len(rows)-len(kept))/len(rows):.1f}%)")

    def report(tag, sub):
        if len(sub) < 30:
            print(f"\n[{tag}] n={len(sub)} — 너무 적어 보고하지 않는다")
            return None
        d = [r[2] - r[3] for r in sub]
        m, s = sd(d)
        ms = mad_sd(d)
        print(f"\n[{tag}] n={len(sub):,}")
        print(f"  d 평균 {m:+.4f}   SD {s:.4f}   1.4826·MAD {ms:.4f}")
        for nm, v in (("SD", s), ("1.4826·MAD", ms)):
            sdg = v / math.sqrt(2)
            seps = 2 * sdg
            print(f"  {nm:12s} -> sigma_dG {sdg:.4f}  sigma_eps {seps:.4f}  "
                  f"비중 {100*seps**2/EPS_VAR:5.1f}%")
        return s

    report("전체", kept)
    sub50 = [r for r in kept if r[1] in wt_want]
    report("50 도메인 제한 (주값)", sub50)

    # 쌍별
    print("\n라이브러리 쌍별 (전체):")
    for a in LIBS:
        for b in LIBS:
            if a >= b:
                continue
            s2 = [r for r in kept if r[4] == a and r[5] == b]
            if len(s2) >= 30:
                d = [r[2] - r[3] for r in s2]
                m, s = sd(d)
                print(f"  lib{a}-lib{b}: n={len(s2):6,}  평균 {m:+.4f}  SD {s:.4f}"
                      f"  -> 비중 {100*(2*s/math.sqrt(2))**2/EPS_VAR:5.1f}%")

    # ---- 4. 등록한 한계 점검: 겹침 서열이 대표 표본인가 ----------------
    print("\n=== 17-8 한계 점검: 겹침 서열의 ΔG 분포 대 전체 ===")
    ov = [r[2] for r in kept]
    m1, s1 = sd(ov)
    print(f"  겹침 서열 (lib A 쪽 값): n={len(ov):,}  평균 {m1:+.4f}  SD {s1:.4f}"
          f"  5%={pct(ov,.05):+.3f}  50%={pct(ov,.5):+.3f}  95%={pct(ov,.95):+.3f}")
    allv = []
    for L in LIBS:
        with zf.open(f"K50_dG_tables/Lib{L}_K50dG.csv") as fh:
            r = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", newline=""))
            head = next(r)
            i_dg = head.index("deltaG")
            for row in r:
                v = row[i_dg]
                if v and v not in ("NA", "nan", "NaN"):
                    try:
                        x = float(v)
                    except ValueError:
                        continue
                    if not boundary(x):
                        allv.append(x)
    m2, s2 = sd(allv)
    print(f"  전체            n={len(allv):,}  평균 {m2:+.4f}  SD {s2:.4f}"
          f"  5%={pct(allv,.05):+.3f}  50%={pct(allv,.5):+.3f}  95%={pct(allv,.95):+.3f}")


if __name__ == "__main__":
    main()
