#!/usr/bin/env python3
"""
extract_s14.py — Hamilton et al. (Adv Mater 2026) 보충 그림 S14 의 히트맵 32장에서
색을 역산해 수치를 복원한다.

  입력  : 논문 보충자료 PDF (저작권 때문에 저장소에 포함하지 않음)
  출력  : hamilton_s14_extracted.csv  (strain, organ, cell, head, tail, lipid, value)

  사용법: python3 extract_s14.py <보충자료.pdf> [출력.csv]

필요 도구: poppler-utils(pdftoppm), pillow, numpy
주의: 패널 좌표는 600 dpi 렌더(5100x6600)에 맞춰 고정돼 있다. 다른 해상도로
      렌더하면 좌표를 다시 잡아야 한다.
"""
import sys, os, subprocess, csv
import numpy as np
from PIL import Image

DPI = 600
SI_PAGE = 27                      # 보충 그림 S14 가 있는 쪽
TAILS = ["D4", "D6.2", "D8", "D8i", "D9.2", "D18"]   # 아래→위
COLS_X = [(1031, 1813), (1851, 2633), (2671, 3453), (3489, 4271)]
ROWS_A = [(1538, 1762), (1978, 2205), (2420, 2645), (2860, 3085)]   # C57BL/6
ROWS_B = [(3892, 4117), (4332, 4559), (4774, 4999), (5215, 5439)]   # APOE-/-
CBAR   = (2300, 3000, 5560, 5600)        # 색막대 (x0, x1, y0, y1)
CBAR_TICKS_VALUES = [1.0, 2.0, 3.0]      # 흰 눈금선이 가리키는 값

CELLS = [("Lungs","Endothelial"),("Lungs","Leukocyte"),("Lungs","Epithelial"),
         ("Liver","Endothelial"),("Liver","Hepatocyte"),("Liver","Leukocyte"),
         ("Liver","Kupffer"),("Spleen","Monocyte"),("Spleen","T"),("Spleen","DC"),
         ("Spleen","B"),("Spleen","NK"),("Blood","Monocyte"),("Blood","T"),
         ("Blood","B"),("Blood","NK")]


def render(pdf, page, dpi=DPI):
    out = "_s14_page"
    subprocess.run(["pdftoppm", "-r", str(dpi), "-f", str(page), "-l", str(page),
                    "-png", pdf, out], check=True)
    for suf in ("-%02d" % page, "-%d" % page, "-%03d" % page):
        p = out + suf + ".png"
        if os.path.exists(p):
            return p
    raise SystemExit("렌더한 PNG 를 찾지 못했습니다")


def calibrate(img):
    """색막대에서 값->색 대응표와 x->값 선형 변환을 만든다."""
    a = np.asarray(img.convert("RGB"), dtype=float)
    x0, x1, y0, y1 = CBAR
    strip = a[y0:y1, x0:x1]                       # (h, w, 3)
    prof = strip.mean(axis=0)                     # (w, 3)
    redness = prof[:, 0] - prof[:, 2]
    sm = np.convolve(redness, np.ones(5) / 5, mode="same")
    dips = [i for i in range(10, len(sm) - 10)
            if sm[i] < sm[i - 8] - 3 and sm[i] < sm[i + 8] - 3]
    # 이웃한 후보를 하나로 묶는다
    ticks, run = [], [dips[0]] if dips else []
    for i in dips[1:]:
        if i - run[-1] <= 6:
            run.append(i)
        else:
            ticks.append(int(np.mean(run))); run = [i]
    if run:
        ticks.append(int(np.mean(run)))
    if len(ticks) < 3:
        raise SystemExit("색막대 눈금을 3개 찾지 못했습니다: %r" % (ticks,))
    ticks = ticks[:3]
    slope, intercept = np.polyfit(CBAR_TICKS_VALUES, np.array(ticks, float), 1)
    px = np.arange(prof.shape[0])
    vals = (px - intercept) / slope               # 각 픽셀이 뜻하는 값
    mono = np.mean(np.diff(prof[:, 0]) >= -1)     # 단조성 점검용
    print("  색막대: 눈금 x=%s · %.2f px/단위 · 값 범위 %.3f~%.3f · 단조 %.1f%%"
          % (ticks, slope, vals[0], vals[-1], mono * 100))
    return prof, vals


def nearest(prof, vals, rgb):
    d = np.abs(prof - np.asarray(rgb, float)).sum(axis=1)
    i = int(np.argmin(d))
    return vals[i], d[i]


def cell_colour(a, xs, ys, j, i):
    """칸 j(머리), i(꼬리) 의 내부에서 중앙값 색을 뽑는다."""
    x0, x1 = xs; y0, y1 = ys
    w = (x1 - x0) / 20.0; h = (y1 - y0) / 6.0
    cx0 = int(x0 + w * j + w * 0.28); cx1 = int(x0 + w * j + w * 0.72)
    cy0 = int(y0 + h * i + h * 0.28); cy1 = int(y0 + h * i + h * 0.72)
    patch = a[cy0:cy1, cx0:cx1].reshape(-1, 3)
    return np.median(patch, axis=0)


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    pdf = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else "hamilton_s14_extracted.csv"
    png = render(pdf, SI_PAGE)
    img = Image.open(png)
    print("렌더: %s %dx%d" % (png, img.width, img.height))
    prof, vals = calibrate(img)
    a = np.asarray(img.convert("RGB"), dtype=float)

    rows, dists, whites = [], [], set()
    for strain, ROWS in (("C57BL/6", ROWS_A), ("APOE-/-", ROWS_B)):
        for p, (organ, cell) in enumerate(CELLS[:16]):
            xs = COLS_X[p % 4]; ys = ROWS[p // 4]
            for j in range(20):                       # 머리 1..20
                for i in range(6):                    # 꼬리 (아래가 D4)
                    rgb = cell_colour(a, xs, ys, j, 5 - i)
                    if rgb.min() > 245:               # 흰 칸 = 결측
                        whites.add((j + 1, TAILS[i])); v, d = None, 0.0
                    else:
                        v, d = nearest(prof, vals, rgb); dists.append(d)
                    rows.append({"strain": strain, "organ": organ, "cell": cell,
                                 "head": j + 1, "tail": TAILS[i],
                                 "lipid": "%d%s" % (j + 1, TAILS[i]),
                                 "value": "" if v is None else round(float(v), 4)})
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strain","organ","cell","head","tail","lipid","value"])
        w.writeheader(); w.writerows(rows)

    d = np.array(dists)
    print("\n복원 품질")
    print("  행 %d개 · 결측 지질 %d종" % (len(rows), len(whites)))
    print("  색 일치 거리: 중앙 %.1f · 최대 %.1f · 10 이내 %.1f%%"
          % (np.median(d), d.max(), (d <= 10).mean() * 100))
    print("  결측 위치: %s" % sorted(whites))
    print("\n저장: %s" % out)
    os.remove(png)


if __name__ == "__main__":
    main()
