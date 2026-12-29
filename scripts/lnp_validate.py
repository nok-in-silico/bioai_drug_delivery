"""lnp_validate.py — LIFT 로 학습해 **외부 자료**에서 시험한다.

실행:
  python3 lnp_validate.py <파일> <SMILES열> <라벨열> [low] [학습라이브러리]

  <파일>      .csv 또는 .xlsx
  [low]       낮을수록 좋은 지표일 때 넣는다 (독성, 용혈률 등)
  [학습라이브러리]  기본값 "Wh HeLa"

예시:
  python3 lnp_validate.py ext.csv smiles potency
  python3 lnp_validate.py tox.csv SMILES IC50 low

판정 기준
  섞기 대조보다 세 시드 **전부** 높고 평균 차이가 +0.05 이상일 때만 '성립'.
  겹치는 SMILES 수를 반드시 출력한다. 겹침이 많으면 전이가 아니라 조회다.

대응 단계: 69·74·82단계의 외부 검증 틀
"""
import sys, warnings, time
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from rdkit import Chem

from lnp_data import desc, FNAMES, load_lift

def canon(s):
    m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
    return Chem.MolToSmiles(m) if m else None

def enrichment(y_true, pred, frac=0.2):
    """상위 20% 안에 진짜 상위 20%가 몇 배로 들어오는지. 1.0 이면 무작위."""
    k = max(1, int(round(frac * len(y_true))))
    top = set(np.argsort(-np.asarray(y_true))[:k])
    sel = np.argsort(-np.asarray(pred))[:k]
    return (len([i for i in sel if i in top]) / k) / frac

def run(path, smi_col, lab_col, hi_is_good=True, train_lib="Wh HeLa", seeds=(0, 1, 2)):
    t0 = time.time()
    ext = pd.read_excel(path) if path.endswith((".xlsx", ".xls")) else pd.read_csv(path)
    ext = ext.dropna(subset=[smi_col, lab_col]).reset_index(drop=True)

    L = load_lift()
    tr = L[L["lib"] == train_lib].dropna(subset=["Smiles", "Normalized_Label"])
    if len(tr) < 50:
        raise SystemExit(f"학습 라이브러리 '{train_lib}' 행이 부족합니다 ({len(tr)}행)")

    Xtr = np.vstack([desc(s) for s in tr["Smiles"]])
    ytr = pd.Series(tr["Normalized_Label"].astype(float).values).rank(pct=True).values

    Xte = np.vstack([desc(s) for s in ext[smi_col]])
    keep = np.isfinite(Xte).all(axis=1)
    ext, Xte = ext[keep].reset_index(drop=True), Xte[keep]
    yte = ext[lab_col].astype(float).values
    if not hi_is_good:
        yte = -yte
    yte = pd.Series(yte).rank(pct=True).values

    ov = len({canon(s) for s in ext[smi_col]} & {canon(s) for s in tr["Smiles"]} - {None})
    print(f"학습 {train_lib} {len(tr)}행 | 외부 {len(ext)}행 "
          f"| 겹치는 분자 {ov}개 | 라벨 고유값 {ext[lab_col].nunique()}")
    if ov > 0.1 * len(ext):
        print("  ** 경고: 겹침이 10%를 넘습니다. 전이가 아니라 조회일 수 있습니다 **")

    good = np.isfinite(Xtr).all(axis=1)
    Xtr, ytr = Xtr[good], ytr[good]
    var = Xtr.std(axis=0) > 1e-9
    sets = {"기술자 24개": np.arange(len(FNAMES))[var],
            "구조 6개": [FNAMES.index(c) for c in
                         ("LogP", "TPSA", "HeteroN", "Rings", "Branch", "RotB")]}

    print(f"\n{'특징집합':<14s} {'진짜':>8s} {'섞기':>8s} {'차이':>8s} {'농축도':>7s}  판정")
    for nm, cols in sets.items():
        r, sh, en = [], [], []
        sc = StandardScaler().fit(Xtr[:, cols])
        A, B = sc.transform(Xtr[:, cols]), sc.transform(Xte[:, cols])
        for s in seeds:
            p = Ridge(alpha=10.0, random_state=None).fit(A, ytr).predict(B)
            r.append(spearmanr(yte, p)[0]); en.append(enrichment(yte, p))
            ys = np.random.RandomState(100 + s).permutation(ytr)
            sh.append(spearmanr(yte, Ridge(alpha=10.0).fit(A, ys).predict(B))[0])
        d = [a - b for a, b in zip(r, sh)]
        ok = all(x > 0 for x in d) and np.mean(d) >= 0.05
        print(f"{nm:<14s} {np.mean(r):>+8.3f} {np.mean(sh):>+8.3f} {np.mean(d):>+8.3f} "
              f"{np.mean(en):>7.2f}  {'성립' if ok else '기각'}")
    print(f"({time.time() - t0:.0f}초)")

if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(__doc__); raise SystemExit(1)
    run(sys.argv[1], sys.argv[2], sys.argv[3],
        hi_is_good=(len(sys.argv) < 5 or sys.argv[4] != "low"),
        train_lib=(sys.argv[5] if len(sys.argv) > 5 else "Wh HeLa"))
