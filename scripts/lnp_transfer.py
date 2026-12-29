"""lnp_transfer.py — 라이브러리를 건너뛰는 전이와 학습원 합치기.

핵심 도구
  build_pool(df)                  : 라이브러리별 머리 효과를 모아 (논문, 머리, y) 표로
  transfer(pool, X, src, tgt)     : 학습원 -> 시험 대상 전이. 공유 머리는 제외
  residualize(y, index, mode)     : 머리 번호 효과 제거. "b24" / "b96" / "trend"
  select_sources(pool, meta, kind): 학습원 선별. "nhead" / "quality"

반드시 지킬 것
  - 학습원과 시험 대상이 **분자를 공유하는지** 정규화 SMILES 로 확인한다.
    라벨 충돌("11" 대 "11")과 실제 분자 공유는 다르다.
    발견된 공유: AGILE HeLa-RAW 1,200개, Akinc-Wh HeLa 135개, BEst A549-Liver 48개(78단계)
  - 사전 등록에 "공유 머리 제외"를 적었으면 **코드에서 실제로 제외**하고 그 수를 출력한다.
    78단계에서 세기만 하고 제외하지 않아 첫 실행 수치가 전부 누수였다
  - 선별 기준은 **학습원 쪽 정보만** 쓴다(머리 종수 등). 성적으로 고르면 순환이다
  - 평가 집합(라이브러리 14개)을 보며 조합을 조정하면 거기에 과적합된다(75단계)

주요 결과(재현 대상)
  66단계: 머리 종수 학습 곡선이 160종에서 고원 (+0.101 -> +0.326)
  74단계: 번호 제거 후에도 전이가 남음. 블록24 중앙값 +0.3725, 섞기 -0.0421
  80·81단계: 머리 40종 이상만 합치면 +0.2563 으로 Wh HeLa 단독(+0.1798)을 이김
"""
import warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from rdkit import Chem

from lnp_data import desc, addfit, FNAMES, load_lift
from lnp_heads import head_effects, head_features

def canon(s):
    m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
    return Chem.MolToSmiles(m) if m else None

def molecule_overlap(df, a, b):
    """두 라이브러리가 공유하는 **실제 분자** 수. 라벨 충돌과 구분하기 위함."""
    sa = {canon(s) for s in df[df["lib"] == a]["Smiles"].dropna()}
    sb = {canon(s) for s in df[df["lib"] == b]["Smiles"].dropna()}
    return len({x for x in sa & sb if x})

def build_pool(df, how="estimated"):
    """라이브러리별 머리 효과와 특징을 모은다. (pool, X, meta) 를 돌려준다."""
    rows, feats, meta = [], {}, {}
    for lib in sorted(df["lib"].unique()):
        y, sub = head_effects(df, lib)
        if y is None:
            continue
        X, nz = head_features(sub, list(y.index), how)
        if len(X) < 10:
            continue
        y = y.loc[X.index]
        meta[lib] = {"nhead": len(y), "nzero": nz}
        for h, v in y.items():
            key = f"{lib}||{h}"
            rows.append({"lib": lib, "head": h, "key": key, "y": v})
            feats[key] = X.loc[h].values
    pool = pd.DataFrame(rows)
    Xall = pd.DataFrame(feats, index=list(X.columns)).T
    return pool, Xall, meta

def residualize(y, index, mode="b24"):
    """머리 번호 효과를 뺀 잔차. index 는 머리 번호 배열.

    번호는 플레이트 순서의 대리 지표일 수 있으나, 화학과 얽혀 있어
    과잉 보정이 된다(Wh HeLa 에서 방향족 고리와 번호의 상관 +0.70, 73단계).
    """
    v = np.asarray(y, float).copy()
    ix = np.asarray(index, float)
    if mode == "trend":
        rk = rankdata(ix)
        A = np.c_[np.ones(len(rk)), rk, rk ** 2]
        return v - A @ np.linalg.lstsq(A, v, rcond=None)[0]
    bs = 24 if mode == "b24" else 96
    blk = np.argsort(np.argsort(ix)) // bs
    for b in np.unique(blk):
        m = blk == b
        if m.sum() > 1:
            v[m] = v[m] - v[m].mean()
    return v

def transfer(pool, X, src_libs, tgt_lib, exclude_shared=True):
    """학습원 -> 시험 대상 전이. (스피어만, 학습 표본 수, 제외된 공유 머리 수)."""
    te = pool[pool["lib"] == tgt_lib]
    tr = pool[pool["lib"].isin([s for s in src_libs if s != tgt_lib])]
    shared = len(set(te["head"]) & set(tr["head"]))
    if exclude_shared:
        tr = tr[~tr["head"].isin(set(te["head"]))]
    if len(tr) < 20 or tr["y"].std() == 0:
        return np.nan, len(tr), shared
    cols = list(X.columns)
    Z = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0)
    sc = StandardScaler().fit(Z.loc[tr["key"], cols])
    m = Ridge(alpha=10.0).fit(sc.transform(Z.loc[tr["key"], cols]), tr["y"].values)
    p = m.predict(sc.transform(Z.loc[te["key"], cols]))
    if np.std(p) == 0:
        return np.nan, len(tr), shared
    return spearmanr(te["y"].values, p)[0], len(tr), shared

def select_sources(meta, kind="nhead", threshold=40, quality=None):
    """학습원 선별. 시험 대상의 표적값은 쓰지 않는다.

    kind="nhead"   : 머리 종수가 threshold 이상인 라이브러리
    kind="quality" : 자체 군집 LOO 가 threshold 이상 (quality 사전 필요)
    """
    if kind == "nhead":
        return [k for k, v in meta.items() if v["nhead"] >= threshold]
    if kind == "quality":
        q = quality or {}
        return [k for k, v in q.items() if np.isfinite(v) and v >= threshold]
    raise ValueError("kind 는 nhead / quality")

if __name__ == "__main__":
    L = load_lift()
    pool, X, meta = build_pool(L)
    print(f"학습 풀: {len(pool)}개 (라이브러리, 머리) 쌍, 라이브러리 {pool['lib'].nunique()}개\n")
    print("=== 분자 수준 공유 (라벨 충돌과 구분) ===")
    libs = sorted(meta)
    for i, a in enumerate(libs):
        for b in libs[i + 1:]:
            n = molecule_overlap(L, a, b)
            if n:                
                print(f"  {a} — {b}: {n}개")
    sel40 = select_sources(meta, "nhead", 40)
    print(f"\n=== 머리 40종 이상 선별: {sorted(sel40)} ===")
    print(f"{'시험 대상':<13s} {'전부합치기':>10s} {'선별40':>9s} {'WhHeLa단독':>11s} {'공유':>5s}")
    rows = []
    for t in libs:
        a, _, sh = transfer(pool, X, libs, t)
        b, _, _ = transfer(pool, X, sel40, t)
        c, _, _ = transfer(pool, X, ["Wh HeLa"], t) if t != "Wh HeLa" else (np.nan, 0, 0)
        rows.append((a, b, c))
        f = lambda v: f"{v:>+10.4f}" if np.isfinite(v) else f"{'-':>10s}"
        print(f"{t:<13s} {f(a)} {f(b)[:9]:>9s} {f(c)[:11]:>11s} {sh:>5d}")
    A, B, C = (np.nanmedian([r[i] for r in rows]) for i in range(3))
    print(f"{'중앙값':<13s} {A:>+10.4f} {B:>+9.4f} {C:>+11.4f}")
