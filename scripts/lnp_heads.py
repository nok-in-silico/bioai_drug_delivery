"""lnp_heads.py — 머리 구조에서 머리 효과를 예측한다.

핵심 도구
  head_effects(df, lib)              : 라이브러리 안 머리 효과를 z 표준화해 돌려줌
  head_features(df, lib, idx, how)   : 머리 특징 행렬. how 는 세 가지
                                       "estimated" 기술자의 가법 분해 (66~74단계 방식)
                                       "mcs"       최대 공통 부분구조 (77단계)
                                       "true"      진짜 머리 SMILES (LNPDB·76단계)
  cluster_loo(X, y, thr=2.0)         : 군집 단위 홀드아웃 + 섞기 대조
  ablate(X, y, clusters)             : 기술자 하나씩 빼기·하나만 쓰기 (83단계)

반드시 지킬 것
  - 개체 단위 LOO 는 조회(lookup)가 된다. 반드시 군집 단위로 홀드아웃한다(67단계)
  - 절제 실험에서 군집은 **전체 특징으로 한 번 고정**하고 특징만 바꾼다.
    군집을 특징에 묶으면 기술자 1개일 때 전부 한 군집이 돼 결과가 nan 이 된다(83단계)
  - 섞기 대조는 표적을 **실제로 치환**한다. 예측값에 잡음을 더하는 것은 대조가 아니다(82단계)

대응 단계: 67·68·76·77·83단계
"""
import warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist, squareform
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from lnp_data import desc, desc_mol, addfit, mcs_head, FNAMES, load_lift

def head_effects(df, lib=None):
    """머리 효과를 라이브러리 안에서 z 표준화해 돌려준다."""
    sub = df if lib is None else df[df["lib"] == lib]
    sub = sub.dropna(subset=["Normalized_Label", "Smiles"]).copy()
    sub["val"] = sub["Normalized_Label"].astype(float)
    if sub["hd"].nunique() < 4 or sub["tl"].nunique() < 2:
        return None, None
    _, eff, _ = addfit(sub, sub["val"].values)
    if eff is None:
        return None, None
    he = eff["hd"]
    if not np.isfinite(he.std()) or he.std() == 0:
        return None, None
    return (he - he.mean()) / he.std(), sub

def head_features(sub, heads, how="estimated"):
    """머리 특징 행렬을 만든다. 돌려주는 것은 (DataFrame, 분산 0 기술자 수)."""
    if how == "estimated":
        Dm = np.vstack([desc(s) for s in sub["Smiles"]])
        cols = {}
        for k, fn in enumerate(FNAMES):
            _, eff, _ = addfit(sub, Dm[:, k])
            if eff is not None:
                cols[fn] = eff["hd"]
        X = pd.DataFrame(cols).reindex(heads)
    elif how == "mcs":
        rows = {}
        for h in heads:
            m = mcs_head(sub[sub["hd"] == h]["Smiles"].dropna().unique())
            if m is not None:
                rows[h] = desc_mol(m)
        X = pd.DataFrame(rows, index=FNAMES).T.dropna(axis=1, how="any")
    elif how == "true":
        X = pd.DataFrame({h: desc(h) for h in heads}, index=FNAMES).T
    else:
        raise ValueError("how 는 estimated / mcs / true 중 하나")
    X = X.dropna()
    return X, int((X.std() == 0).sum())

def make_clusters(X, thr=2.0):
    """전체 특징으로 군집을 한 번 고정한다. (군집 수, 배정) 을 돌려준다."""
    Z = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0)
    Dm = squareform(pdist(Z.values))
    np.fill_diagonal(Dm, np.inf)
    return connected_components(csr_matrix(Dm < thr), directed=False)

def _fit_predict(X, y, clusters, cols=None):
    ncl, lab = clusters
    Xs = X if cols is None else X[cols]
    Z = ((Xs - Xs.mean()) / Xs.std().replace(0, 1)).fillna(0)
    p = np.full(len(y), np.nan)
    for c in range(ncl):
        m = lab == c
        if m.all():
            continue
        tr = Z[~m]
        if len(tr) < 6 or np.std(y[~m]) == 0:
            continue
        sc = StandardScaler().fit(tr)
        p[m] = Ridge(alpha=10.0).fit(sc.transform(tr), y[~m]).predict(sc.transform(Z[m]))
    return p

def _sp(y, p):
    o = np.isfinite(p)
    if o.sum() <= 5 or np.std(p[o]) == 0:
        return np.nan
    return spearmanr(y[o], p[o])[0]

def cluster_loo(X, y, thr=2.0, shuffles=10, clusters=None):
    """군집 단위 홀드아웃. (스피어만, 군집 수, 섞기 대조 평균) 을 돌려준다."""
    clusters = clusters or make_clusters(X, thr)
    v = _sp(y, _fit_predict(X, y, clusters))
    sh = [_sp(ys, _fit_predict(X, ys, clusters))
          for ys in (np.random.RandomState(t).permutation(y) for t in range(shuffles))]
    return v, clusters[0], float(np.nanmean(sh)) if shuffles else np.nan

def ablate(X, y, clusters=None, thr=2.0):
    """기술자 절제. 군집은 전체 특징으로 고정한 뒤 특징만 바꾼다."""
    cols = [c for c in X.columns if X[c].std() > 0]
    clusters = clusters or make_clusters(X[cols], thr)
    base = _sp(y, _fit_predict(X, y, clusters, cols))
    solo = {c: _sp(y, _fit_predict(X, y, clusters, [c])) for c in cols}
    drop = {c: base - _sp(y, _fit_predict(X, y, clusters, [x for x in cols if x != c]))
            for c in cols}
    return base, solo, drop

if __name__ == "__main__":
    L = load_lift()
    print(f"{'라이브러리':<12s} {'머리':>5s} {'군집':>5s} {'군집LOO':>9s} {'섞기':>9s} {'분산0':>5s}")
    for lib in ["Wh HeLa", "BCar", "Den HeLa", "iPhos"]:
        y, sub = head_effects(L, lib)
        if y is None:
            continue
        X, nz = head_features(sub, list(y.index), "estimated")
        y2 = y.loc[X.index]
        v, ncl, sh = cluster_loo(X, y2.values)
        print(f"{lib:<12s} {len(y2):>5d} {ncl:>5d} {v:>+9.4f} {sh:>+9.4f} {nz:>5d}")
    # 주의: 아래 절제는 LIFT 자료에 **추정 특징**을 쓴 변형이다.
    # 83단계의 절제(LogP +0.4323 등)는 LNPDB 의 **진짜 머리 구조**를 썼으므로
    # 자료도 특징도 다르다. 두 수치를 직접 비교하지 말 것.
    print("\n[절제] Wh HeLa / LIFT·추정특징 — 단독 성능 상위 5개")
    y, sub = head_effects(L, "Wh HeLa")
    X, _ = head_features(sub, list(y.index), "estimated")
    y2 = y.loc[X.index].values
    base, solo, drop = ablate(X, y2)
    print(f"  기준선(전체) {base:+.4f}")
    for c in sorted(solo, key=lambda x: -(solo[x] if np.isfinite(solo[x]) else -9))[:5]:
        print(f"  {c:<10s} 단독 {solo[c]:>+8.4f}   제거비용 {drop[c]:>+8.4f}")
