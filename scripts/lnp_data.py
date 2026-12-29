"""lnp_data.py — LNP 자료 적재와 가법 분해의 공통 토대.

다른 스크립트가 `from lnp_data import *` 로 불러 쓴다.

제공하는 것
  DESCRIPTORS  : (이름, 함수) 24쌍. RDKit 기술자 정의
  desc(smiles) : SMILES -> 기술자 24개 배열 (캐시됨)
  load_lift()  : LIFT 18개 라이브러리를 머리·꼬리로 파싱해 한 표로
  load_lnpdb() : LNPDB 19,797행. 진짜 머리·링커·꼬리 SMILES 포함
  addfit(df, values, factors) : 라이브러리 안 가법 분해. 인자별 효과를 돌려줌
  mcs_head(smiles_list)       : 같은 머리를 공유하는 지질들의 최대 공통 부분구조

입력 경로는 아래 LIFT_DIR / LNPDB_CSV / AGILE_CSV 를 본인 환경에 맞게 고칠 것.
자료 출처와 내려받는 법은 scripts/README.md 참조.

대응 단계: 66·68·76·77·78·79단계의 자료 준비 전부
"""
import warnings, glob, os, re
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors as D, Crippen
RDLogger.DisableLog("rdApp.*")

LIFT_DIR  = "/home/claude/gh/U12458_LIFT/dataset/LNPs-TE/task"
LNPDB_CSV = "/home/claude/gh/lnpdb_full/data/LNPDB_for_LiON/LNPDB.csv"
AGILE_CSV = "/home/claude/gh/agile_tmp/AGILE_smiles_with_value_group.csv"

def _sm(p):
    return Chem.MolFromSmarts(p)

DESCRIPTORS = [
    ("MolWt", D.MolWt), ("Heavy", D.HeavyAtomCount), ("RotB", D.NumRotatableBonds),
    ("TPSA", D.TPSA), ("LogP", Crippen.MolLogP), ("HBD", D.NumHDonors),
    ("HBA", D.NumHAcceptors), ("Rings", D.RingCount), ("ArRings", D.NumAromaticRings),
    ("CSP3", D.FractionCSP3), ("NHOH", D.NHOHCount), ("NO", D.NOCount),
    ("AlRings", D.NumAliphaticRings), ("MolMR", Crippen.MolMR),
    ("Val", D.NumValenceElectrons),
    ("HeteroN", lambda m: sum(a.GetSymbol() == "N" for a in m.GetAtoms())),
    ("HeteroO", lambda m: sum(a.GetSymbol() == "O" for a in m.GetAtoms())),
    ("HeteroS", lambda m: sum(a.GetSymbol() == "S" for a in m.GetAtoms())),
    ("Ester",  lambda m: len(m.GetSubstructMatches(_sm("[CX3](=O)[OX2H0]")))),
    ("Amide",  lambda m: len(m.GetSubstructMatches(_sm("[CX3](=O)[NX3]")))),
    ("TertN",  lambda m: len(m.GetSubstructMatches(_sm("[NX3;H0;!$(NC=O)]")))),
    ("OH",     lambda m: len(m.GetSubstructMatches(_sm("[OX2H]")))),
    ("Alkene", lambda m: len(m.GetSubstructMatches(_sm("C=C")))),
    ("Branch", lambda m: len(m.GetSubstructMatches(_sm("[CX4H1]([#6])([#6])[#6]")))),
]
FNAMES = [n for n, _ in DESCRIPTORS]

_cache = {}

def desc_mol(mol):
    """Mol 객체에서 기술자 계산. 실패하면 nan 배열."""
    try:
        return np.array([f(mol) for _, f in DESCRIPTORS], float)
    except Exception:
        return np.full(len(DESCRIPTORS), np.nan)

def desc(smiles):
    """SMILES 문자열에서 기술자 계산. 캐시된다.

    주의(77단계 오류): 이 함수는 **문자열**을 받는다. Mol 객체를 넘기면
    전부 nan이 되고 "분산 0 특징 0개 + 결과 nan" 증상으로 나타난다.
    Mol 객체는 desc_mol() 을 쓸 것.
    """
    if smiles in _cache:
        return _cache[smiles]
    m = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    v = desc_mol(m) if m else np.full(len(DESCRIPTORS), np.nan)
    _cache[smiles] = v
    return v

# LIFT 라벨에서 머리·꼬리를 뽑는 정규식.
# 66단계에서 Den HeLa 65%, Thio 50%를 놓쳤고 68단계에서 고쳤다.
# Den HeLa는 H계열 머리와 SO·SN계열 꼬리를, Thio는 B계열 머리를 빠뜨렸었다.
LIFT_PATTERNS = {
    "BCar":       r"^A(\d+)-T(\d+)$",
    "BEst A549":  r"_M(\w+?)_R(\w+)$",
    "BEst Liver": r"_M(\w+?)_R(\w+)$",
    "Den HeLa":   r"_(\d+[AH]\d+)-(S[CON]\d+)$",
    "RedAm":      r"_IRh(\d+)_IRt(\d+)$",
    "Thio":       r"_([AB]\d+)C(\d+)$",
    "Wh HeLa":    r"_A(\d+)_C(\d+)$",
    "Akinc":      r"_Amine_(\d+)_([A-Z]\d+)$",
    "3CR HeLa":   r"_A(\d+)(Iso\w+)$",
    "3CR Est":    r"_amine_(\d+)_iso_\d+_tail_(\d+)$",
    "iPhos":      r"_(\d+A\d+)(P\d+)$",
    "4CR HeLa":   r"_aldehyde_(\d+)-(\d+)$",
}

def load_lift(with_agile=True):
    """LIFT 라이브러리를 머리·꼬리로 파싱해 한 표로 돌려준다.

    열: lib, hd, tl, Smiles, Normalized_Label, n_raw
    주의: 열 이름을 hd/tl 로 쓴다. 'T' 로 두면 DataFrame.T(전치)와 충돌한다(68단계).
    """
    out = []
    for f in sorted(glob.glob(os.path.join(LIFT_DIR, "*.xlsx"))):
        nm = os.path.basename(f)[:-5]
        if nm not in LIFT_PATTERNS:
            continue
        d = pd.read_excel(f)
        c = d["Cationic_Lipid"].astype(str).str.strip()
        ex = c.str.extract(LIFT_PATTERNS[nm])
        ok = ex.notna().all(axis=1)
        g = d[ok].copy()
        g["hd"] = ex[0][ok].values
        g["tl"] = ex[1][ok].values
        g["lib"] = nm
        g["n_raw"] = len(c)
        out.append(g[["lib", "hd", "tl", "Smiles", "Normalized_Label", "n_raw"]])
    if with_agile and os.path.exists(AGILE_CSV):
        A = pd.read_csv(AGILE_CSV)
        p = A["label"].str.extract(r"A(\d+)B(\d+)C(\d+)")
        for tgt, col in (("AGILE HeLa", "expt_Hela"), ("AGILE RAW", "expt_Raw")):
            if col not in A.columns:
                continue
            out.append(pd.DataFrame({
                "lib": tgt, "hd": p[0], "tl": p[1] + "_" + p[2],
                "Smiles": A["combined_mol_SMILES"],
                "Normalized_Label": A[col], "n_raw": len(A),
            }).dropna(subset=["hd", "tl", "Normalized_Label"]))
    return pd.concat(out, ignore_index=True)

def load_lnpdb():
    """LNPDB를 적재한다. 진짜 머리·링커·꼬리 SMILES가 들어 있다.

    덧붙이는 열: pub, hd(진짜 머리 SMILES), lk(링커), tl(꼬리1|꼬리2),
                 blk(논문·세포·카고·측정법), val(수치)
    주의: Model 열은 세포주가 아니라 in_vitro/in_vivo 다. 세포는 Model_target(79단계).
    """
    D_ = pd.read_csv(LNPDB_CSV, low_memory=False)
    D_ = D_.dropna(subset=["Experiment_value", "Publication_PMID"]).copy()
    D_["pub"] = D_["Publication_PMID"].map(str)
    D_["hd"] = D_["IL_head_SMILES"].map(str)
    D_["lk"] = D_["IL_linker_SMILES"].map(str)
    D_["tl"] = D_["IL_tail1_SMILES"].map(str) + "|" + D_["IL_tail2_SMILES"].map(str)
    D_["blk"] = (D_["pub"] + "::" + D_["Model"].map(str) + "::"
                 + D_["Cargo_type"].map(str) + "::" + D_["Experiment_method"].map(str))
    D_["val"] = pd.to_numeric(D_["Experiment_value"], errors="coerce")
    return D_.dropna(subset=["val"])

def addfit(df, values, factors=("hd", "tl"), iters=200):
    """라이브러리 안 가법 분해. 값 = 전체평균 + 각 인자의 효과.

    df      : 인자 열을 가진 데이터프레임
    values  : 길이가 df와 같은 수치 배열
    factors : 분해할 인자 열 이름들
    돌려주는 것: (전체평균, {인자: pandas.Series(수준 -> 효과)}, 설명된 분산 비율)
    """
    sub = df.assign(_v=np.asarray(values, float))
    g = sub.groupby(list(factors), as_index=False)["_v"].mean()
    lv = {f: sorted(g[f].astype(str).unique()) for f in factors}
    idx = {f: {v: i for i, v in enumerate(lv[f])} for f in factors}
    y = g["_v"].values.astype(float)
    ii = {f: g[f].astype(str).map(idx[f]).values for f in factors}
    ok = np.isfinite(y)
    if ok.sum() < 4:
        return None, None, np.nan
    y = y[ok]
    ii = {f: v[ok] for f, v in ii.items()}
    gm = y.mean()
    eff = {f: np.zeros(len(lv[f])) for f in factors}
    for _ in range(iters):
        for f in factors:
            r = y - gm - sum(eff[o][ii[o]] for o in factors if o != f)
            for k in range(len(lv[f])):
                m = ii[f] == k
                if m.any():
                    eff[f][k] = r[m].mean()
            eff[f] -= eff[f].mean()
    fit = gm + sum(eff[f][ii[f]] for f in factors)
    sst = ((y - gm) ** 2).sum()
    r2 = (1 - ((y - fit) ** 2).sum() / sst) if sst > 0 else np.nan
    return gm, {f: pd.Series(eff[f], index=lv[f]) for f in factors}, r2

def mcs_head(smiles_list, n=6, timeout=6):
    """같은 머리를 공유하는 지질들의 최대 공통 부분구조를 Mol 로 돌려준다.

    주의(77단계 오류): rdFMCS 는 SMARTS 질의를 돌려주며 거기서는 RDKit 기술자가
    계산되지 않는다. 실제 분자에서 해당 원자를 떼어내야 한다.
    MCS 는 머리 외에 꼬리의 공통 연결부도 포함하므로 분자량이 진짜 머리보다 크다.
    """
    from rdkit.Chem import rdFMCS
    ms = [Chem.MolFromSmiles(s) for s in list(smiles_list)[:n]]
    ms = [m for m in ms if m]
    if len(ms) < 2:
        return None
    try:
        r = rdFMCS.FindMCS(ms, timeout=timeout, ringMatchesRingOnly=True,
                           completeRingsOnly=False)
        q = Chem.MolFromSmarts(r.smartsString) if r.smartsString else None
        if q is None:
            return None
        hit = ms[0].GetSubstructMatch(q)
        if not hit:
            return None
        frag = Chem.MolFromSmiles(
            Chem.MolFragmentToSmiles(ms[0], atomsToUse=list(hit)), sanitize=False)
        if frag is None:
            return None
        try:
            Chem.SanitizeMol(frag)
        except Exception:
            pass
        return frag
    except Exception:
        return None

if __name__ == "__main__":
    L = load_lift()
    print(f"LIFT: {len(L)}행, 라이브러리 {L['lib'].nunique()}개, "
          f"머리 합계 {L.groupby('lib')['hd'].nunique().sum()}종")
    print(L.groupby("lib").agg(행=("hd", "size"), 머리=("hd", "nunique"),
                               꼬리=("tl", "nunique")).to_string())
