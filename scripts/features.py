# features.py — LIFT 지질의 특징 행렬과 라이브러리 내 백분위 라벨을 만든다.
#
# 다른 스크립트가 다음과 같이 재사용한다:
#   exec(open("features.py").read().split("xgb=lambda")[0])
# 그러면 L(데이터프레임), C(SMILES->특징 캐시), S(해석 특징 10개),
# Dd(RDKit descriptor), yr(라이브러리 내 백분위 순위), ds(라이브러리 이름)가 준비된다.
#
# 입력: LIFT 저장소의 dataset/LNPs-TE/Total.xlsx  (아래 경로를 본인 환경에 맞게 고칠 것)
# 출력: 표준출력에 라이브러리 하나씩 빼기(leave-one-library-out) 결과표
# 대응: 실험 기록 31~32단계의 기반
# 주의: 경로가 하드코딩되어 있다. 그대로 실행되지 않는다.

import pandas as pd, numpy as np, warnings, time; warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import Descriptors
from scipy.stats import spearmanr, binomtest
from xgboost import XGBRegressor
t0=time.time()
L=pd.read_excel("/home/claude/gh/U12458_LIFT/dataset/LNPs-TE/Total.xlsx").dropna(subset=["Smiles","Original_Label"])
keep=L.groupby("Dataset").Smiles.nunique(); L=L[L.Dataset.isin(keep[keep>=50].index)].reset_index(drop=True)
TAIL=Chem.MolFromSmarts("[CH3][CH2][CH2][CH2][CH2][CH2]"); TERT=Chem.MolFromSmarts("[NX3;H0]([CX4])([CX4])[CX4]")
PATS=[Chem.MolFromSmarts(p) for p in ("[OX2H1;D1]","[NX3H2;D1]","[NX3H1;D2]")]; COOH=Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
names=[n for n,_ in Descriptors.descList]
IDX=[names.index(k) for k in ("MolWt","MolLogP","TPSA","NumRotatableBonds")]
def feat(s):
    m=Chem.MolFromSmiles(s)
    if m is None: return None
    pol=set()
    for P in PATS:
        for t in m.GetSubstructMatches(P): pol.add(t[0])
    for t in m.GetSubstructMatches(COOH): pol.add(t[2])
    ns=[a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=="N"]
    core=peri=0
    if pol and ns:
        D=Chem.GetDistanceMatrix(m)
        for p in pol:
            dm=min(D[p][n] for n in ns)
            if dm<=3: core+=1
            elif dm>=6: peri+=1
    elif pol: peri=len(pol)
    dv=[f(m) for _,f in Descriptors.descList]
    dv=np.nan_to_num(np.clip(np.array(dv,dtype=float),-1e6,1e6))
    simple=[len(m.GetSubstructMatches(TAIL)),len(m.GetSubstructMatches(TERT)),len(ns),core,peri]+[dv[i] for i in IDX]
    return simple,dv
uc=sorted(set(L.Smiles)); C={s:feat(s) for s in uc}
S=np.array([C[s][0] for s in L.Smiles],dtype=float); Dd=np.array([C[s][1] for s in L.Smiles],dtype=float)
Dd=Dd[:,Dd.std(0)>1e-9]
L["rank"]=L.groupby("Dataset").Original_Label.rank(pct=True)
ds=L.Dataset.values; yr=L["rank"].values
xgb=lambda s: XGBRegressor(n_estimators=300,max_depth=4,learning_rate=0.05,subsample=0.8,colsample_bytree=0.5,random_state=s,n_jobs=2)
def enr(yt,p,frac=0.2):
    k=max(1,int(round(frac*len(yt)))); top=set(np.argsort(-yt)[:k]); sel=np.argsort(-p)[:k]
    return (len([i for i in sel if i in top])/k)/frac
rows=[]
for L_ in sorted(set(ds)):
    te=np.where(ds==L_)[0]; tr=np.where(ds!=L_)[0]
    r={}
    for nm,X in (("해석특징",S),("descriptor",Dd)):
        p=xgb(0).fit(X[tr],yr[tr]).predict(X[te]); r[nm]=spearmanr(yr[te],p)[0]; r[nm+"_enr"]=enr(yr[te],p)
    ysh=yr.copy(); ysh[tr]=np.random.RandomState(0).permutation(yr[tr])
    r["섞기"]=spearmanr(yr[te],xgb(0).fit(S[tr],ysh[tr]).predict(S[te]))[0]
    rows.append(dict(ds=L_,n=len(te),**r))
R=pd.DataFrame(rows)
print(R[["ds","n","해석특징","해석특징_enr","descriptor","descriptor_enr","섞기"]].round(3).to_string(index=False))
print()
for c in ("해석특징","descriptor","섞기"):
    v=R[c].dropna(); p=binomtest(int((v>0).sum()),len(v),0.5,alternative="greater").pvalue
    print(f"  {c:10s} 양수 {int((v>0).sum())}/{len(v)}, 중앙값 {v.median():+.3f}, 부호검정 p={p:.4f}")
for c in ("해석특징_enr","descriptor_enr"): print(f"  {c:16s} 농축도 중앙값 {R[c].median():.2f}배")
print(f"({time.time()-t0:.0f}s)")
