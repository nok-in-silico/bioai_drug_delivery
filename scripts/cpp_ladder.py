"""cpp_ladder.py — CPP 분류의 '사다리' 검증. 쉬운 조건부터 어려운 조건까지.

실행:  python3 cpp_ladder.py <난수씨앗>      예) python3 cpp_ladder.py 0
필요:  cpp_pool.csv  (양성=CPPsite 계열, 음성=SwissProt 무작위. is_pos 열)
       아래 FASTA 상수가 가리키는 단백질 FASTA (음성 후보 조각을 여기서 잘라 낸다)
출력:  ladder_<씨앗>.csv

단계를 올릴수록 성능이 떨어지는 것이 정상이다. 떨어지지 않으면 누수를 의심할 것.
군집 단위 분할에는 connected_components 를 쓴다(서열 유사도 그래프).

대응 단계: CPP 48단계 계열

이 파일은 자체적으로 comp/xgb/ev 를 정의하므로 cpp_core.py 가 필요 없다.
"""
# 음성 후보를 잘라 낼 단백질 FASTA. Swiss-Prot 받는 법은 scripts/README.md 참조.
FASTA = "uniprot_sprot.fasta"

import numpy as np, pandas as pd, sys, warnings; warnings.filterwarnings("ignore")
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import accuracy_score, roc_auc_score, matthews_corrcoef
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from xgboost import XGBClassifier
SEED=int(sys.argv[1]); AA="ACDEFGHIKLMNPQRSTVWY"; SA=set(AA)
DI=[a+b for a in AA for b in AA]; IX={k:i for i,k in enumerate(DI)}
RISK=["protamine","histone","transition protein","hmg","nucleolin","nucleolar","tat","vp22","antennapedia","lactoferrin"]
P=pd.read_csv("cpp_pool.csv").rename(columns={"is_pos":"pos"})
pos=P[P.pos==1].reset_index(drop=True); POSS=pos.seq.tolist()
names,seqs,hdr,buf=[],[],None,[]
for line in open(FASTA):
    line=line.rstrip()
    if line.startswith(">"):
        if hdr: names.append(hdr); seqs.append("".join(buf))
        hdr=line; buf=[]
    else: buf.append(line)
names.append(hdr); seqs.append("".join(buf))
ok=[(n,s) for n,s in zip(names,seqs) if len(s)>=35 and not any(k in n.lower() for k in RISK)]
rs=np.random.RandomState(SEED); Ls=pos.L.values
cand=[]
while len(cand)<40000:
    L=int(Ls[rs.randint(len(Ls))]); n,s=ok[rs.randint(len(ok))]
    if len(s)<L: continue
    j=rs.randint(len(s)-L+1); f=s[j:j+L]
    if set(f)<=SA: cand.append(f)
cand=list(dict.fromkeys(cand))
ks=lambda s:set(s[i:i+3] for i in range(max(1,len(s)-2)))
POOLK=[ks(s) for s in P.seq]; POOLS=set(P.seq)
keep=[]
for f in cand:
    if f in POOLS: continue
    k=ks(f)
    if any(len(k&q)/len(k|q)>=0.5 for q in POOLK if k|q): continue
    keep.append(f)
cand=keep
print(f"[시드 {SEED}] 후보 조각 {len(cand):,}개 (겹침 제거 후)",flush=True)
def comp(s):
    L=max(1,len(s)); return np.array([s.count(a)/L for a in AA])
def dipep(s):
    d=np.zeros(400)
    for i in range(len(s)-1): d[IX[s[i:i+2]]]+=1
    return d/(len(s)-1) if len(s)>1 else d
CP=np.array([comp(s) for s in POSS]); CC=np.array([comp(s) for s in cand])
LP=pos.L.values.astype(float); LC=np.array([len(s) for s in cand],dtype=float)
rkp=CP[:,AA.index("R")]+CP[:,AA.index("K")]; rkc=CC[:,AA.index("R")]+CC[:,AA.index("K")]
nzp=rkp-CP[:,AA.index("D")]-CP[:,AA.index("E")]; nzc=rkc-CC[:,AA.index("D")]-CC[:,AA.index("E")]
def binmatch(pv,cv):
    used=set(); out=[]
    by={}
    for i,(a,b) in enumerate(zip((cv//0.05).astype(int),(LC//5).astype(int))): by.setdefault((a,b),[]).append(i)
    for k in by: rs.shuffle(by[k])
    for i in rs.permutation(len(POSS)):
        key=(int(pv[i]//0.05),int(LP[i]//5))
        for j in by.get(key,[]):
            if j not in used: used.add(j); out.append((i,j)); break
    return out
def nnmatch(cols):
    A=np.hstack([CP[:,cols],LP[:,None]]); B=np.hstack([CC[:,cols],LC[:,None]])
    M=np.vstack([A,B]); mu,sd=M.mean(0),M.std(0)+1e-9
    A=(A-mu)/sd; B=(B-mu)/sd
    D=np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(-1))
    used=np.zeros(len(B),bool); out=[]
    for i in rs.permutation(len(POSS)):
        d=D[i].copy(); d[used]=np.inf; j=int(d.argmin())
        if np.isfinite(d[j]): used[j]=True; out.append((i,j))
    return out
IDXR=[AA.index(x) for x in "RKDE"]; IDXA=list(range(20))
LAD=[("L0 짝짓기없음",None),("L1 R+K+길이","rk"),("L2 알짜전하+길이","nz"),("L3 RKDE+길이",IDXR),("L4 조성20+길이",IDXA)]
xgb=lambda k: XGBClassifier(n_estimators=300,max_depth=4,learning_rate=0.05,subsample=0.8,colsample_bytree=0.5,random_state=k,n_jobs=2,eval_metric="logloss")
def ev(X,y,g,mk):
    a,u,m,sh=[],[],[],[]
    for k in range(10):
        i1,i2=next(GroupShuffleSplit(1,test_size=.3,random_state=k).split(X,groups=g))
        mo=mk(k).fit(X[i1],y[i1]); p=mo.predict_proba(X[i2])[:,1]
        a.append(accuracy_score(y[i2],p>.5)); u.append(roc_auc_score(y[i2],p)); m.append(matthews_corrcoef(y[i2],p>.5))
        sh.append(accuracy_score(y[i2],mk(k).fit(X[i1],rs.permutation(y[i1])).predict(X[i2])))
    return np.mean(a),np.mean(u),np.mean(m),np.mean(sh)
rows=[]
for tag,spec in LAD:
    if spec is None: pr=[(i,int(rs.randint(len(cand)))) for i in range(len(POSS))]
    elif spec=="rk": pr=binmatch(rkp,rkc)
    elif spec=="nz": pr=binmatch(nzp-nzp.min(),nzc-nzp.min())
    else: pr=nnmatch(spec)
    pi=[a for a,_ in pr]; ni=[b for _,b in pr]
    sq=[POSS[a] for a in pi]+[cand[b] for b in ni]; y=np.r_[np.ones(len(pi)),np.zeros(len(ni))]
    C=np.vstack([CP[pi],CC[ni]]); Lv=np.r_[LP[pi],LC[ni]][:,None]
    Z=np.hstack([C,Lv]); Zs=(Z-Z.mean(0))/(Z.std(0)+1e-9)
    smd=lambda M_: max(abs(M_[y==1][:,j].mean()-M_[y==0][:,j].mean())/np.sqrt((M_[y==1][:,j].var()+M_[y==0][:,j].var())/2+1e-12) for j in range(M_.shape[1]))
    DP=np.array([dipep(s) for s in sq]); DPs=(DP-DP.mean(0))/(DP.std(0)+1e-9)
    us=sorted(set(sq)); kms=[sorted(ks(a)) for a in us]
    voc={k:i for i,k in enumerate(sorted({k for m_ in kms for k in m_}))}
    MM=np.zeros((len(us),len(voc)),dtype=np.float32)
    for i,m_ in enumerate(kms):
        for k in m_: MM[i,voc[k]]=1
    it=MM@MM.T; sz=MM.sum(1); un=sz[:,None]+sz[None,:]-it
    J=np.divide(it,un,out=np.zeros_like(it),where=un>0)
    nc,lb=connected_components(csr_matrix(J>=0.5),directed=False); cl=dict(zip(us,lb)); g=np.array([cl[s] for s in sq])
    a,u,m,sh=ev(C.astype(np.float32),y,g,xgb)
    a1=ev((C[:,[AA.index("R"),AA.index("K")]].sum(1)[:,None]).astype(np.float32),y,g,xgb)[0]
    rows.append(dict(seed=SEED,L=tag,pairs=len(pr),ACC=a,AUC=u,MCC=m,shuf=sh,rk_only=a1,
        smd_matched=smd(Zs),smd_dipep=smd(DPs),clusters=nc,
        pos_rk=rkp[pi].mean(),pos_L=LP[pi].mean(),neg_rk=rkc[ni].mean(),neg_L=LC[ni].mean()))
    print(f"  {tag:16s} 쌍{len(pr):4d} ACC {a:.3f} AUC {u:.3f} MCC {m:.3f} 섞기 {sh:.3f} | R+K만 {a1:.3f} | SMD맞춘 {smd(Zs):.3f} 다이펩 {smd(DPs):.3f} | 군집 {nc} | 양성R+K {rkp[pi].mean():.3f} vs 음성 {rkc[ni].mean():.3f}",flush=True)
    if tag.startswith("L4"):
        for nm,mk in (("로지스틱",lambda k: LogisticRegression(max_iter=2000,C=1.0)),
                      ("랜덤포레스트",lambda k: RandomForestClassifier(n_estimators=300,random_state=k,n_jobs=2)),
                      ("깊은XGB",lambda k: XGBClassifier(n_estimators=600,max_depth=8,learning_rate=0.05,subsample=0.8,colsample_bytree=0.5,random_state=k,n_jobs=2,eval_metric="logloss"))):
            aa=ev(C.astype(np.float32),y,g,mk)
            rows.append(dict(seed=SEED,L="L4-"+nm,pairs=len(pr),ACC=aa[0],AUC=aa[1],MCC=aa[2],shuf=aa[3],rk_only=np.nan,
                smd_matched=np.nan,smd_dipep=np.nan,clusters=nc,pos_rk=np.nan,pos_L=np.nan,neg_rk=np.nan,neg_L=np.nan))
            print(f"    L4 대안 {nm:10s} ACC {aa[0]:.3f} AUC {aa[1]:.3f} MCC {aa[2]:.3f} 섞기 {aa[3]:.3f}",flush=True)
pd.DataFrame(rows).to_csv(f"ladder_{SEED}.csv",index=False)
