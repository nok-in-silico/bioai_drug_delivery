"""cpp_source_holdout.py — CPP 출처 단위 홀드아웃. 음성 출처가 바뀌어도 버티는지.

실행:  python3 cpp_source_holdout.py
필요:  cpp_pool.csv, cand_sp.csv  (SwissProt 후보 서열)
출력:  표준출력

양성·음성이 서로 다른 데이터베이스에서 오면 모델이 '출처'를 배운다.
출처를 통째로 빼고 시험해야 진짜 성능이 보인다.

대응 단계: CPP 48단계 계열
"""
from cpp_core import comp, clus, xgb, ev, AA
import numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from sklearn.metrics import accuracy_score

P=pd.read_csv("cpp_pool.csv").rename(columns={"is_pos":"pos"})
pos=P[P.pos==1].reset_index(drop=True)
pos["study"]=pos.src.str.split("_").str[0]
neg_pool=P[P.pos==0].reset_index(drop=True); neg_pool["study"]=neg_pool.src.str.split("_").str[0]
print("양성 출처:",pos.study.value_counts().to_dict(),flush=True)

# ---- S1a: CPP924 양성 vs MLCPP 양성
s=pos.seq.tolist(); X=np.array([comp(x) for x in s]); y=(pos.study=="MLCPP").values.astype(int)
g=clus(s)
r=ev(X,y,g); print(f"S1a CPP924양성 vs MLCPP양성  n={len(s)} 군집{len(set(g))}  ACC {r[0]:.3f} AUC {r[1]:.3f} MCC {r[2]:.3f} | 섞기 {r[3]:.3f}",flush=True)

# ---- S1b: SwissProt 음성후보 vs 기존 공개 음성
sp=pd.read_csv("cand_sp.csv"); sub=sp.sample(n=min(3000,len(sp)),random_state=0)
s2=sub.seq.tolist()+neg_pool.seq.tolist(); X2=np.array([comp(x) for x in s2])
y2=np.r_[np.zeros(len(sub),int),np.ones(len(neg_pool),int)]
g2=clus(s2)
r=ev(X2,y2,g2); print(f"S1b SwissProt후보 vs 공개음성  n={len(s2)} 군집{len(set(g2))}  ACC {r[0]:.3f} AUC {r[1]:.3f} MCC {r[2]:.3f} | 섞기 {r[3]:.3f}",flush=True)

# ---- S2: 양성 출처를 통째로 바꿔가며 전이
def key(s): return (s.count("R"),s.count("K"),s.count("D"),s.count("E"),len(s))
PK=[key(s) for s in pos.seq]
def build(path,tag):
    cd=pd.read_csv(path); by={}
    for i,s in enumerate(cd.seq): by.setdefault(key(s),[]).append(i)
    rs2=np.random.RandomState(0)
    for k in by: rs2.shuffle(by[k])
    used=set(); pairs=[]
    for i in rs2.permutation(len(PK)):
        for j in by.get(PK[i],[]):
            if j not in used: used.add(j); pairs.append((i,int(j))); break
    ps=[pos.seq[i] for i,_ in pairs]; ns=[cd.seq[j] for _,j in pairs]
    st=[pos.study[i] for i,_ in pairs]
    print(f"[{tag}] 정확일치 쌍 {len(pairs)}개 / 양성 {len(PK)}개  (출처별 {pd.Series(st).value_counts().to_dict()})",flush=True)
    return ps,ns,st
def pack(ps,ns,st):
    seqs=ps+ns; X=np.array([comp(s) for s in seqs])
    y=np.r_[np.ones(len(ps),int),np.zeros(len(ns),int)]
    stu=np.array(st+st)
    extra=[(i,i+len(ps)) for i in range(len(ps))]
    g=clus(seqs,extra=extra)
    return seqs,X,y,stu,g
for tag,path in (("SwissProt","cand_sp.csv"),("사람단백질체","cand_human.csv")):
    ps,ns,st=build(path,tag); seqs,X,y,stu,g=pack(ps,ns,st)
    r=ev(X,y,g); print(f"  기준(L3 재현, 군집분할 10시드): ACC {r[0]:.3f} AUC {r[1]:.3f} MCC {r[2]:.3f} | 섞기 {r[3]:.3f}",flush=True)
    if tag=="SwissProt":
        for a,b in (("CPP924","MLCPP"),("MLCPP","CPP924")):
            tr=stu==a; te=stu==b
            accs,shs=[],[]
            for k in range(10):
                p=xgb(k).fit(X[tr],y[tr]); accs.append(accuracy_score(y[te],p.predict(X[te])))
                ys=np.random.RandomState(700+k).permutation(y[tr])
                shs.append(accuracy_score(y[te],xgb(k).fit(X[tr],ys).predict(X[te])))
            print(f"  S2 {a}->{b}  학습 {tr.sum()}개 시험 {te.sum()}개  ACC {np.mean(accs):.3f} | 섞기 {np.mean(shs):.3f}",flush=True)
