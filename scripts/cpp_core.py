"""cpp_core.py — CPP 작업의 공통 도구. 다른 cpp_*.py 가 불러 쓴다.

  comp(seq)        : 아미노산 조성 20차원
  clus(seqs,extra) : 3-mer 자카드 유사도 0.5 이상을 이어 군집 배정
  xgb(k)           : 고정 초매개변수 XGBClassifier
  ev(X,y,g,n)      : 군집 단위 분할 n회 평가. (ACC, AUC, MCC, 섞기ACC, 유효횟수)

섞기 대조는 **학습 라벨을 실제로 치환**한다. 예측값에 잡음을 더하는 것은
대조가 아니다(LNP 82단계에서 범한 오류).
"""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import accuracy_score, roc_auc_score, matthews_corrcoef
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from xgboost import XGBClassifier
AA="ACDEFGHIKLMNPQRSTVWY"; rs=np.random.RandomState(0)
def comp(s):
    L=max(1,len(s)); return np.array([s.count(a)/L for a in AA])
def clus(seqs,extra=None):
    n=len(seqs); K=sorted({s[i:i+3] for s in seqs for i in range(max(1,len(s)-2))}); KI={k:i for i,k in enumerate(K)}
    r,c=[],[]
    for i,s in enumerate(seqs):
        for k in {s[j:j+3] for j in range(max(1,len(s)-2))}: r.append(i); c.append(KI[k])
    M=csr_matrix((np.ones(len(r),np.float32),(r,c)),shape=(n,len(K)))
    I=(M@M.T).toarray(); sz=np.array(M.sum(1)).ravel()
    J=I/(sz[:,None]+sz[None,:]-I+1e-9); A=(J>=0.5).astype(np.int8); np.fill_diagonal(A,0)
    if extra:
        for a,b in extra: A[a,b]=A[b,a]=1
    return connected_components(csr_matrix(A),directed=False)[1]
xgb=lambda k: XGBClassifier(n_estimators=300,max_depth=4,learning_rate=0.05,subsample=0.8,colsample_bytree=0.5,random_state=k,n_jobs=2,eval_metric="logloss")
def ev(X,y,g,n=10,extra=None):
    a,u,m,sh=[],[],[],[]
    for k in range(n):
        try: i1,i2=next(GroupShuffleSplit(1,test_size=.3,random_state=k).split(X,groups=g))
        except: continue
        if len(np.unique(y[i1]))<2 or len(np.unique(y[i2]))<2: continue
        p=xgb(k).fit(X[i1],y[i1]); pr=p.predict(X[i2])
        a.append(accuracy_score(y[i2],pr)); m.append(matthews_corrcoef(y[i2],pr))
        try: u.append(roc_auc_score(y[i2],p.predict_proba(X[i2])[:,1]))
        except: pass
        ys=np.random.RandomState(500+k).permutation(y[i1])
        sh.append(accuracy_score(y[i2],xgb(k).fit(X[i1],ys).predict(X[i2])))
    return (np.mean(a),np.mean(u) if u else np.nan,np.mean(m),np.mean(sh),len(a))
