"""24종 다리에 필요한 n 을 실제로 계산한다.

질문 둘을 구분한다:
  (가) 예측기가 '찍기(AUC 0.5)'보다 나음을 보이려면 몇 개?
  (나) 예측기가 '변이 개수 세기(AUC 0.792)'보다 나음을 보이려면 몇 개?
"""
import math
import random
from itertools import combinations

def exact_min_auc(n_pos, n_neg, alpha=0.05):
    """순열 전수로, 단측 p<alpha 를 만드는 최소 AUC"""
    N = n_pos + n_neg
    total = math.comb(N, n_pos)
    # 순위합 분포
    from collections import Counter
    cnt = Counter()
    for pos_idx in combinations(range(1, N + 1), n_pos):
        R = sum(pos_idx)
        cnt[R] += 1
    # U = R - n_pos(n_pos+1)/2,  AUC = U/(n_pos*n_neg)
    best = None
    for R in sorted(cnt, reverse=True):
        U = R - n_pos * (n_pos + 1) / 2
        auc = U / (n_pos * n_neg)
        p = sum(c for r, c in cnt.items() if r >= R) / total
        if p <= alpha:
            best = (auc, p)
        else:
            break
    return best


print("(가) 찍기보다 낫다고 말하려면 — 순열 전수, 단측 p<0.05")
print("%8s %8s %8s   %12s %10s" % ("양성", "음성", "합", "필요 최소AUC", "그때 p"))
for npos, nneg in [(6, 4), (8, 6), (10, 8), (12, 12), (15, 15),
                   (20, 20), (25, 25), (30, 30), (40, 40), (50, 50)]:
    r = exact_min_auc(npos, nneg)
    if r:
        print("%8d %8d %8d   %12.3f %10.4f" % (npos, nneg, npos + nneg, r[0], r[1]))
    else:
        print("%8d %8d %8d   %12s %10s" % (npos, nneg, npos + nneg, "불가능", "-"))

print()
print("  → n=10(6/4) 은 완전 분리(AUC 1.0)여야만 겨우 유의")
print()

# (나) 기준선 0.792 를 이기는 데 필요한 n — 모의실험
def simulate_beat_baseline(n_pos, n_neg, true_auc_pred, baseline_auc,
                           corr=0.6, trials=3000, seed=0):
    """예측기와 기준선이 상관된 상태에서, 짝지은 AUC 차이가
    0 보다 크다고 말할 수 있는 비율(검정력)을 모의로 잰다."""
    rnd = random.Random(seed)
    # AUC -> 정규분포 분리도 d = sqrt(2)*Phi^-1(AUC)
    def inv_phi(p):
        # Acklam 근사
        a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
             1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
        b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
             6.680131188771972e+01, -1.328068155288572e+01]
        c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
             -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
        d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
             3.754408661907416e+00]
        pl = 0.02425
        if p < pl:
            q = math.sqrt(-2 * math.log(p))
            return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
                   ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
        if p > 1 - pl:
            q = math.sqrt(-2 * math.log(1 - p))
            return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
                    ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
        q = p - 0.5
        r = q * q
        return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / \
               (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)

    d_pred = math.sqrt(2) * inv_phi(true_auc_pred)
    d_base = math.sqrt(2) * inv_phi(baseline_auc)

    def auc_of(scores_pos, scores_neg):
        w = 0.0
        for a in scores_pos:
            for b in scores_neg:
                w += 1.0 if a > b else (0.5 if a == b else 0.0)
        return w / (len(scores_pos) * len(scores_neg))

    wins = 0
    for _ in range(trials):
        dp, db = [], []
        for _ in range(n_pos):
            z = rnd.gauss(0, 1)
            dp.append(d_pred + corr * z + math.sqrt(1 - corr**2) * rnd.gauss(0, 1))
            db.append(d_base + corr * z + math.sqrt(1 - corr**2) * rnd.gauss(0, 1))
        np_, nb = [], []
        for _ in range(n_neg):
            z = rnd.gauss(0, 1)
            np_.append(corr * z + math.sqrt(1 - corr**2) * rnd.gauss(0, 1))
            nb.append(corr * z + math.sqrt(1 - corr**2) * rnd.gauss(0, 1))
        a1 = auc_of(dp, np_)
        a2 = auc_of(db, nb)
        if a1 - a2 >= 0.05:
            wins += 1
    return wins / trials


print("(나) 기준선 AUC 0.792 를 0.05 이상 이긴다고 말하려면 — 모의실험")
print("    (예측기 참값 AUC 0.90, 기준선과 상관 0.6, 3000회)")
print("%8s %8s %8s   %10s" % ("양성", "음성", "합", "검정력"))
for npos, nneg in [(6, 4), (15, 15), (25, 25), (40, 40), (60, 60), (100, 100)]:
    pw = simulate_beat_baseline(npos, nneg, 0.90, 0.792)
    print("%8d %8d %8d   %10.2f" % (npos, nneg, npos + nneg, pw))
