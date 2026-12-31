"""121단계 — TP 잔기별 오차를 낸다. 사전 등록 예측 ①과 사후 관찰 ②를 검산한다.

PREREG_121 이 "GSL 닻 잔기가 나머지보다 정확할 것"이라고 미리 적었다. 그것을
확인하고, 그 과정에서 눈에 띈 "양끝이 안쪽보다 부정확하다"를 함께 낸다.
**양끝 쪽은 사후 관찰이다. 사전 등록이 아니다** (점검표 23번).

재는 법은 117~123 과 같다. 대상 주머니(정답지에서 TP CA 12 A 이내인 껍질 잔기)
주사슬로만 중첩하고, 그 틀에서 TP 잔기별 CA 거리를 낸다. 껍질 전체로 중첩하면
껍질 오차가 TP 오차로 새어 들어온다 (118~119단계에서 두 단계를 잃은 원인).

쓰는 예측: 참 서열 rank_001.
 9RZU·9BKX·8U51·9E5E -> v121/ (121단계)
 3DKT·7OE2           -> allpred/ (117~120 재사용. 121단계 설계대로)

9RZU 는 입력 껍질이 272잔기이므로 ref/9rzu_map.json 으로 정답지 길이에 맞춘다.

실행: cage/ 에서  python3 -I per_residue_121.py
"""
import json, os, glob
import numpy as np
import gemmi

BB = ['N', 'CA', 'C', 'O']
POCKET = 12.0
TAGS = ['3dkt', '7oe2', '9rzu', '9bkx', '8u51', '9e5e']
SYS = {'3dkt': 'T. maritima', '7oe2': 'H. ochraceum', '9rzu': 'R. rubrum',
       '9bkx': 'M. tuberculosis', '8u51': 'K. pneumoniae', '9e5e': 'E. coli'}


def bb_of(ch):
    co, seq = [], []
    for r in ch:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            co.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            seq.append(gemmi.find_tabulated_residue(r.name).one_letter_code.upper())
    return np.array(co), ''.join(seq)


def load(path, mapidx=None):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    lo = max(st[0], key=len)
    sh = [c for c in st[0] if c.name != lo.name and len(c) <= 25][0]
    S, _ = bb_of(lo)
    P, ps = bb_of(sh)
    if mapidx is not None and len(S) > len(mapidx):
        S = S[mapidx]
    return S, P, ps


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


def gsl_mask(seq):
    """서열에 연속한 GSL 이 있는 자리를 True 로 둔다."""
    m = [False] * len(seq)
    for j in range(len(seq) - 2):
        if seq[j:j + 3] == 'GSL':
            m[j] = m[j + 1] = m[j + 2] = True
    return m


rows = []
for t in TAGS:
    mp = f'ref/{t}_map.json'
    idx = np.array(json.load(open(mp))['score_idx']) if os.path.exists(mp) else None
    rS, rP, rseq = load(f'ref/{t}_ref.pdb')
    cand = sorted(glob.glob(f'v121/{t}_real_*rank_001*.pdb')) + \
        sorted(p for p in glob.glob(f'allpred/{t}_*rank_001*.pdb') if '_shuf' not in p)
    if not cand:
        raise SystemExit(f'{t}: 참 rank_001 예측을 못 찾음')
    pS, pP, pseq = load(cand[0], idx)
    if len(rS) != len(pS) or rseq != pseq:
        raise SystemExit(f'{t}: 정답지와 예측의 잔기가 어긋남 '
                         f'(껍질 {len(rS)} vs {len(pS)}, TP {rseq} vs {pseq})')
    d = np.linalg.norm(rS[:, 1, :][:, None, :] - rP[:, 1, :][None, :, :], axis=2)
    pk = np.where(d.min(1) < POCKET)[0]
    R, cA, cB = kabsch(pS[pk].reshape(-1, 3), rS[pk].reshape(-1, 3))
    tp = (pP[:, 1, :] - cA) @ R.T + cB
    dev = np.linalg.norm(tp - rP[:, 1, :], axis=1)
    rows.append((t, rseq, dev, os.path.basename(cand[0])))

print('TP 잔기별 CA 오차 (A) — 주머니 중첩, 참 rank_001')
for t, seq, dev, fn in rows:
    print(f'  {t.upper()} {SYS[t]:<16} n={len(seq):2}  '
          + ' '.join(f'{c}{v:.2f}' for c, v in zip(seq, dev)))

gsl = [v for _, seq, dev, _ in rows for v, m in zip(dev, gsl_mask(seq)) if m]
non = [v for _, seq, dev, _ in rows for v, m in zip(dev, gsl_mask(seq)) if not m]
print('\n[사전 등록 예측 ①] GSL 닻 잔기가 나머지보다 정확한가')
print(f'  GSL 안  n={len(gsl):3}  평균 {np.mean(gsl):.2f}  중앙 {np.median(gsl):.2f}')
print(f'  GSL 밖  n={len(non):3}  평균 {np.mean(non):.2f}  중앙 {np.median(non):.2f}')
print(f'  차이 {np.mean(non) - np.mean(gsl):+.2f} A  -> '
      f'{"예측대로" if np.mean(gsl) < np.mean(non) else "예측과 반대"}')

ter = [v for _, _, dev, _ in rows for v in (dev[0], dev[-1])]
inr = [v for _, _, dev, _ in rows for v in dev[1:-1]]
print('\n[사후 관찰 ②] 양끝이 안쪽보다 부정확한가  *사전 등록 아님*')
print(f'  양끝   n={len(ter):3}  평균 {np.mean(ter):.2f}  중앙 {np.median(ter):.2f}')
print(f'  안쪽   n={len(inr):3}  평균 {np.mean(inr):.2f}  중앙 {np.median(inr):.2f}')
print(f'  {np.mean(ter) / np.mean(inr):.2f}배')
print('\n  주: ①과 ②는 겹친다. GSL 모티프는 대개 TP 안쪽에 있다. 둘을 독립된')
print('      두 발견으로 세지 않는다. 가르려면 별도 설계가 필요하다.')
