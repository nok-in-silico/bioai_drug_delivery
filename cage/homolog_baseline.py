"""기준선 A — 동형 전이 (점검표 13번).

다른 정답지의 TP 좌표를 주머니 중첩으로 옮겨 놓았을 때의 RMSD.
"예측하지 말고 상동 구조를 복사했으면 어땠는가"를 잰다.
AF2 가 이 값에 지면 그 구조에서 AF2 를 돌릴 이유가 없다.

TP 끼리의 대응은 보존 모티프 TVGSL 로 맞춘다 (잔기 번호 체계가 구조마다
다르기 때문). 비교는 그 5잔기 위에서만 한다.
공정한 비교를 위해 AF2 예측도 같은 5잔기로 잰 값을 함께 낸다.

실행: python3 -I homolog_baseline.py
"""
import gemmi, numpy as np, json, itertools, glob, os, re

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0
MOTIF = 'TVGSL'
TAGS = ('7s2t', '8tk7', '7s4q', '6nj8')     # 모티프를 가진 구조만


def chain_bb(chain):
    out, num, seq = [], [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            num.append(r.seqid.num)
            seq.append(gemmi.find_tabulated_residue(r.name).one_letter_code.upper())
    return np.array(out), num, ''.join(seq)


def read(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    ch = [c for c in st[0]]
    long_ = max(ch, key=len)
    short = [c for c in ch if c.name != long_.name and len(c) <= 20][0]
    return chain_bb(long_), chain_bb(short)


def motif_slice(seq):
    i = seq.find(MOTIF)
    if i < 0:
        raise SystemExit(f'모티프 {MOTIF} 없음: {seq}')
    return slice(i, i + len(MOTIF))


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


REF = {t: read(f'ref/{t}_ref.pdb') for t in TAGS}


def pocket_of(dst):
    (DS, dn, _), (DT, _, _) = REF[dst]
    near = np.linalg.norm(DS[:, 1, :][:, None, :] - DT[:, 1, :][None, :, :],
                          axis=2).min(1) < POCKET_CUT
    return [n for n, k in zip(dn, near) if k]


def fit_to(dst, src_shell, src_num):
    """src 껍질을 dst 주머니에 맞추는 변환. 잔기 번호가 겹치는 것만 쓴다."""
    (DS, dn, _), _ = REF[dst]
    pk = pocket_of(dst)
    i_s = {n: i for i, n in enumerate(src_num)}
    i_d = {n: i for i, n in enumerate(dn)}
    use = [n for n in pk if n in i_s]
    if len(use) < 10:
        return None, 0
    P = src_shell[[i_s[n] for n in use]].reshape(-1, 3)
    Q = DS[[i_d[n] for n in use]].reshape(-1, 3)
    R, cP, cQ = kabsch(P, Q)
    return (lambda X: (X.reshape(-1, 3) - cP) @ R.T + cQ), len(use)


rows = []
for src, dst in itertools.permutations(TAGS, 2):
    (SS, sn, _), (ST, _, sseq) = REF[src]
    (_, _, _), (DT, _, dseq) = REF[dst]
    f, npk = fit_to(dst, SS, sn)
    if f is None:
        continue
    A = f(ST[motif_slice(sseq)])
    B = DT[motif_slice(dseq)].reshape(-1, 3)
    tp = float(np.sqrt(((A - B) ** 2).sum(1).mean()))
    cd = float(np.linalg.norm(A.mean(0) - B.mean(0)))
    rows.append({'src': src, 'dst': dst, 'n_pocket': npk,
                 'tp_rmsd_motif': round(tp, 3), 'centroid_dist': round(cd, 2)})

print(f"{'전이원 -> 대상':<20}{'주머니잔기':>9}{'모티프 RMSD':>13}{'중심거리':>9}")
for r in rows:
    print(f"{r['src']+' -> '+r['dst']:<20}{r['n_pocket']:>9}"
          f"{r['tp_rmsd_motif']:>13.2f}{r['centroid_dist']:>9.2f}")

best = {}
for r in rows:
    d = r['dst']
    if d not in best or r['tp_rmsd_motif'] < best[d]['tp_rmsd_motif']:
        best[d] = r

# AF2 예측도 같은 5잔기로
pred = []
for d in sorted(glob.glob('v118/*rank_001*.pdb')) + \
         sorted(glob.glob('v117_*/**/*rank_001*.pdb', recursive=True)) + \
         sorted(glob.glob('v117shuf/*rank_001*.pdb')):
    base = os.path.basename(d)
    m = re.match('(' + '|'.join(TAGS) + ')', base)
    if not m:
        continue
    tag = m.group(1)
    (PS, pn, _), (PT, _, pseq) = read(d)
    if MOTIF not in pseq:          # 섞기 서열에는 모티프가 없다 — 비교 대상 아님
        continue
    (_, _, _), (RT, _, rseq) = REF[tag]
    f, npk = fit_to(tag, PS, list(range(1, len(PS) + 1)) if pn[0] == 1 else pn)
    if f is None:
        continue
    A = f(PT[motif_slice(pseq)])
    B = RT[motif_slice(rseq)].reshape(-1, 3)
    pred.append({'file': base.split('_unrelaxed')[0], 'tag': tag,
                 'tp_rmsd_motif': round(float(np.sqrt(((A - B) ** 2).sum(1).mean())), 3)})

print('\nAF2 예측 (같은 5잔기 기준, rank_001)')
for p in pred:
    print(f"  {p['file']:<14}{p['tp_rmsd_motif']:>8.2f}")

print('\n구조별 기준선 A vs AF2 참 서열 (모티프 5잔기)')
for t in TAGS:
    b = best.get(t)
    a = [p for p in pred if p['file'] == f'{t}_real']
    bs = f"{b['tp_rmsd_motif']:.2f} ({b['src']})" if b else '없음'
    av = f"{a[0]['tp_rmsd_motif']:.2f}" if a else '미측정'
    print(f'  {t}: 기준선 A {bs:<18} AF2 {av}')

json.dump({'transfer': rows, 'best': best, 'pred_motif': pred},
          open('homolog_baseline.json', 'w'), ensure_ascii=False, indent=1)
print('\n저장: homolog_baseline.json')
