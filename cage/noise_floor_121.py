"""121단계 정답지 바닥 — 새 T1 구조 4개.

noise_floor.py 와 같은 방식(주머니 중첩 후 TP 주사슬 RMSD)을 그대로 쓴다.
예측을 보기 전에 돌려 noise_floor_121.json 에 얼린다.

실행: python3 -I noise_floor_121.py
"""
import gemmi, numpy as np, itertools, json

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0

PAIRS = {
    '9bkx': [('D','d'),('G','g'),('H','h'),('I','i'),('P','p'),
             ('Q','q'),('R','r'),('S','s'),('T','t')],
    '9rzu': list(zip('ABCDE', '12345')),
    '8u51': [('A','B')],
    '9e5e': [('A','B')],
}


def bb(chain):
    out, num = [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            num.append(r.seqid.num)
    return np.array(out), num


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, cP, cQ


def copies(pid):
    st = gemmi.read_structure(f'pdb/{pid}.cif')
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    d = {c.name: c for c in st[0]}
    out = []
    for sh, tp in PAIRS[pid]:
        if sh in d and tp in d:
            out.append((bb(d[sh]), bb(d[tp])))
    return out


def pair_rmsd(A, B):
    (SA, sa), (TA, ta) = A
    (SB, sb), (TB, tb) = B
    ia = {n: i for i, n in enumerate(sa)}
    ib = {n: i for i, n in enumerate(sb)}
    com_s = sorted(set(ia) & set(ib))
    ja = {n: i for i, n in enumerate(ta)}
    jb = {n: i for i, n in enumerate(tb)}
    com_t = sorted(set(ja) & set(jb))
    if len(com_t) < 3:
        return None
    sca = SB[[ib[n] for n in com_s]][:, 1, :]
    tca = TB[[jb[n] for n in com_t]][:, 1, :]
    near = np.linalg.norm(sca[:, None, :] - tca[None, :, :], axis=2).min(1) < POCKET_CUT
    pk = [n for n, k in zip(com_s, near) if k]
    if len(pk) < 10:
        return None
    P = SA[[ia[n] for n in pk]].reshape(-1, 3)
    Q = SB[[ib[n] for n in pk]].reshape(-1, 3)
    R, cP, cQ = kabsch(P, Q)
    fit = lambda X: (X.reshape(-1, 3) - cP) @ R.T + cQ
    pocket = float(np.sqrt(((fit(SA[[ia[n] for n in pk]]) - Q) ** 2).sum(1).mean()))
    TPa = TA[[ja[n] for n in com_t]]
    TPb = TB[[jb[n] for n in com_t]].reshape(-1, 3)
    tp = float(np.sqrt(((fit(TPa) - TPb) ** 2).sum(1).mean()))
    return len(pk), len(com_t), pocket, tp


res = []
print(f"{'구조':<7}{'사본':>5}{'쌍':>5}{'주머니':>8}{'TP잔기':>7}"
      f"{'주머니RMSD':>13}{'TP 바닥':>16}")
for pid in PAIRS:
    cs = copies(pid)
    vals, pks, npk, ntp = [], [], 0, 0
    for a, b in itertools.combinations(range(len(cs)), 2):
        r = pair_rmsd(cs[a], cs[b])
        if r is None:
            continue
        npk, ntp = r[0], r[1]
        pks.append(r[2]); vals.append(r[3])
    if not vals:
        res.append({'tag': pid, 'n_copy': len(cs), 'n_pair': 0,
                    'tp_floor_lo': None, 'tp_floor_hi': None,
                    'note': '독립 사본이 1개 — 바닥 측정 불가'})
        print(f"{pid.upper():<7}{len(cs):>5}{0:>5}{'—':>8}{'—':>7}{'—':>13}{'측정 불가':>16}")
        continue
    res.append({'tag': pid, 'n_copy': len(cs), 'n_pair': len(vals),
                'n_pocket': npk, 'n_tp': ntp,
                'pocket_lo': round(min(pks), 3), 'pocket_hi': round(max(pks), 3),
                'tp_floor_lo': round(min(vals), 3), 'tp_floor_hi': round(max(vals), 3)})
    print(f"{pid.upper():<7}{len(cs):>5}{len(vals):>5}{npk:>8}{ntp:>7}"
          f"{min(pks):6.2f}~{max(pks):<6.2f}{min(vals):7.2f}~{max(vals):<7.2f}")

json.dump(res, open('noise_floor_121.json', 'w'), ensure_ascii=False, indent=1)
print('\n저장: noise_floor_121.json')
