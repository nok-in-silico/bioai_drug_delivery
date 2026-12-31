"""정답지 자기 재현성 — 한 구조 안의 독립 사본끼리 TP RMSD.

PREREG_119 의 합격선을 예측 결과와 무관하게 정하기 위한 계산이다.
중첩은 PREREG_119 가 쓸 방식과 같다: 주머니(정답지에서 TP CA 로부터
12 A 안의 껍질 잔기) 주사슬로 맞춘 뒤 TP 주사슬 RMSD 를 잰다.

실행: python3 -I noise_floor.py
"""
import gemmi, numpy as np, itertools, json

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0

PAIRS = {                      # pid: [(껍질사슬, TP사슬), ...]  접촉으로 확인함
    '3dkt': list(zip('ABCDEFGHIJ', 'KLMNOPQRST')),
    '7oe2': list(zip('ABCDE', '12345')),
    '7s2t': [('A', 'F'), ('B', 'G'), ('C', 'H')],
    '8tk7': [('B', 'E'), ('A', 'D'), ('C', 'F')],
    '7s4q': [('A', 'F'), ('B', 'G'), ('C', 'H')],
    '6nj8': [('B', 'E'), ('C', 'F'), ('D', 'G')],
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
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


def copies(pid):
    st = gemmi.read_structure(f'pdb/{pid}.cif')
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    d = {c.name: c for c in st[0]}
    out = []
    for sh, tp in PAIRS[pid]:
        if sh not in d or tp not in d:
            continue
        out.append((bb(d[sh]), bb(d[tp])))
    return out


def pair_rmsd(A, B):
    """A 를 B 에 맞춘다. 주머니로 중첩, TP 로 측정."""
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
    # 주머니: B(참조) 에서 TP CA 로부터 12 A 안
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
print(f"{'구조':<7}{'사본':>5}{'쌍':>5}{'주머니잔기':>9}{'TP잔기':>7}"
      f"{'주머니 RMSD':>13}{'TP RMSD 바닥':>16}")
for pid in PAIRS:
    cs = copies(pid)
    vals, pks, npk, ntp = [], [], 0, 0
    for a, b in itertools.combinations(range(len(cs)), 2):
        r = pair_rmsd(cs[a], cs[b])
        if r is None:
            continue
        npk, ntp, pk, tp = r
        pks.append(pk)
        vals.append(tp)
    if not vals:
        continue
    lo, hi = min(vals), max(vals)
    res.append({'tag': pid, 'n_copies': len(cs), 'n_pairs': len(vals),
                'n_pocket': npk, 'n_tp': ntp,
                'pocket_lo': round(min(pks), 3), 'pocket_hi': round(max(pks), 3),
                'tp_floor_lo': round(lo, 3), 'tp_floor_hi': round(hi, 3),
                'tp_floor_median': round(float(np.median(vals)), 3)})
    print(f"{pid:<7}{len(cs):>5}{len(vals):>5}{npk:>9}{ntp:>7}"
          f"{min(pks):>7.2f}-{max(pks):<5.2f}{lo:>8.2f}-{hi:<7.2f}")

json.dump(res, open('noise_floor.json', 'w'), ensure_ascii=False, indent=1)
print('\n저장: noise_floor.json')
