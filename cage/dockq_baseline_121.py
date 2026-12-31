"""121단계 — 새 T1 네 구조의 복사 기준선을 DockQ 로 잰다 (점검표 13번).

PREREG_123 과 같은 방식을 121단계의 대상 넷(9RZU·9BKX·8U51·9E5E)에 적용한다.
dockq_baseline.py(117~120 의 여섯)와 쌍을 이루는 파일이다.
공여 구조의 TP 를 대상 구조로 옮겨 붙인 모델을 만들고 DockQ 로 잰다.

 (가) 정답지 껍질 + 옮긴 TP   — 공짜 방법의 상한
 (나) AF2 껍질 + 옮긴 TP      — AF2 의 TP 배치만 복사본으로 갈아끼운 것 (주 비교)

껍질 대응은 잔기 번호가 아니라 **서열 정렬**로 잡는다 (번호 체계가 구조마다
다르다 — 119단계에서 번호로 맞췄다가 한 칸 어긋났던 오류를 피한다).
중첩은 대상 주머니(TP CA 12 A 이내 껍질 잔기) 주사슬로만 한다.

AF2 껍질은 v121/ 의 참 서열 rank_001 을 쓴다. 9RZU 는 입력 껍질이 272잔기
(안쪽 빈칸 10개를 되살림)이므로 ref/9rzu_map.json 으로 정답지 길이에 맞춘다.

실행: cage/ 에서  python3 -I dockq_baseline_121.py
"""
import gemmi, numpy as np, glob, os, re, json, itertools
from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0
TAGS = ['3dkt','7oe2','8tk7','7s4q','7s2t','6nj8','9rzu','9bkx','8u51','9e5e']
TARGETS = ['9rzu','9bkx','8u51','9e5e']
WORK = 'tmp_baseline_121'
os.makedirs(WORK, exist_ok=True)


def read_ref(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    ch = {c.name: c for c in st[0]}
    long_ = max(st[0], key=len)
    short = [c for c in st[0] if c.name != long_.name and len(c) <= 20][0]
    return st, long_, short


def bb_of(chain):
    co, seq, res = [], [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            co.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            seq.append(gemmi.find_tabulated_residue(r.name).one_letter_code.upper())
            res.append(r)
    return np.array(co), ''.join(seq), res


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


def aligned_pairs(sa, sb):
    """서열 정렬 -> (a 색인, b 색인) 쌍 목록."""
    al = gemmi.align_string_sequences(list(sa), list(sb), [], gemmi.AlignmentScoring())
    pairs, i, j = [], 0, 0
    for n, op in re.findall(r'(\d+)([MID])', al.cigar_str()):
        n = int(n)
        if op == 'M':
            for k in range(n):
                pairs.append((i + k, j + k))
            i += n; j += n
        elif op == 'I':      # a 에만 있음
            i += n
        else:                # D: b 에만 있음
            j += n
    return pairs


REF = {t: read_ref(f'ref/{t}_ref.pdb') for t in TAGS}
BBC = {t: (bb_of(REF[t][1]), bb_of(REF[t][2])) for t in TAGS}

# AF2 참 예측 rank_001
AF2 = {}
for t in TAGS:
    hits = [p for p in glob.glob(f'v121/{t}_real_*rank_001*.pdb')]
    if not hits:
        hits = [p for p in glob.glob(f'allpred/{t}_*rank_001*.pdb') if '_shuf' not in p]
    if hits:
        AF2[t] = hits[0]


def write_model(path, shell_res, tp_res, tp_xform):
    st = gemmi.Structure(); st.spacegroup_hm = 'P 1'
    m = gemmi.Model('1')
    ca = gemmi.Chain('A')
    for r in shell_res:
        ca.add_residue(r)
    m.add_chain(ca)
    cb = gemmi.Chain('B')
    R, cP, cQ = tp_xform
    for r in tp_res:
        nr = gemmi.Residue(); nr.name = r.name; nr.seqid = r.seqid
        for a in r:
            na = gemmi.Atom(); na.name = a.name; na.element = a.element
            v = np.array([a.pos.x, a.pos.y, a.pos.z])
            w = (v - cP) @ R.T + cQ
            na.pos = gemmi.Position(*w)
            nr.add_atom(na)
        cb.add_residue(nr)
    m.add_chain(cb)
    st.add_model(m); st.setup_entities()
    st.write_pdb(path)


def dockq(model_path, tag):
    res, _ = run_on_all_native_interfaces(load_PDB(model_path),
                                          load_PDB(f'ref/{tag}_ref.pdb'),
                                          chain_map={'A': 'A', 'B': 'B'})
    if not res:
        return None
    d = res[list(res)[0]]
    return round(float(d['DockQ']), 4), int(d.get('nat_correct', 0) or 0)


out = []
for tgt in TARGETS:
    (tsh_co, tsh_seq, tsh_res), (ttp_co, ttp_seq, ttp_res) = BBC[tgt]
    # 대상 주머니 색인
    d = np.linalg.norm(tsh_co[:, 1, :][:, None, :] - ttp_co[:, 1, :][None, :, :], axis=2)
    pocket = set(np.where(d.min(1) < POCKET_CUT)[0].tolist())

    # AF2 껍질 좌표 (색인은 정답지와 1:1)
    af2_sh = None
    if tgt in AF2:
        pst = gemmi.read_structure(AF2[tgt]); pst.setup_entities()
        plong = max(pst[0], key=len)
        af2_sh = bb_of(plong)
        mp = f'ref/{tgt}_map.json'
        if os.path.exists(mp):
            idx = json.load(open(mp))['score_idx']
            if len(af2_sh[0]) == json.load(open(mp))['shell_len_input'] and len(idx) != len(af2_sh[0]):
                af2_sh = (af2_sh[0][idx], ''.join(af2_sh[1][i] for i in idx),
                          [af2_sh[2][i] for i in idx])

    for don in TAGS:
        if don == tgt:
            continue
        (dsh_co, dsh_seq, dsh_res), (dtp_co, dtp_seq, dtp_res) = BBC[don]
        pairs = [(i, j) for i, j in aligned_pairs(tsh_seq, dsh_seq) if i in pocket]
        if len(pairs) < 10:
            continue
        ti = [i for i, _ in pairs]; di = [j for _, j in pairs]

        for variant, shell_co, shell_res in (
                ('가_정답지껍질', tsh_co, tsh_res),
                ('나_AF2껍질', af2_sh[0] if af2_sh else None,
                 af2_sh[2] if af2_sh else None)):
            if shell_co is None:
                continue
            P = dsh_co[di].reshape(-1, 3)          # 공여 (움직일 것)
            Q = shell_co[ti].reshape(-1, 3)        # 대상 틀
            R, cP, cQ = kabsch(P, Q)
            p = f'{WORK}/{tgt}_{variant}_{don}.pdb'
            write_model(p, shell_res, dtp_res, (R, cP, cQ))
            r = dockq(p, tgt)
            if r:
                out.append({'target': tgt, 'donor': don, 'variant': variant,
                            'DockQ': r[0], 'n_pocket_pair': len(pairs)})

json.dump(out, open('score_121_baseline.json', 'w'), ensure_ascii=False, indent=1)
print(f'{len(out)}건 계산 -> score_121_baseline.json')
