"""복사(동형 전이) 기준선을 DockQ 로 잰다 — 매개변수판 (점검표 13번).

dockq_baseline.py(117~120 전용)와 dockq_baseline_121.py(121 전용)를 하나로 합친
것이다. 두 선행 파일은 각각 score_123_baseline.json · score_121_baseline.json 을
낸 코드 그대로 저장소에 남겨 둔다 (점검표 30번: 수치를 낸 코드를 바꿔치기하지
않는다). 새 비교는 이 파일로 한다.

방식은 PREREG_123 과 같다. 공여 구조의 TP 를 대상 구조로 옮겨 붙인 모델을
만들어 DockQ 로 잰다.

 (가) 정답지 껍질 + 옮긴 TP   — 공짜 방법의 상한
 (나) AF2 껍질 + 옮긴 TP      — AF2 의 TP 배치만 복사본으로 갈아끼운 것 (주 비교)

껍질 대응은 잔기 번호가 아니라 **서열 정렬**로 잡는다 (번호 체계가 구조마다
다르다 — 119단계에서 번호로 맞췄다가 한 칸 어긋났던 오류를 피한다).
중첩은 대상 주머니(TP CA 12 A 이내 껍질 잔기) 주사슬로만 한다.
입력 껍질이 정답지보다 길면 ref/<tag>_map.json 으로 줄인다 (9RZU 의 빈칸 10개).

**공여 풀을 바꾸면 기준선이 바뀐다.** 123단계는 공여가 6개뿐이어서 T1 대상의
기준선이 낮게 나왔다. 비교할 두 실행은 반드시 같은 --tags 로 돌린다.

사용:
  python3 -I dockq_baseline_run.py --pred 'v124/{t}_drop_*rank_001*.pdb' \
      --out score_124_baseline.json
  python3 -I dockq_baseline_run.py --pred 'v120seeds/{t}_s3_*rank_001*.pdb' \
      --targets 3dkt,7oe2,8tk7,7s4q,7s2t,6nj8 --out score_120fair_baseline.json
"""
import argparse, glob, json, os, re
import gemmi
import numpy as np
from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0
ALL = ['3dkt', '7oe2', '8tk7', '7s4q', '7s2t', '6nj8',
       '9rzu', '9bkx', '8u51', '9e5e']

ap = argparse.ArgumentParser()
ap.add_argument('--pred', required=True,
                help="예측 경로 틀. {t} 가 구조 태그로 바뀐다")
ap.add_argument('--tags', default=','.join(ALL), help='공여 풀 (쉼표 구분)')
ap.add_argument('--targets', default=None, help='대상 (기본: --tags 전부)')
ap.add_argument('--out', required=True)
ap.add_argument('--work', default=None)
a = ap.parse_args()

TAGS = a.tags.split(',')
TARGETS = a.targets.split(',') if a.targets else list(TAGS)
WORK = a.work or ('tmp_' + os.path.splitext(os.path.basename(a.out))[0])
os.makedirs(WORK, exist_ok=True)


def read_ref(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    long_ = max(st[0], key=len)
    short = [c for c in st[0] if c.name != long_.name and len(c) <= 25][0]
    return st, long_, short


def bb_of(chain):
    co, seq, res = [], [], []
    for r in chain:
        at = {x.name: x for x in r}
        if all(n in at for n in BB):
            co.append([[at[n].pos.x, at[n].pos.y, at[n].pos.z] for n in BB])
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
        elif op == 'I':
            i += n
        else:
            j += n
    return pairs


REF = {t: read_ref(f'ref/{t}_ref.pdb') for t in TAGS}
BBC = {t: (bb_of(REF[t][1]), bb_of(REF[t][2])) for t in TAGS}

AF2 = {}
for t in TAGS:
    hits = sorted(glob.glob(a.pred.format(t=t)))
    if hits:
        AF2[t] = hits[0]


def write_model(path, shell_res, tp_res, xform):
    st = gemmi.Structure(); st.spacegroup_hm = 'P 1'
    m = gemmi.Model('1')
    ca = gemmi.Chain('A')
    for r in shell_res:
        ca.add_residue(r)
    m.add_chain(ca)
    cb = gemmi.Chain('B')
    R, cP, cQ = xform
    for r in tp_res:
        nr = gemmi.Residue(); nr.name = r.name; nr.seqid = r.seqid
        for at in r:
            na = gemmi.Atom(); na.name = at.name; na.element = at.element
            v = np.array([at.pos.x, at.pos.y, at.pos.z])
            na.pos = gemmi.Position(*((v - cP) @ R.T + cQ))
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
    return round(float(res[list(res)[0]]['DockQ']), 4)


out = []
for tgt in TARGETS:
    (tsh_co, tsh_seq, tsh_res), (ttp_co, _, _) = BBC[tgt]
    d = np.linalg.norm(tsh_co[:, 1, :][:, None, :] - ttp_co[:, 1, :][None, :, :], axis=2)
    pocket = set(np.where(d.min(1) < POCKET_CUT)[0].tolist())

    af2_sh = None
    if tgt in AF2:
        pst = gemmi.read_structure(AF2[tgt]); pst.setup_entities()
        af2_sh = bb_of(max(pst[0], key=len))
        mp = f'ref/{tgt}_map.json'
        if os.path.exists(mp):
            m = json.load(open(mp))
            idx = m['score_idx']
            if len(af2_sh[0]) == m['shell_len_input'] and len(idx) != len(af2_sh[0]):
                af2_sh = (af2_sh[0][idx], ''.join(af2_sh[1][i] for i in idx),
                          [af2_sh[2][i] for i in idx])

    for don in TAGS:
        if don == tgt:
            continue
        (dsh_co, dsh_seq, _), (_, _, dtp_res) = BBC[don]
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
            R, cP, cQ = kabsch(dsh_co[di].reshape(-1, 3), shell_co[ti].reshape(-1, 3))
            p = f'{WORK}/{tgt}_{variant}_{don}.pdb'
            write_model(p, shell_res, dtp_res, (R, cP, cQ))
            q = dockq(p, tgt)
            if q is not None:
                out.append({'target': tgt, 'donor': don, 'variant': variant,
                            'DockQ': q, 'n_pocket_pair': len(pairs)})

json.dump(out, open(a.out, 'w'), ensure_ascii=False, indent=1)
print(f'{len(out)}건 계산 -> {a.out}  (공여 {len(TAGS)}개, 대상 {len(TARGETS)}개)')
