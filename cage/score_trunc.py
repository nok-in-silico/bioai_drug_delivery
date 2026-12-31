"""120단계 (나) 채점 — 닻 절단 계열.

PREREG_120 [측정] 기준:
  - 예측 TP 는 N말단만 잘렸으므로 정답지 TP 의 **뒤쪽 k 잔기**에 대응한다
  - 중첩은 PREREG_119 와 같다: 정답지 주머니(TP CA 12.0 A 이내 껍질 잔기) 주사슬
  - 세 가지를 따로 낸다
      닻 RMSD    : 보존 모티프 TVGSL 다섯 잔기만
      잔여 TP    : 그 예측에 들어간 TP 전체
      가변 잔기  : 닻 앞에 남아 있는 잔기들만 (전부 자르면 해당 없음)

절단되지 않은 입력(t0, 또는 117·118단계 예측)에 돌리면 '잔여 TP' 가
score_pocket.py 의 tp_rmsd 와 같아야 한다. --selftest 로 확인한다.

사용: python3 -I score_trunc.py --batch <예측디렉터리> [출력.json]
      python3 -I score_trunc.py --selftest <118단계 예측디렉터리>
"""
import gemmi, numpy as np, sys, glob, os, re, json

BB = ['N', 'CA', 'C', 'O']
POCKET_CUT = 12.0
MOTIF = 'TVGSL'
TAGS = ('3dkt', '7oe2', '7s2t', '8tk7', '7s4q', '6nj8')


def chain_bb(chain):
    out, seq = [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            seq.append(gemmi.find_tabulated_residue(r.name).one_letter_code.upper())
    return np.array(out), ''.join(seq)


def read(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    ch = [c for c in st[0]]
    long_ = max(ch, key=len)
    short = [c for c in ch if c.name != long_.name and len(c) <= 20]
    if not short:
        raise SystemExit(f'{path}: TP 사슬을 못 찾음')
    return chain_bb(long_), chain_bb(short[0])


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


def rmsd(A, B):
    return float(np.sqrt(((A.reshape(-1, 3) - B.reshape(-1, 3)) ** 2).sum(1).mean()))


REF = {}


def ref_of(tag):
    if tag not in REF:
        REF[tag] = read(f'ref/{tag}_ref.pdb')
    return REF[tag]


def score(pred_path, tag):
    (PS, pshell), (PT, ptp) = read(pred_path)
    (RS, rshell), (RT, rtp) = ref_of(tag)

    if len(PS) != len(RS):
        raise SystemExit(f'{pred_path}: 껍질 잔기 수 불일치 {len(PS)} vs {len(RS)}')
    if len(ptp) > len(rtp):
        raise SystemExit(f'{pred_path}: 예측 TP 가 정답지보다 길다 {len(ptp)} > {len(rtp)}')

    # N말단 절단이므로 예측 TP 는 정답지 TP 의 뒤쪽에 대응한다. 서열로 검산한다.
    off = len(rtp) - len(ptp)
    if rtp[off:] != ptp:
        raise SystemExit(f'{pred_path}: TP 서열이 정답지 뒤쪽과 다르다\n'
                         f'  예측 {ptp}\n  정답지 뒤쪽 {rtp[off:]}')

    # 주머니 중첩 (정답지 기준)
    near = np.linalg.norm(RS[:, 1, :][:, None, :] - RT[:, 1, :][None, :, :],
                          axis=2).min(1) < POCKET_CUT
    pk = np.where(near)[0]
    R, cP, cQ = kabsch(PS[pk].reshape(-1, 3), RS[pk].reshape(-1, 3))
    fit = lambda X: ((X.reshape(-1, 3) - cP) @ R.T + cQ).reshape(-1, 4, 3)

    pocket_rmsd = rmsd(fit(PS[pk]), RS[pk])
    A = fit(PT)
    B = RT[off:]
    tp_rmsd = rmsd(A, B)

    # 닻
    i_p = ptp.find(MOTIF)
    anchor = rmsd(A[i_p:i_p + len(MOTIF)], B[i_p:i_p + len(MOTIF)]) if i_p >= 0 else None
    # 닻 앞에 남은 가변 잔기
    var = rmsd(A[:i_p], B[:i_p]) if (i_p is not None and i_p > 0) else None

    return {'file': os.path.basename(pred_path), 'tag': tag,
            'tp_seq': ptp, 'n_tp': len(ptp), 'cut': off,
            'n_pocket': int(len(pk)),
            'pocket_rmsd': round(pocket_rmsd, 3),
            'tp_rmsd': round(tp_rmsd, 3),
            'anchor_rmsd': None if anchor is None else round(anchor, 3),
            'n_var': i_p if i_p and i_p > 0 else 0,
            'var_rmsd': None if var is None else round(var, 3)}


def run(folder, outname):
    """절단 계열만 채점한다. 예측 TP 가 정답지 TP 의 뒤쪽과 다르면 건너뛴다
    (섞기 예측은 절단이 아니므로 여기 대상이 아니다)."""
    out, skipped = [], []
    for p in sorted(glob.glob(os.path.join(folder, '**', '*.pdb'), recursive=True)):
        m = re.match('(' + '|'.join(TAGS) + ')', os.path.basename(p))
        if not m:
            continue
        try:
            out.append(score(p, m.group(1)))
        except SystemExit as e:
            if 'TP 서열이 정답지 뒤쪽과 다르다' in str(e):
                skipped.append(os.path.basename(p))
            else:
                print(f'  오류: {e}')
    if skipped:
        print(f'  건너뜀 {len(skipped)}건 — TP 가 정답지의 뒤쪽 조각이 아님 (섞기 등)')
    return out


if __name__ == '__main__':
    mode = sys.argv[1]
    folder = sys.argv[2]
    out = run(folder, None)
    if mode == '--selftest':
        import importlib.util
        spec = importlib.util.spec_from_file_location('sp', 'score_pocket.py')
        sp = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sp)
        bad = 0
        for r in out:
            ref = sp.score(os.path.join(folder, r['file']), r['tag'])
            if abs(ref['tp_rmsd'] - r['tp_rmsd']) > 0.002:
                print(f"  불일치 {r['file']}: {r['tp_rmsd']} vs {ref['tp_rmsd']}")
                bad += 1
        print(f"자기검산: {len(out)}건 중 {len(out)-bad}건이 score_pocket.py 와 일치")
        sys.exit(0 if bad == 0 else 1)

    outname = sys.argv[3] if len(sys.argv) > 3 else 'score_trunc.json'
    print(f"{'작업':<14}{'자른수':>6}{'TP':>4}{'서열':<14}"
          f"{'주머니':>7}{'잔여TP':>8}{'닻':>7}{'가변':>7}")
    for r in out:
        job = r['file'].split('_unrelaxed')[0]
        a = '   —  ' if r['anchor_rmsd'] is None else f"{r['anchor_rmsd']:7.2f}"
        v = '   —  ' if r['var_rmsd'] is None else f"{r['var_rmsd']:7.2f}"
        print(f"{job:<14}{r['cut']:>6}{r['n_tp']:>4} {r['tp_seq']:<14}"
              f"{r['pocket_rmsd']:>7.2f}{r['tp_rmsd']:>8.2f}{a}{v}")
    json.dump(out, open(outname, 'w'), ensure_ascii=False, indent=1)
    print(f'\n저장: {outname} ({len(out)}건)')
