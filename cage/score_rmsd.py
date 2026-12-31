"""117단계 채점 — 예측 복합체의 TP 주사슬 RMSD.

PREREG_117 [측정] 기준:
  껍질을 참조 껍질에 중첩한 뒤, 그 좌표계에서 TP 주사슬 RMSD 를 잰다.
  TP 는 따로 중첩하지 않는다.

사용: python3 score_rmsd.py <예측.pdb> <참조태그>
      python3 score_rmsd.py --batch <예측디렉터리>
"""
import gemmi, numpy as np, sys, glob, os, re, json

BB = ['N','CA','C','O']
PASS, COND, POCKET = 2.2, 5.0, 10.0      # PREREG_117 [합격 기준]
TAGS = ('3dkt','7oe2','7s2t','8tk7','7s4q','6nj8')   # 117 + 118단계

def bb_coords(chain):
    """주사슬 좌표를 잔기 순서대로. 네 원자가 다 있는 잔기만."""
    out, resn = [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            resn.append(r.name)
    return np.array(out), resn

def load(path):
    st = gemmi.read_structure(path)
    st.setup_entities(); st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    m = st[0]
    chains = [c for c in m]
    long_ = max(chains, key=lambda c: len(c))
    short = [c for c in chains if c.name != long_.name and len(c) <= 20]
    if not short:
        raise SystemExit(f'{path}: TP 사슬을 못 찾음 '
                         f'(사슬 {[(c.name, len(c)) for c in chains]})')
    return bb_coords(long_), bb_coords(short[0])

def kabsch(P, Q):
    """P 를 Q 에 맞추는 회전·평행이동."""
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, cP, cQ

def score(pred_path, tag):
    (ps, _), (pt, _) = load(pred_path)
    (rs, _), (rt, _) = load(f'ref/{tag}_ref.pdb')

    if len(ps) != len(rs):
        raise SystemExit(f'{pred_path}: 껍질 잔기 수 불일치 '
                         f'예측 {len(ps)} vs 참조 {len(rs)} — 입력 서열 확인')
    if len(pt) != len(rt):
        raise SystemExit(f'{pred_path}: TP 잔기 수 불일치 '
                         f'예측 {len(pt)} vs 참조 {len(rt)}')

    R, cP, cQ = kabsch(ps.reshape(-1,3), rs.reshape(-1,3))
    fit = lambda X: (X.reshape(-1,3) - cP) @ R.T + cQ

    shell_rmsd = float(np.sqrt(((fit(ps) - rs.reshape(-1,3))**2).sum(1).mean()))
    tp_fit = fit(pt)
    tp_rmsd = float(np.sqrt(((tp_fit - rt.reshape(-1,3))**2).sum(1).mean()))
    cdist = float(np.linalg.norm(tp_fit.mean(0) - rt.reshape(-1,3).mean(0)))

    if cdist > POCKET:    v = '실패 — 주머니 못 찾음'
    elif tp_rmsd <= PASS: v = '통과'
    elif tp_rmsd <= COND: v = '조건부 통과 — 레지스터 어긋남'
    else:                 v = '실패'
    return {'file': os.path.basename(pred_path), 'tag': tag,
            'shell_n': len(ps), 'tp_n': len(pt),
            'shell_rmsd': round(shell_rmsd,3), 'tp_rmsd': round(tp_rmsd,3),
            'centroid_dist': round(cdist,2), 'verdict': v}

if __name__ == '__main__':
    if sys.argv[1] == '--batch':
                outname = sys.argv[3] if len(sys.argv) > 3 else 'score_117.json'
        out = []
        for p in sorted(glob.glob(os.path.join(sys.argv[2], '*.pdb'))):
            m = re.match('(' + '|'.join(TAGS) + ')', os.path.basename(p))
            if not m:
                print(f'  건너뜀 (태그 못 읽음): {p}'); continue
            try: out.append(score(p, m.group(1)))
            except SystemExit as e: print(f'  오류: {e}')
        if out:
            print(f"{'파일':<34}{'껍질RMSD':>9}{'TP RMSD':>9}{'중심거리':>9}  판정")
            for r in out:
                print(f"{r['file']:<34}{r['shell_rmsd']:>9.2f}{r['tp_rmsd']:>9.2f}"
                      f"{r['centroid_dist']:>9.2f}  {r['verdict']}")
                        json.dump(out, open(outname,'w'),
                      ensure_ascii=False, indent=1)
            print(f'\n저장: {outname} ({len(out)}건)')
    else:
        print(json.dumps(score(sys.argv[1], sys.argv[2]),
                         ensure_ascii=False, indent=1))
