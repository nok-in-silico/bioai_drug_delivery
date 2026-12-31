"""119단계 채점 — 주머니 중첩 + 구조별 정답지 바닥.

PREREG_119 기준:
  (1) 중첩은 껍질 전체가 아니라 주머니로 한다.
      주머니 = 정답지에서 TP 의 어느 CA 로부터 12 A 안에 있는 껍질 잔기.
      껍질 전체로 맞추면 같은 단백질의 다른 입체 상태 차이(2.4~2.6 A)가
      TP 측정에 섞여 들어온다 (118단계에서 확인).
  (2) TP 는 따로 중첩하지 않는다. 117단계와 같다.
  (3) 절대 기준(2.2/5.0 A)은 그 구조의 정답지 바닥이 2.2 A 미만일 때만 쓴다.
      바닥 >= 2.2 A 인 구조는 '측정 불능'으로 적는다.
  (4) 바닥은 noise_floor.json 에서 읽는다 (예측과 무관하게 먼저 계산함).

사용: python3 -I score_pocket.py <예측.pdb> <참조태그>
      python3 -I score_pocket.py --batch <예측디렉터리> [출력.json]
"""
import gemmi, numpy as np, sys, glob, os, re, json

BB = ['N', 'CA', 'C', 'O']
PASS, COND, POCKET = 2.2, 5.0, 10.0          # PREREG_117 에서 그대로 가져옴
POCKET_CUT = 12.0                            # 주머니 반경 (A)
TAGS = ('3dkt', '7oe2', '7s2t', '8tk7', '7s4q', '6nj8',
        '9rzu', '9bkx', '8u51', '9e5e')          # 121단계에서 T1 넷 추가

FLOOR = {d['tag']: d for d in json.load(open('noise_floor.json'))}

if os.path.exists('noise_floor_121.json'):       # 새 구조의 바닥
    FLOOR.update({d['tag']: d for d in json.load(open('noise_floor_121.json'))})

def bb_coords(chain):
    out, resn = [], []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append([[a[n].pos.x, a[n].pos.y, a[n].pos.z] for n in BB])
            resn.append(r.name)
    return np.array(out), resn


def load(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    chains = [c for c in st[0]]
    long_ = max(chains, key=len)
    short = [c for c in chains if c.name != long_.name and len(c) <= 20]
    if not short:
        raise SystemExit(f'{path}: TP 사슬을 못 찾음 '
                         f'(사슬 {[(c.name, len(c)) for c in chains]})')
    return bb_coords(long_), bb_coords(short[0])


def kabsch(P, Q):
    cP, cQ = P.mean(0), Q.mean(0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    return Vt.T @ np.diag([1, 1, d]) @ U.T, cP, cQ


def pocket_mask(RS, RT):
    """정답지 기준 주머니 잔기 색인."""
    d = np.linalg.norm(RS[:, 1, :][:, None, :] - RT[:, 1, :][None, :, :], axis=2)
    return np.where(d.min(1) < POCKET_CUT)[0]


def verdict(tag, tp_rmsd, cdist):
    f = FLOOR[tag]
    hi = f['tp_floor_hi']
    if cdist > POCKET:
        return '실패 — 주머니 못 찾음', hi
    if hi is None:                  # 독립 사본이 1개뿐이라 바닥을 못 쟀다
        return '절대 합격선 없음 — 섞기 판정만 쓴다', hi
    if hi >= PASS:
        return f'측정 불능 — 정답지 바닥 {hi:.2f} A 가 합격선 이상', hi
    if tp_rmsd <= hi:
        return '통과 — 정답지 바닥과 구별 불가', hi
    if tp_rmsd <= PASS:
        return '통과', hi
    if tp_rmsd <= COND:
        return '조건부 통과 — 레지스터 어긋남', hi
    return '실패', hi

def shell_map(tag):
    """되살린 빈칸 자리를 채점에서 빼기 위한 대응표.

    ref/<tag>_map.json 이 있으면 '모델링된 잔기가 입력 서열의 몇 번째인지'를
    읽는다 (121단계 9RZU 처럼 안쪽 빈칸을 등록 서열에서 되살린 경우).
    없으면 None 을 돌려주고, 그때는 예전과 똑같이 전체를 쓴다.
    """
    p = f'ref/{tag}_map.json'
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return d['shell_len_input'], d['score_idx']
def score(pred_path, tag):
    (ps, _), (pt, _) = load(pred_path)
    (rs, _), (rt, _) = load(f'ref/{tag}_ref.pdb')
      mp = shell_map(tag)
    if mp is not None:
        n_in, m = mp
        if len(ps) != n_in:
            raise SystemExit(f'{pred_path}: 껍질 잔기 수가 대응표와 다름 '
                             f'예측 {len(ps)} vs 입력 {n_in}')
        ps = ps[m]
    if len(ps) != len(rs):
        raise SystemExit(f'{pred_path}: 껍질 잔기 수 불일치 '
                         f'예측 {len(ps)} vs 참조 {len(rs)}')
    if len(pt) != len(rt):
        raise SystemExit(f'{pred_path}: TP 잔기 수 불일치 '
                         f'예측 {len(pt)} vs 참조 {len(rt)}')
    pk = pocket_mask(rs, rt)
    R, cP, cQ = kabsch(ps[pk].reshape(-1, 3), rs[pk].reshape(-1, 3))
    fit = lambda X: (X.reshape(-1, 3) - cP) @ R.T + cQ

    pocket_rmsd = float(np.sqrt(((fit(ps[pk]) - rs[pk].reshape(-1, 3)) ** 2).sum(1).mean()))
    shell_rmsd = float(np.sqrt(((fit(ps) - rs.reshape(-1, 3)) ** 2).sum(1).mean()))
    tp_fit = fit(pt)
    tp_rmsd = float(np.sqrt(((tp_fit - rt.reshape(-1, 3)) ** 2).sum(1).mean()))
    cdist = float(np.linalg.norm(tp_fit.mean(0) - rt.reshape(-1, 3).mean(0)))

    v, hi = verdict(tag, tp_rmsd, cdist)
    return {'file': os.path.basename(pred_path), 'tag': tag,
            'n_pocket': int(len(pk)), 'tp_n': len(pt),
            'pocket_rmsd': round(pocket_rmsd, 3),
            'shell_rmsd': round(shell_rmsd, 3),
            'tp_rmsd': round(tp_rmsd, 3),
            'centroid_dist': round(cdist, 2),
            'floor_hi': hi, 'verdict': v}


if __name__ == '__main__':
    if sys.argv[1] == '--batch':
        outname = sys.argv[3] if len(sys.argv) > 3 else 'score_pocket.json'
        out = []
        for p in sorted(glob.glob(os.path.join(sys.argv[2], '**', '*.pdb'),
                                  recursive=True)):
            m = re.match('(' + '|'.join(TAGS) + ')', os.path.basename(p))
            if not m:
                continue
            try:
                out.append(score(p, m.group(1)))
            except SystemExit as e:
                print(f'  오류: {e}')
        if out:
            print(f"{'파일':<42}{'주머니':>7}{'껍질':>7}{'TP':>7}{'중심':>7}  판정")
            for r in out:
                print(f"{r['file'][:42]:<42}{r['pocket_rmsd']:>7.2f}"
                      f"{r['shell_rmsd']:>7.2f}{r['tp_rmsd']:>7.2f}"
                      f"{r['centroid_dist']:>7.2f}  {r['verdict']}")
            json.dump(out, open(outname, 'w'), ensure_ascii=False, indent=1)
            print(f'\n저장: {outname} ({len(out)}건)')
    else:
        print(json.dumps(score(sys.argv[1], sys.argv[2]), ensure_ascii=False, indent=1))
