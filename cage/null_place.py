"""TP 무작위 배치 기준선 — 신호가 없을 때 나오는 RMSD 분포.

PREREG_117 [기준선] 절의 수치를 내는 코드.
cage/ 에서 실행한다. ref/ 폴더가 있어야 한다.
"""
import gemmi, numpy as np, json

BB = {'N','CA','C','O'}
rng = np.random.default_rng(0)

def load(tag):
    st = gemmi.read_structure(f'ref/{tag}_ref.pdb'); st.setup_entities()
    m = st[0]
    sh = np.array([[a.pos.x,a.pos.y,a.pos.z] for r in m['A'] for a in r])
    tp = np.array([[a.pos.x,a.pos.y,a.pos.z] for r in m['B'] for a in r
                   if a.name in BB])
    return sh, tp

def rand_rot():
    """단위 사원수에서 뽑은 무작위 회전. 직교성·행렬식 검산 완료."""
    q = rng.normal(size=4); q /= np.linalg.norm(q); w,x,y,z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w),   2*(x*z+y*w)],
                     [2*(x*y+z*w),   1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w),   2*(y*z+x*w),   1-2*(x*x+y*y)]])

def run(tag, n=4000):
    sh, tp = load(tag)
    c_sh = sh.mean(0); tp0 = tp - tp.mean(0)
    out = []; tries = 0
    while len(out) < n and tries < n*60:
        tries += 1
        anchor = sh[rng.integers(len(sh))]
        normal = anchor - c_sh; nn = np.linalg.norm(normal)
        if nn < 1e-6: continue
        normal /= nn
        centre = anchor + normal*rng.uniform(4.0, 8.0)
        cand = tp0 @ rand_rot().T + centre
        d = np.linalg.norm(cand[:,None,:] - sh[None,:,:], axis=2)
        if d.min() < 2.5: continue                      # 껍질과 충돌
        if (d.min(axis=1) < 5.0).sum() < 2: continue    # 표면에서 떠 있음
        out.append(float(np.sqrt(((cand-tp)**2).sum(1).mean())))
    a = np.array(out)
    return {'tag': tag, 'n': len(a), 'tries': tries,
            'median': float(np.median(a)), 'p5': float(np.percentile(a,5)),
            'p1': float(np.percentile(a,1)),
            'min': float(a.min()), 'max': float(a.max())}

if __name__ == '__main__':
    res = [run(t) for t in ['3dkt','7oe2','7s2t']]
    json.dump(res, open('null_place.json','w'), indent=1)
    print(f"{'구조':<7}{'n':>6}{'중앙':>9}{'5분위':>9}{'1분위':>9}{'최소':>9}{'최대':>9}")
    for r in res:
        print(f"{r['tag']:<7}{r['n']:>6}{r['median']:>9.2f}{r['p5']:>9.2f}"
              f"{r['p1']:>9.2f}{r['min']:>9.2f}{r['max']:>9.2f}")
