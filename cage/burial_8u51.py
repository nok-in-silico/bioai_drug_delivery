"""2단계 공짜 기준선 — 8U51 TP 잔기의 매몰도로 변이체 적재량을 설명해 본다.

점검표 13번(싼 방법 기준선을 먼저 잰다)을 **실험 전에** 적용한 첫 사례다.
AF2 도 GPU 도 쓰지 않는다. 기탁 구조 하나만 쓴다.

재는 것
 ΔSASA   TP 잔기가 껍질과 붙으면서 가려지는 용매 접근 면적 (A^2)
 접촉수   TP 잔기 중원자 중 껍질 중원자와 4.5 A 이내인 쌍의 수

맞히려는 것 (Nat Commun 2024;15:2558 그림 5e, 원수치 Source Data)
 분류  변이체 20개 중 적재가 정확히 0 인 11 개를 골라내는가
 순위  0 이 아닌 9 개 안에서 적재량 순서를 맞히는가

주의 — 이 스크립트가 내는 수치는 전부 **사후**다. 문턱값도 지표(dmax/dsum)도
자료를 보고 골랐다. 그래서 빼고-맞히기(LOO) 값을 함께 낸다. 사전 등록한
예측이 아니다 (점검표 23번).

필요 파일
 ref/8u51_ref.pdb                     121단계에서 만든 정답지 (A=껍질, B=TP)
 <논문 Source Data xlsx 경로>          Nat Commun 2024 MOESM10, 시트 'Figure 5e'

실행: cage/ 에서  python3 -I burial_8u51.py <xlsx 경로>
"""
import sys, json, copy, warnings, statistics as st
warnings.filterwarnings('ignore')
import numpy as np
import openpyxl
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

REF = 'ref/8u51_ref.pdb'
WT22 = 'PGTKGESGSLNIGSLKKEVQDE'          # KpDyP C말단 331~352
OFF = 331

# 그림 5b 의 변이체 번호 -> 변이 내용. 대상 TP / Enc(껍질) 구분과 성질도 적는다.
MUT = {
     1: ('L340A', 'TP', '소수성'),            2: ('I342A', 'TP', '소수성'),
     3: ('L345A', 'TP', '소수성'),            4: ('L340A I342A', 'TP', '소수성'),
     5: ('L340A L345A', 'TP', '소수성'),      6: ('I342A L345A', 'TP', '소수성'),
     7: ('L340A I342A L345A', 'TP', '소수성'),
     8: ('K346A K347A', 'TP', '양이온'),
     9: ('G338A', 'TP', '유연'),             10: ('G343A', 'TP', '유연'),
    11: ('G338A G343A', 'TP', '유연'),
    12: ('N341A', 'TP', '수소결합'),          13: ('S339A', 'TP', '수소결합'),
    14: ('S344A', 'TP', '수소결합'),          15: ('S339A N341A', 'TP', '수소결합'),
    16: ('S339A S344A', 'TP', '수소결합'),    17: ('N341A S344A', 'TP', '수소결합'),
    18: ('S339A N341A S344A', 'TP', '수소결합'),
    19: ('K346A', 'TP', '양이온'),            20: ('K347A', 'TP', '양이온'),
    21: ('R34A', 'Enc', '수소결합'),          22: ('D38A', 'Enc', '염다리'),
    23: ('D229A', 'Enc', '수소결합'),         24: ('I230A', 'Enc', '수소결합'),
}
# 그림 5b 에 인쇄된 TP 서열. 위 변이 기술에서 재구성한 것과 대조해 검산한다.
FIG5B = {
     1: 'PGTKGESGSANIGSLKKEVQDE',  2: 'PGTKGESGSLNAGSLKKEVQDE',
     3: 'PGTKGESGSLNIGSAKKEVQDE',  4: 'PGTKGESGSANAGSLKKEVQDE',
     5: 'PGTKGESGSANIGSAKKEVQDE',  6: 'PGTKGESGSLNAGSAKKEVQDE',
     7: 'PGTKGESGSANAGSAKKEVQDE',  8: 'PGTKGESGSLNIGSLAAEVQDE',
     9: 'PGTKGESASLNIGSLKKEVQDE', 10: 'PGTKGESGSLNIASLKKEVQDE',
    11: 'PGTKGESASLNIASLKKEVQDE', 12: 'PGTKGESGSLAIGSLKKEVQDE',
    13: 'PGTKGESGALNIGSLKKEVQDE', 14: 'PGTKGESGSLNIGALKKEVQDE',
    15: 'PGTKGESGALAIGSLKKEVQDE', 16: 'PGTKGESGALNIGALKKEVQDE',
    17: 'PGTKGESGSLAIGALKKEVQDE', 18: 'PGTKGESGALAIGALKKEVQDE',
    19: 'PGTKGESGSLNIGSLAKEVQDE', 20: 'PGTKGESGSLNIGSLKAEVQDE',
}


def apply_mut(desc):
    s = list(WT22)
    for tok in desc.split():
        wt, pos, mt = tok[0], int(tok[1:-1]), tok[-1]
        if s[pos - OFF] != wt:
            raise SystemExit(f'{tok}: 야생형이 {s[pos - OFF]} 라서 안 맞음')
        s[pos - OFF] = mt
    return ''.join(s)


def ranks(x):
    s = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and x[s[j + 1]] == x[s[i]]:
            j += 1
        for k in range(i, j + 1):
            r[s[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spear(x, y):
    rx, ry = ranks(x), ranks(y)
    mx, my = st.mean(rx), st.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else float('nan')


def perm_p(x, y, n=200000, seed=0):
    import random
    random.seed(seed)
    obs = abs(spear(x, y))
    y2 = list(y)
    c = 0
    for _ in range(n):
        random.shuffle(y2)
        if abs(spear(x, y2)) >= obs - 1e-12:
            c += 1
    return (c + 1) / (n + 1)


def fit_thr(items, k):
    """0 인가 아닌가를 가장 많이 맞히는 문턱. 정확도로 고른다 (문턱값이 아니라)."""
    return max(((t, sum((r[k] >= t) == r['zero'] for r in items))
                for t in sorted({round(r[k], 1) for r in items})),
               key=lambda a: a[1])[0]


# ---------------------------------------------------------------- 1. 매몰도
p = PDBParser(QUIET=True)
cx = p.get_structure('cx', REF)[0]
sr = ShrakeRupley(probe_radius=1.40, n_points=960)

sr.compute(cx, level='R')
sasa_cx = {r.id[1]: r.sasa for r in cx['B']}

iso = p.get_structure('iso', REF)[0]
for cid in [c.id for c in iso if c.id != 'B']:
    iso.detach_child(cid)
sr.compute(iso, level='R')
sasa_free = {r.id[1]: r.sasa for r in iso['B']}

shell_at = np.array([a.coord for a in cx['A'].get_atoms() if a.element != 'H'])
B = {}
for r in cx['B']:
    n = r.id[1]
    at = np.array([a.coord for a in r if a.element != 'H'])
    d = np.linalg.norm(at[:, None, :] - shell_at[None, :, :], axis=2)
    f, c = sasa_free[n], sasa_cx[n]
    B[n] = dict(res=r.get_resname(), dsasa=f - c, rel=(f - c) / f if f else 0.0,
                ncontact=int((d < 4.5).sum()), dmin=float(d.min()))

print('8U51 TP 잔기별 매몰도 (껍질 1량체 기준)')
print(f"{'번호':>5} {'잔기':<5}{'ΔSASA':>9}{'매몰율':>8}{'접촉':>6}{'최단':>7}")
for n in sorted(B):
    b = B[n]
    print(f"{n:>5} {b['res']:<5}{b['dsasa']:9.1f}{b['rel'] * 100:7.0f}%"
          f"{b['ncontact']:6d}{b['dmin']:7.2f}")
print('주: K347 은 구조에 밀도가 없다. 아래에서 매몰도 0 으로 둔다.')


def dsasa(pos):
    return B[pos]['dsasa'] if pos in B else 0.0


def ncon(pos):
    return B[pos]['ncontact'] if pos in B else 0


# ---------------------------------------------------------------- 2. 적재량
xlsx = sys.argv[1] if len(sys.argv) > 1 else None
if not xlsx:
    raise SystemExit('\n사용법: python3 -I burial_8u51.py <Nat Commun Source Data xlsx>')
ws = openpyxl.load_workbook(xlsx, data_only=True)['Figure 5e']
rowv = {}
for row in ws.iter_rows(values_only=True):
    lab, vals = row[2], [c for c in row[4:7] if isinstance(c, (int, float))]
    if lab is not None and len(vals) == 3:
        rowv[str(lab).strip()] = vals

bad = [n for n in range(1, 21) if apply_mut(MUT[n][0]) != FIG5B[n]]
print(f'\n변이 기술 -> 서열 재구성 vs 그림 5b 인쇄 서열: 불일치 {len(bad)}개 {bad}')

tp = []
for n in range(1, 25):
    v = rowv[str(n)]
    m = st.mean(v)
    desc, kind, attr = MUT[n]
    pos = [int(t[1:-1]) for t in desc.split()]
    rec = dict(n=n, mut=desc, kind=kind, attr=attr, mean=m, sd=st.stdev(v),
               zero=(m == 0), pos=pos,
               dmax=max(dsasa(x) for x in pos), dsum=sum(dsasa(x) for x in pos),
               nmax=max(ncon(x) for x in pos))
    if kind == 'TP':
        tp.append(rec)

# ---------------------------------------------------------------- 3. 평가
s1 = sorted([r for r in tp if len(r['pos']) == 1], key=lambda r: -r['dmax'])
g = sorted([r for r in tp if not r['zero']], key=lambda r: -r['dmax'])
z = [r for r in tp if r['zero']]
print(f"\nTP 변이체 {len(tp)}개 : 완전소실 {len(z)}  눈금 {len(g)}")

print('\n[순위] 스피어만 (순열검정 20만 회)')
for nm, sub, k in [('단일 10개 dmax', s1, 'dmax'),
                   ('눈금  9개 dmax', g, 'dmax'),
                   ('눈금  9개 dsum', g, 'dsum')]:
    x = [r[k] for r in sub]
    y = [r['mean'] for r in sub]
    print(f'  {nm:<16} rho = {spear(x, y):+.3f}   p = {perm_p(x, y):.5f}')

print('\n[분류] 0 인가 아닌가 — 20개')
for k in ['dmax', 'dsum', 'nmax']:
    t = fit_thr(tp, k)
    acc = sum((r[k] >= t) == r['zero'] for r in tp)
    loo = sum(((r[k] >= fit_thr([x for j, x in enumerate(tp) if j != i], k)) == r['zero'])
              for i, r in enumerate(tp))
    print(f'  {k:<5} 문턱 {t:7.1f} -> 맞춘값 {acc}/20 ({acc / 20 * 100:.0f}%)   '
          f'빼고-맞히기 {loo}/20 ({loo / 20 * 100:.0f}%)')
print('  찍기 하한: 전부 0 이라고 찍기 11/20 (55%)')

RULE = {340, 342, 343, 345}
racc = sum((bool(set(r['pos']) & RULE)) == r['zero'] for r in tp)
print(f'\n  참고) 340·342·343·345 중 하나라도 건드리면 0 : {racc}/20 ({racc / 20 * 100:.0f}%)')
print('        이 네 잔기는 3·4개 조합을 전부 뒤져 고른 것이다. 사후다.')

t = fit_thr(tp, 'dmax')
print(f'\n[매몰도 문턱 {t:.1f} A^2 이 틀리는 곳 — AF2 가 메울 여지]')
for r in tp:
    if (r['dmax'] >= t) != r['zero']:
        print(f"  {r['mut']:<20} dmax {r['dmax']:6.1f}  dsum {r['dsum']:6.1f}  "
              f"실제 {r['mean']:5.1f}%")

json.dump({'burial': {str(k): v for k, v in B.items()}, 'variants': tp},
          open('burial_8u51_out.json', 'w'), ensure_ascii=False, indent=1)
print('\nburial_8u51_out.json 에 저장 (저장소에는 넣지 않는다 — 재생성된다)')
