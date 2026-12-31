"""120단계 입력 생성 — 시드 안정성 + 닻 절단 계열.

(가) cage_120_seeds.csv  참 서열 6건. --num-seeds 3 으로 돌린다.
(나) cage_120_trunc.csv  8TK7·7S4Q·7S2T 의 TP 를 N말단부터 한 잔기씩
     잘라 넣는다. 닻 TVGSLR 은 항상 남긴다. --num-seeds 1.

절단은 N말단만 한다. 119단계에서 틀린 쪽이 N말단 가변 구간이었기 때문이다.
C말단은 건드리지 않는다 (잘라 버리면 비교 대상이 사라진다).

실행: cage/ 에서  python3 -I inputs/make_inputs_120.py
"""
import gemmi, csv, os

BB = ['N', 'CA', 'C', 'O']
TAGS6 = ['3dkt', '7oe2', '7s2t', '8tk7', '7s4q', '6nj8']
TRUNC = ['8tk7', '7s4q', '7s2t']       # MxEnc 셋. 닻이 있고 가변 구간이 붙어 있다
ANCHOR = 'TVGSL'


def seqs(tag):
    st = gemmi.read_structure(f'ref/{tag}_ref.pdb')
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    out = {}
    for ch in ('A', 'B'):
        s = []
        for r in st[0][ch]:
            a = {x.name: x for x in r}
            if all(n in a for n in BB):
                s.append(gemmi.find_tabulated_residue(r.name).one_letter_code.upper())
        out[ch] = ''.join(s)
    return out['A'], out['B']


# (가) 시드 안정성 — 참 서열 6건
rows_seed = []
for t in TAGS6:
    sh, tp = seqs(t)
    rows_seed.append((f'{t}_s3', f'{sh}:{tp}'))

# (나) 닻 절단 계열
rows_tr = []
for t in TRUNC:
    sh, tp = seqs(t)
    i = tp.find(ANCHOR)
    assert i >= 0, f'{t}: 닻 없음 {tp}'
    for cut in range(0, i + 1):        # 0 = 전체, i = 닻부터
        sub = tp[cut:]
        rows_tr.append((f'{t}_t{cut}', f'{sh}:{sub}'))

for name, rows in [('cage_120_seeds.csv', rows_seed),
                   ('cage_120_trunc.csv', rows_tr)]:
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['id', 'sequence'])
        w.writerows(rows)

print('(가) cage_120_seeds.csv — 참 서열, --num-seeds 3')
for i, s in rows_seed:
    sh, tp = s.split(':')
    print(f'  {i:<10} 껍질 {len(sh)}  TP {len(tp):2d}  {tp:<14} 전체 {len(sh)+len(tp)}')
print(f'\n(나) cage_120_trunc.csv — 닻 절단, --num-seeds 1')
for i, s in rows_tr:
    sh, tp = s.split(':')
    print(f'  {i:<10} 껍질 {len(sh)}  TP {len(tp):2d}  {tp:<14} 전체 {len(sh)+len(tp)}')
print(f'\n합계: 시드 {len(rows_seed)}건(×3시드) + 절단 {len(rows_tr)}건')
