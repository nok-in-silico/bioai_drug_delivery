"""118단계 (1단계) 입력 생성 — 새 구조 3개의 참 서열 + 섞기 9건.

PAIRS 의 (껍질 사슬, TP 사슬) 은 117단계에서와 같은 방법으로 확인했다:
TP 의 모든 접촉이 한 껍질 사슬에만 간다 (4.5 A 기준, 100%).

산출:
  ref118/{8tk7,7s4q,6nj8}_ref.pdb   채점용 참조 복합체 (껍질 A + TP B)
  in118/*.fasta                      개별 입력
  cage_118.csv                       ColabFold 입력 (참 3 + 섞기 9 = 12건)

실행: cage/ 에서  python3 -I inputs/make_inputs_118.py
"""
import gemmi, random, os, csv

PAIRS = [('8tk7', 'B', 'E'),   # Mx T3  2.53 A
         ('7s4q', 'A', 'F'),   # Mx T3  3.12 A
         ('6nj8', 'B', 'E')]   # Qt T4  3.85 A
SEEDS = [1, 2, 3]
PDBDIR = 'pdb'

os.makedirs('ref118', exist_ok=True)
os.makedirs('in118', exist_ok=True)

rows, shuf_log = [], []

for tag, sh_ch, tp_ch in PAIRS:
    st = gemmi.read_structure(f'{PDBDIR}/{tag}.cif')
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    d = {c.name: c for c in st[0]}

    # 117단계 참조와 같은 규약: 껍질 = A, TP = B
    out = gemmi.Structure()
    out.add_model(gemmi.Model('1'))
    for name, newname in ((sh_ch, 'A'), (tp_ch, 'B')):
        ch = d[name].clone()
        ch.name = newname
        out[0].add_chain(ch)
    out.setup_entities()
    out.write_pdb(f'ref118/{tag}_ref.pdb')

    shell = gemmi.one_letter_code([r.name for r in d[sh_ch]]).upper()
    tp    = gemmi.one_letter_code([r.name for r in d[tp_ch]]).upper()

    # 참 서열
    open(f'in118/{tag}.fasta', 'w').write(f'>{tag}\n{shell}:{tp}\n')
    rows.append((f'{tag}_real', f'{shell}:{tp}'))

    # 섞기 대조군 — 껍질 고정, TP 순서만 섞음
    for s in SEEDS:
        r = random.Random(s)
        L = list(tp)
        for _ in range(100):           # 원본과 같아지는 경우 방지
            r.shuffle(L)
            if ''.join(L) != tp:
                break
        mixed = ''.join(L)
        assert sorted(mixed) == sorted(tp), '애너그램 검산 실패'
        open(f'in118/{tag}_shuf{s}.fasta', 'w').write(
            f'>{tag}_shuf{s}\n{shell}:{mixed}\n')
        rows.append((f'{tag}_shuf{s}', f'{shell}:{mixed}'))
        shuf_log.append((tag, s, tp, mixed))

with open('cage_118.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['id', 'sequence'])
    w.writerows(rows)

print(f"{'구조':<7}{'껍질':>6}{'TP':>5}  {'원본 TP':<14}")
for tag, sh_ch, tp_ch in PAIRS:
    sq = open(f'in118/{tag}.fasta').read().split('\n')[1].split(':')
    print(f'{tag:<7}{len(sq[0]):>6}{len(sq[1]):>5}  {sq[1]:<14}')
print()
print(f"{'구조':<7}{'시드':>4}  {'원본':<14}{'섞음':<14}")
for t, s, o, n in shuf_log:
    print(f'{t:<7}{s:>4}  {o:<14}{n:<14}')
print(f'\ncage_118.csv — {len(rows)}건')
