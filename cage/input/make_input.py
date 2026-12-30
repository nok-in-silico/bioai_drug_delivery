"""117·118단계 입력 생성 — PDB 에서 받아 CSV 까지 한 번에 만든다.

저장소에 서열 파일을 두지 않기 위한 스크립트. 원자료는 RCSB 에서 받는다.
실행: cage/ 에서  python3 inputs/make_inputs.py

2026-12-30 에 실제로 쓴 입력과 바이트 단위로 같은 결과가 나오는 것을 확인했다.

만드는 것:
  pdb/<id>.cif               내려받은 원본
  ref/<id>_ref.pdb           참조 복합체 (껍질 A + TP B)
  in/<id>.fasta              예측 입력
  in_shuf/<id>_shufN.fasta   섞기 대조군
  inputs/real_3.csv          본 예측 3건
  inputs/real_3_seeds.csv    시드 안정성용 (같은 3건, 태그만 다름)
  inputs/shuffled_9.csv      섞기 대조군 9건
"""
import os, random, urllib.request, gemmi

# (PDB ID, 껍질 사슬, TP 사슬) — 접촉 분석으로 확인한 짝
PAIRS = [('3dkt', 'A', 'K'), ('7oe2', 'A', '1'), ('7s2t', 'A', 'F')]
SEEDS = [1, 2, 3]

for d in ('pdb', 'ref', 'in', 'in_shuf', 'inputs'):
    os.makedirs(d, exist_ok=True)

def fetch(pid):
    p = f'pdb/{pid}.cif'
    if not os.path.exists(p):
        urllib.request.urlretrieve(
            f'https://files.rcsb.org/download/{pid.upper()}.cif', p)
    return p

seqs = {}
for pid, sh, tp in PAIRS:
    st = gemmi.read_structure(fetch(pid))
    st.setup_entities(); st.remove_ligands_and_waters()
    m = st[0]
    out = gemmi.Structure(); out.add_model(gemmi.Model('1'))
    s = {}
    for src_name, new_name in ((sh, 'A'), (tp, 'B')):
        src = m[src_name]; ch = gemmi.Chain(new_name)
        for r in src:
            ch.add_residue(r)
        out[0].add_chain(ch)
        s[new_name] = gemmi.one_letter_code(ch.get_polymer().extract_sequence())
    out.setup_entities()
    out.write_pdb(f'ref/{pid}_ref.pdb')
    seq = f"{s['A']}:{s['B']}"
    seqs[pid] = seq
    open(f'in/{pid}.fasta', 'w').write(f'>{pid}\n{seq}\n')
    print(f'{pid}: 껍질 {len(s["A"])} + TP {len(s["B"])} '
          f'= {len(s["A"])+len(s["B"])}잔기')

# 섞기 대조군 — 껍질 고정, TP 순서만 섞음
shuf = {}
for pid, _, _ in PAIRS:
    shell, tp = seqs[pid].split(':')
    for sd in SEEDS:
        r = random.Random(sd); L = list(tp)
        for _ in range(100):          # 원본과 같아지는 경우 방지
            r.shuffle(L)
            if ''.join(L) != tp:
                break
        s = ''.join(L)
        assert sorted(s) == sorted(tp) and s != tp
        shuf[f'{pid}_shuf{sd}'] = f'{shell}:{s}'
        open(f'in_shuf/{pid}_shuf{sd}.fasta', 'w').write(
            f'>{pid}_shuf{sd}\n{shell}:{s}\n')

def write_csv(path, rows):
    with open(path, 'w') as o:
        o.write('id,sequence\n')
        for i, s in rows:
            o.write(f'{i},{s}\n')
    print(f'  {path}  {len(rows)}건')

write_csv('inputs/real_3.csv',       [(p, seqs[p]) for p, _, _ in PAIRS])
write_csv('inputs/real_3_seeds.csv', [(p + '_s', seqs[p]) for p, _, _ in PAIRS])

# 순서는 2026-12-30 실행본과 같게 유지한다 (긴 것부터)
ORDER = ('7s2t', '7oe2', '3dkt')
write_csv('inputs/shuffled_9.csv',
          [(f'{p}_shuf{d}', shuf[f'{p}_shuf{d}'])
           for p in ORDER for d in SEEDS])
