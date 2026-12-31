"""124단계 입력 생성 — 강제 표집 (드롭아웃), 참 서열 10건.

PREREG_124 기준. 섞기 대조는 넣지 않는다 — 이 단계는 복사 대비만 묻는다.

입력은 117~123 과 같은 방식으로 ref/*_ref.pdb 에서 코드로 읽는다.
9RZU 는 껍질 안쪽 빈칸(59~68)을 등록 서열에서 되살린 272잔기를 쓴다.
121단계와 **바이트까지 같은 서열**이어야 하므로, 이미 만들어 둔
ref/<tag>_map.json 과 대조해 검산한다.

실행: cage/ 에서  python3 -I inputs/make_inputs_124.py
"""
import gemmi, csv, json, os

BB = ['N', 'CA', 'C', 'O']
OLD6 = ['3dkt', '7oe2', '7s2t', '8tk7', '7s4q', '6nj8']
NEW4 = ['9rzu', '9bkx', '8u51', '9e5e']
TAGS = OLD6 + NEW4


def one(n):
    return gemmi.find_tabulated_residue(n).one_letter_code.upper()


def modelled(ch):
    out = []
    for r in ch:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append((r.seqid.num, one(r.name)))
    return out


def shell_input(tag):
    """121단계와 같은 규칙: 안쪽 빈칸만 등록 서열에서 되살린다."""
    ref = gemmi.read_structure(f'ref/{tag}_ref.pdb')
    ref.setup_entities()
    res = modelled(ref[0]['A'])
    first, last = res[0][0], res[-1][0]
    have = dict(res)
    if last - first + 1 == len(res):
        return ''.join(c for _, c in res), len(res), 0

    src = gemmi.read_structure(f'pdb/{tag}.cif')
    src.setup_entities()
    seqres = None
    for e in src.entities:
        if e.polymer_type == gemmi.PolymerType.PeptideL and len(e.full_sequence) > 200:
            seqres = e.full_sequence
            break
    seq = []
    for n in range(first, last + 1):
        if n in have:
            seq.append(have[n])
        else:
            if seqres is None or n > len(seqres):
                raise SystemExit(f'{tag}: {n}번 잔기를 등록 서열에서 못 찾음')
            seq.append(one(seqres[n - 1]))
    return ''.join(seq), len(res), len(seq) - len(res)


def tp_seq(tag):
    ref = gemmi.read_structure(f'ref/{tag}_ref.pdb')
    ref.setup_entities()
    res = modelled(ref[0]['B'])
    if [n for i, (n, _) in enumerate(res[:-1]) if res[i + 1][0] != n + 1]:
        raise SystemExit(f'{tag}: TP 에 빈칸이 있다')
    return ''.join(c for _, c in res)


rows, report = [], []
for t in TAGS:
    sh, n_mod, filled = shell_input(t)
    tp = tp_seq(t)
    # 대응표가 있으면 입력 길이가 일치하는지 검산한다
    mp = f'ref/{t}_map.json'
    if os.path.exists(mp):
        d = json.load(open(mp))
        if d['shell_len_input'] != len(sh):
            raise SystemExit(f'{t}: 입력 껍질 길이 {len(sh)} 가 대응표 '
                             f'{d["shell_len_input"]} 와 다르다')
    rows.append((f'{t}_drop', f'{sh}:{tp}'))
    report.append((t, len(sh), n_mod, filled, tp))

with open('cage_124.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n')      # \r\n 금지 (121단계에서 잡은 것)
    w.writerow(['id', 'sequence'])
    w.writerows(rows)

print(f"{'구조':7}{'입력껍질':>8}{'모델링':>8}{'되살림':>8}{'TP':>5}  TP서열")
for t, Li, nm, fl, tp in report:
    print(f'{t.upper():7}{Li:>8}{nm:>8}{fl:>8}{len(tp):>5}  {tp}')
print(f'\ncage_124.csv — {len(rows)}건 (참만, 섞기 없음)')
