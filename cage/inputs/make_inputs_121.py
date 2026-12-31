"""121단계 입력 생성 — T1 계열 새 체계 4개 + 섞기 대조.

전수 조사(120단계 뒤)에서 T1 독립 체계가 2개 -> 6개로 늘었다. 그 중
3DKT(T. maritima)·7OE2(H. ochraceum)는 117~120 에서 이미 같은 설정으로
돌렸고 120단계에서 시드 안정이 확인되었으므로 다시 돌리지 않는다.
새로 넣는 4개만 돌린다:
    9RZU  R. rubrum
    9BKX  M. tuberculosis
    8U51  K. pneumoniae
    9E5E  E. coli

섞기 대조는 make_shuffled.py 와 같은 방식이다. random.Random(시드)로
TP 잔기 순서만 섞고 껍질은 그대로 둔다. 시드 1·2·3.

[빈칸 처리]
9RZU 껍질은 59~68번 잔기가 모델에 없다 (그 단백질의 무질서한 고리라
같은 단백질의 모든 등록 구조에 똑같이 빠져 있다). 모델링된 잔기만
이어 붙이면 없는 서열을 모형에 주게 되므로, 안쪽 빈칸만 등록 서열
(SEQRES)에서 되살린다. 양 끝의 모델 안 된 잔기는 더하지 않는다
(정답지가 없는 자리를 모형에 맞히라고 시키는 꼴이기 때문).
되살린 자리는 채점에서 뺀다. 그 대응표를 ref/<tag>_map.json 에 적는다.

실행: cage/ 에서  python3 -I inputs/make_inputs_121.py
"""
import gemmi, csv, json, random, os

BB = ['N', 'CA', 'C', 'O']
TAGS = ['9rzu', '9bkx', '8u51', '9e5e']
SEEDS = [1, 2, 3]


def one(name):
    return gemmi.find_tabulated_residue(name).one_letter_code.upper()


def modelled(chain):
    out = []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append((r.seqid.num, one(r.name)))
    return out


def shell_input(tag):
    """껍질 입력 서열과 '모델링된 잔기가 입력의 몇 번째인지' 대응표."""
    ref = gemmi.read_structure(f'ref/{tag}_ref.pdb')
    ref.setup_entities()
    res = modelled(ref[0]['A'])
    first, last = res[0][0], res[-1][0]
    have = dict(res)

    src = gemmi.read_structure(f'pdb/{tag}.cif')
    src.setup_entities()
    seqres = None
    for e in src.entities:
        if e.polymer_type == gemmi.PolymerType.PeptideL and len(e.full_sequence) > 200:
            seqres = e.full_sequence
            break

    seq, idx = [], []
    for n in range(first, last + 1):
        if n in have:
            idx.append(len(seq))
            seq.append(have[n])
        else:
            if seqres is None or n > len(seqres):
                raise SystemExit(f'{tag}: {n}번 잔기를 등록 서열에서 못 찾음')
            seq.append(one(seqres[n - 1]))
    return ''.join(seq), idx, len(res)


def tp_seq(tag):
    ref = gemmi.read_structure(f'ref/{tag}_ref.pdb')
    ref.setup_entities()
    res = modelled(ref[0]['B'])
    if [n for i, (n, _) in enumerate(res[:-1]) if res[i + 1][0] != n + 1]:
        raise SystemExit(f'{tag}: TP 에 빈칸이 있다 — 손으로 봐야 함')
    return ''.join(c for _, c in res)


rows, report = [], []
for tag in TAGS:
    sh, idx, n_mod = shell_input(tag)
    tp = tp_seq(tag)
    filled = len(sh) - n_mod
    json.dump({'tag': tag, 'shell_len_input': len(sh),
               'shell_len_modelled': n_mod, 'filled': filled,
               'score_idx': idx}, open(f'ref/{tag}_map.json', 'w'))
    rows.append((f'{tag}_real', f'{sh}:{tp}'))
    for s in SEEDS:
        r = random.Random(s)
        L = list(tp)
        for _ in range(100):
            r.shuffle(L)
            if ''.join(L) != tp:
                break
        rows.append((f'{tag}_shuf{s}', f'{sh}:{"".join(L)}'))
    report.append((tag, len(sh), n_mod, filled, len(tp), tp))

with open('cage_121.csv', 'w', newline='') as f:
    # csv 기본 줄끝은 \r\n 이다. TP 서열 뒤에 \r 이 붙어 읽는 쪽이 잘못
    # 자르면 없는 잔기를 넣게 되므로 \n 으로 못 박는다.
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['id', 'sequence'])
    w.writerows(rows)

print(f"{'구조':<7}{'입력껍질':>8}{'모델링':>8}{'되살림':>8}{'TP':>5}  TP서열")
for tag, Li, nm, fl, Lt, tp in report:
    print(f'{tag.upper():<7}{Li:>8}{nm:>8}{fl:>8}{Lt:>5}  {tp}')
print(f'\ncage_121.csv — {len(rows)}건 (참 4 + 섞기 12)')
