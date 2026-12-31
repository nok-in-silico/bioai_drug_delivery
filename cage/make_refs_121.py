"""121단계 정답지 만들기 — 새 T1 구조 4개.

껍질을 A, TP 를 B 로 바꾼 ref/<tag>_ref.pdb 를 쓴다 (117~120 과 같은 형식).

사본 고르는 규칙 (결과를 보기 전에 정한다):
  모델링된 TP 길이의 최빈값을 가진 사본 중 사슬 이름이 가장 앞선 것.
  (가장 긴 것이나 가장 좋아 보이는 것을 고르지 않는다 — 고르고 나서
   결과가 좋은 쪽을 집는 일을 막기 위해서다.)

빈칸 점검: 껍질·TP 의 잔기 번호가 끊기면 그대로 보고한다. 끊긴 채로
서열을 이어 붙이면 없는 서열을 모형에 주게 된다.

실행: cage/ 에서  python3 -I make_refs_121.py
"""
import gemmi, os
from collections import Counter

BB = ['N', 'CA', 'C', 'O']
PAIRS = {
    '9rzu': list(zip('ABCDE', '12345')),
    '9bkx': [('D','d'),('G','g'),('H','h'),('I','i'),('P','p'),
             ('Q','q'),('R','r'),('S','s'),('T','t')],
    '8u51': [('A','B')],
    '9e5e': [('A','B')],
}

os.makedirs('ref', exist_ok=True)


def modelled(chain):
    out = []
    for r in chain:
        a = {x.name: x for x in r}
        if all(n in a for n in BB):
            out.append((r.seqid.num,
                        gemmi.find_tabulated_residue(r.name).one_letter_code.upper()))
    return out


def gaps(res):
    return [(res[i][0], res[i+1][0]) for i in range(len(res) - 1)
            if res[i+1][0] != res[i][0] + 1]


for tag, pairs in PAIRS.items():
    st = gemmi.read_structure(f'pdb/{tag}.cif')
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    d = {c.name: c for c in st[0]}
    cand = [(sh, tp) for sh, tp in pairs if sh in d and tp in d]
    lens = Counter(len(modelled(d[tp])) for _, tp in cand)
    best_len = lens.most_common(1)[0][0]
    pick = sorted([p for p in cand if len(modelled(d[p[1]])) == best_len])[0]
    sh, tp = pick

    sres, tres = modelled(d[sh]), modelled(d[tp])
    sg, tg = gaps(sres), gaps(tres)
    print(f"{tag.upper()}  사본 {len(cand)}개, TP 길이 분포 {dict(lens)} -> 최빈 {best_len}")
    print(f"   고른 사본: 껍질 {sh} / TP {tp}   껍질 {len(sres)}잔기  TP {len(tres)}잔기")
    print(f"   껍질 빈칸 {len(sg)}군데" + (f" {sg}" if sg else "") +
          f"   TP 빈칸 {len(tg)}군데" + (f" {tg}" if tg else ""))

    out = gemmi.Structure()
    out.spacegroup_hm = 'P 1'
    m = gemmi.Model('1')
    for name, src in (('A', d[sh]), ('B', d[tp])):
        c = gemmi.Chain(name)
        for r in src:
            a = {x.name: x for x in r}
            if all(n in a for n in BB):
                c.add_residue(r)
        m.add_chain(c)
    out.add_model(m)
    out.setup_entities()
    out.write_pdb(f'ref/{tag}_ref.pdb')
    print(f"   -> ref/{tag}_ref.pdb")
