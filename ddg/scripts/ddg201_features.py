"""L3-S 특징 추출. 적합 전에 특징 집합을 여기서 확정하고 이후 추가하지 않는다.

확정 특징 (6개):
  f1  단일합                      (L2G 에서 이어받음)
  f2  두 자리 CA-CA 거리 (A)
  f3  두 자리 상대 SASA 중 작은 값  (더 묻힌 쪽)
  f4  두 자리 상대 SASA 중 큰 값
  f5  접촉 여부 (중원자 최소거리 < 4.5 A)
  f6  서열상 위치 차이 |i-j|

매핑: target_seq <-> 구조 사슬을 gemmi 정렬로 잇고, 정렬에서 인덱스 대응표를 만든다.
"""

# --- 경로 (맥 이식: /home/claude/... 하드코딩을 환경변수로 바꿈) ---
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_REPO = _os.path.dirname(_os.path.dirname(_HERE))          # ddg/scripts -> ddg -> 저장소
PGYM = _os.environ.get("DDG201_PGYM", _os.path.expanduser("~/data/ProteinGym"))
PARQUET = _os.environ.get("DDG201_PARQUET", _os.path.expanduser("~/data/pg_data"))
PDBD = _os.environ.get("DDG201_PDB", _os.path.join(_REPO, "ddg", "work", "pdb201"))
DATA = _os.path.join(_REPO, "ddg", "data")
REF = _os.path.join(PGYM, "reference_files", "DMS_substitutions.csv")
PARQUET_GLOB = _os.path.join(PARQUET, "train-*.parquet")
# ---------------------------------------------------------------
import csv
import os
import re
import duckdb
import gemmi

MARGIN = 0.5

# Tien 2013 theoretical max ASA
MAXASA = {
    'A': 129, 'R': 274, 'N': 195, 'D': 193, 'C': 167, 'E': 223, 'Q': 225,
    'G': 104, 'H': 224, 'I': 197, 'L': 201, 'K': 236, 'M': 224, 'F': 240,
    'P': 159, 'S': 155, 'T': 172, 'W': 285, 'Y': 263, 'V': 174,
}

with open(REF, newline="", encoding="utf-8") as f:
    refrows = list(csv.DictReader(f))
ts = {r["DMS_id"]: r for r in refrows if "Tsuboyama" in r["first_author"]}

# --- eps 자료 (포함 규칙 적용) ---
con = duckdb.connect()
Q = "read_parquet('%s')" % PARQUET_GLOB
rows = con.execute(f"""
    SELECT DMS_id, mutant, DMS_score FROM {Q} WHERE DMS_id LIKE '%Tsuboyama%'
""").fetchall()
by = {}
for dms, mut, s in rows:
    by.setdefault(dms, {})[mut] = s


def quantile(v, q):
    if len(v) == 1:
        return v[0]
    pos = q * (len(v) - 1)
    lo = int(pos); hi = min(lo + 1, len(v) - 1); f = pos - lo
    return v[lo] * (1 - f) + v[hi] * f


# --- 구조 특징 ---
def structure_info(dms):
    """반환: (pos1based -> (relsasa, ca_coord, [heavy coords]))"""
    code = re.search(r"Tsuboyama_2023_([0-9A-Za-z]{4})", dms).group(1).upper()
    path = os.path.join(PDBD, code + ".cif")
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    tseq = ts[dms]["target_seq"].strip().upper()

    best = None
    for ch in st[0]:
        seq = gemmi.one_letter_code([r.name for r in ch]).upper()
        if len(seq) < 10:
            continue
        aln = gemmi.align_string_sequences(list(tseq), list(seq), [])
        if best is None or aln.calculate_identity() > best[0]:
            best = (aln.calculate_identity(), ch, seq, aln)
    if best is None:
        return None
    ident, chain, seq, aln = best

    # 정렬 문자열로 인덱스 대응
    a1, a2 = aln.formatted(tseq, seq).split("\n")[0], aln.formatted(tseq, seq).split("\n")[2]
    i = j = 0
    idxmap = {}
    for c1, c2 in zip(a1, a2):
        if c1 != "-" and c2 != "-":
            idxmap[i + 1] = j
        if c1 != "-":
            i += 1
        if c2 != "-":
            j += 1

    # 해당 사슬만 남긴 구조를 임시 PDB 로 쓰고 Bio.PDB 로 SASA
    ns = gemmi.Structure()
    ns.add_model(gemmi.Model("1"))
    ns[0].add_chain(chain.clone())
    ns.setup_entities()
    tmp = "/tmp/ddg201_chain.pdb"
    ns.write_pdb(tmp)

    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    parser = PDBParser(QUIET=True)
    bio = parser.get_structure("x", tmp)
    sr = ShrakeRupley()
    sr.compute(bio[0], level="R")
    bio_res = [r for r in bio[0].get_residues() if r.id[0] == " "]

    reslist = list(ns[0][0])
    out = {}
    for pos, jj in idxmap.items():
        if jj >= len(reslist) or jj >= len(bio_res):
            continue
        res = reslist[jj]
        aa = gemmi.find_tabulated_residue(res.name)
        one = aa.one_letter_code.upper() if aa else 'X'
        mx = MAXASA.get(one)
        rel = (bio_res[jj].sasa / mx) if mx else None
        ca = None
        heavy = []
        for at in res:
            heavy.append((at.pos.x, at.pos.y, at.pos.z))
            if at.name == "CA":
                ca = (at.pos.x, at.pos.y, at.pos.z)
        out[pos] = (rel, ca, heavy)
    return out


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


recs = []
failed = []
for dms, d in by.items():
    dbl = sorted(s for mut, s in d.items() if len(mut.split(":")) == 2)
    if not dbl:
        continue
    thr = quantile(dbl, 0.01) + MARGIN
    try:
        info = structure_info(dms)
    except Exception as e:
        failed.append((dms, "구조오류: %s" % str(e)[:60]))
        continue
    if not info:
        failed.append((dms, "사슬매칭실패"))
        continue
    nmiss = 0
    for mut, s in d.items():
        p = mut.split(":")
        if len(p) != 2 or not all(x in d for x in p):
            continue
        ssum = d[p[0]] + d[p[1]]
        if ssum < thr:
            continue
        try:
            i1 = int(p[0][1:-1]); i2 = int(p[1][1:-1])
        except ValueError:
            nmiss += 1; continue
        if i1 not in info or i2 not in info:
            nmiss += 1; continue
        r1, ca1, h1 = info[i1]
        r2, ca2, h2 = info[i2]
        if r1 is None or r2 is None or ca1 is None or ca2 is None:
            nmiss += 1; continue
        dca = dist(ca1, ca2)
        dmin = min(dist(x, y) for x in h1 for y in h2)
        recs.append((dms, ssum, dca, min(r1, r2), max(r1, r2),
                     1.0 if dmin < 4.5 else 0.0, abs(i1 - i2), s - ssum))
    if nmiss:
        failed.append((dms, "쌍 %d개 위치매핑 실패" % nmiss))

print("특징 뽑힌 쌍:", len(recs))
print("도메인:", len(set(r[0] for r in recs)))
if failed:
    print("문제:", len(failed))
    for dms, why in failed[:12]:
        print("  %-34s %s" % (dms.split("_Tsuboyama")[0], why))

with open(_os.path.join(DATA, "ddg201_feat.tsv"), "w", encoding="utf-8") as f:
    f.write("DMS_id\tssum\tdca\trsa_min\trsa_max\tcontact\tseqsep\teps\n")
    for r in recs:
        f.write("%s\t%.5f\t%.3f\t%.4f\t%.4f\t%.0f\t%d\t%.5f\n" % r)
print("저장:", _os.path.join(DATA, "ddg201_feat.tsv"))
