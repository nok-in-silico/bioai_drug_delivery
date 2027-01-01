"""target_seq 가 받아온 구조의 어느 사슬에 대응되는지 확인하고,
변이 위치(1부터)를 구조 잔기로 매핑할 수 있는지 검증한다.
매핑 실패 도메인은 L3-S 에서 제외하고 그 사실을 기록한다.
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


try:
    import gemmi
except ImportError:
    print("gemmi 없음")
    raise SystemExit(1)

with open(REF, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
ts = [r for r in rows if "Tsuboyama" in r["first_author"]]

results = []
for r in ts:
    dms = r["DMS_id"]
    code = re.search(r"Tsuboyama_2023_([0-9A-Za-z]{4})", dms).group(1).upper()
    tseq = r["target_seq"].strip().upper()
    path = os.path.join(PDBD, code + ".cif")
    if not os.path.exists(path):
        results.append((dms, code, None, 0.0, 0, "파일없음"))
        continue
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    best = (None, -1.0, 0)
    if len(st) == 0:
        results.append((dms, code, None, 0.0, 0, "모델없음"))
        continue
    for ch in st[0]:
        seq = gemmi.one_letter_code([res.name for res in ch])
        seq = seq.upper()
        if len(seq) < 10:
            continue
        aln = gemmi.align_string_sequences(list(tseq), list(seq), [])
        ident = aln.calculate_identity()
        if ident > best[1]:
            best = (ch.name, ident, len(seq))
    note = "ok" if best[1] >= 90.0 else ("낮음" if best[1] >= 0 else "사슬없음")
    results.append((dms, code, best[0], best[1], best[2], note))

good = [x for x in results if x[5] == "ok"]
print("매핑 성공(동일성>=90%%): %d / %d" % (len(good), len(results)))
print()
bad = [x for x in results if x[5] != "ok"]
if bad:
    print("문제 있는 도메인 %d개:" % len(bad))
    for dms, code, ch, ident, L, note in sorted(bad, key=lambda x: x[3]):
        print("  %-34s %s 사슬=%-3s 동일성=%6.1f%% 사슬길이=%3d  %s" % (
            dms.split("_Tsuboyama")[0], code, ch, ident, L, note))
print()
idents = sorted(x[3] for x in results)
print("동일성 분포: 최소 %.1f%%  중앙 %.1f%%  최대 %.1f%%" % (
    idents[0], idents[len(idents) // 2], idents[-1]))

with open(_os.path.join(DATA, "ddg201_mapping.tsv"), "w", encoding="utf-8") as f:
    f.write("DMS_id\tpdb\tchain\tidentity\tchain_len\tnote\n")
    for x in results:
        f.write("%s\t%s\t%s\t%.2f\t%d\t%s\n" % (x[0], x[1], x[2], x[3], x[4], x[5]))
print("저장:", _os.path.join(DATA, "ddg201_mapping.tsv"))
