"""122단계 — 117~120 예측을 DockQ 로 다시 채점한다.

PREREG_122 기준. 임계값은 분야 표준을 그대로 쓴다 (0.23 / 0.49 / 0.80).
사슬 대응은 A-A, B-B 로 고정한다 (껍질 A, TP B 규약).

사용: python3 -I dockq_score.py <예측디렉터리> [출력.json]
"""
import sys, os, glob, re, json
from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

TAGS = ('3dkt', '7oe2', '7s2t', '8tk7', '7s4q', '6nj8',
        '9rzu', '9bkx', '8u51', '9e5e')
CHAIN_MAP = {'A': 'A', 'B': 'B'}


def grade(q):
    if q >= 0.80: return '고품질'
    if q >= 0.49: return '중간'
    if q >= 0.23: return '허용'
    return '불량'


def score(pred_path, tag):
    model = load_PDB(pred_path)
    native = load_PDB(f'ref/{tag}_ref.pdb')
    res, _ = run_on_all_native_interfaces(model, native, chain_map=CHAIN_MAP)
    if not res:
        raise SystemExit(f'{pred_path}: 계면을 못 찾음')
    k = list(res)[0]
    d = res[k]
    return {'file': os.path.basename(pred_path), 'tag': tag,
            'DockQ': round(float(d['DockQ']), 4),
            'fnat': round(float(d['fnat']), 4),
            'irms': round(float(d['iRMSD']), 3),
            'Lrms': round(float(d['LRMSD']), 3),
            'grade': grade(float(d['DockQ']))}


if __name__ == '__main__':
    d = sys.argv[1]
    out_name = sys.argv[2] if len(sys.argv) > 2 else 'dockq.json'
    out, fail = [], []
    for p in sorted(glob.glob(os.path.join(d, '**', '*.pdb'), recursive=True)):
        m = re.match('(' + '|'.join(TAGS) + ')', os.path.basename(p))
        if not m:
            continue
        try:
            out.append(score(p, m.group(1)))
        except Exception as e:
            fail.append((os.path.basename(p), str(e)[:60]))
    json.dump(out, open(out_name, 'w'), ensure_ascii=False, indent=1)
    print(f'{d}: {len(out)}건 채점, 실패 {len(fail)}건 -> {out_name}')
    for f in fail[:5]:
        print('  실패:', f)
