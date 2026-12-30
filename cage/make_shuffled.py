"""섞기 대조군 입력 — TP 잔기 순서를 섞는다. 껍질은 그대로.

PREREG_117 [누수 통제] (2) 의 입력을 만든다.
섞은 TP 가 참 TP 만큼 잘 맞으면, 모형이 서열을 읽은 것이 아니라
껍질의 주머니를 외운 것이다.
"""
import random, os

SEEDS = [1, 2, 3]
os.makedirs('in_shuf', exist_ok=True)
rows = []
for tag in ['3dkt','7oe2','7s2t']:
    shell, tp = open(f'in/{tag}.fasta').read().split('\n')[1].split(':')
    for s in SEEDS:
        r = random.Random(s); L = list(tp)
        for _ in range(100):               # 원본과 같아지는 경우 방지
            r.shuffle(L)
            if ''.join(L) != tp: break
        sh = ''.join(L)
        open(f'in_shuf/{tag}_shuf{s}.fasta','w').write(
            f'>{tag}_shuf{s}\n{shell}:{sh}\n')
        rows.append((tag, s, tp, sh))

print(f"{'구조':<7}{'시드':>4}  {'원본':<14}{'섞음':<14}")
for t,s,o,n in rows:
    print(f"{t:<7}{s:>4}  {o:<14}{n:<14}")
