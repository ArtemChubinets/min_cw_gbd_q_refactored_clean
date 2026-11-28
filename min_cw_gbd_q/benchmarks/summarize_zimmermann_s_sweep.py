"""Summarize the paired exact-oracle sweep without SageMath."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


path = Path(sys.argv[1])
raw = path.read_bytes()
text = raw.decode('utf-16' if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else 'utf-8-sig')
rows = []
skips = 0
for line in text.splitlines():
    if line.startswith('SKIP '):
        skips += 1
    if line.startswith('CASE '):
        fields = dict(token.split('=', 1) for token in line.split()[1:])
        rows.append({key: (float(value) if key.endswith('_ms') else int(value))
                     for key, value in fields.items()})

keys = ('q', 'n', 'k', 'seed')
index = {tuple(r[key] for key in keys) + (r['s'],): r for r in rows}
assert len(index) == len(rows)
groups = defaultdict(list)
for r in rows:
    groups[tuple(r[key] for key in ('q', 'n', 'k', 's'))].append(r)

print(f'passed={len(rows)} skipped={skips} groups={len(groups)} rank_deficient='
      f'{sum(r["d"] != r["k"] - r["s"] for r in rows)}')
with Path(sys.argv[2]).open('x', encoding='utf-8', newline='') as out:
    writer = csv.writer(out)
    writer.writerow(('q', 'n', 'k', 's', 's_over_k', 'cases', 'dim_min', 'dim_max',
                     'gray_ms', 'bz_ms', 'gray_over_bz', 'weight', 'weight_delta_vs_half',
                     'paired_vs_zero', 'weight_delta_vs_zero'))
    for (q, n, k, s), g in sorted(groups.items()):
        a, b = (median(r[key] for r in g) for key in ('gray_ms', 'bz_ms'))
        pairs = [(r, index.get((q, n, k, r['seed'], 0))) for r in g]
        dz = [r['weight'] - z['weight'] for r, z in pairs if z is not None]
        dh = [r['weight'] - index[(q, n, k, r['seed'], k // 2)]['weight'] for r in g]
        writer.writerow((q, n, k, s, f'{s/k:.4f}', len(g), min(r['d'] for r in g),
                         max(r['d'] for r in g), f'{a:.3f}', f'{b:.3f}', f'{a/b:.3f}',
                         median(r['weight'] for r in g), median(dh), len(dz), median(dz) if dz else ''))

for n in (40, 100):
    for k in (8, 12):
        for s in sorted({r['s'] for r in rows if r['n'] == n and r['k'] == k}):
            stats = []
            for q in (3, 4, 5, 7):
                g = groups.get((q, n, k, s), [])
                if not g:
                    stats.append('–')
                    continue
                a, b = (median(r[key] for r in g) for key in ('gray_ms', 'bz_ms'))
                dh = [r['weight'] - index[(q, n, k, r['seed'], k // 2)]['weight'] for r in g]
                stats.append(f'{a:.2f}/{b:.2f} ({a/b:.2f}x,{median(dh):+g}w,{len(g)})')
            print(n, k, s, '|', ' | '.join(stats))
