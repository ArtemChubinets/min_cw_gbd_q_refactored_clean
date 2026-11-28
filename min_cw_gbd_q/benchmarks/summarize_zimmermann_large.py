"""Generate the per-code comparison CSV from the large benchmark log."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

PARAMETERS = {3: 14, 4: 12, 5: 10, 7: 8}
SEEDS = (613, 827, 1051)
expected = {(q, 512, k, seed) for q, k in PARAMETERS.items() for seed in SEEDS}
raw = Path(sys.argv[1]).read_bytes()
text = raw.decode('utf-16' if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else 'utf-8-sig')
methods = {}
for line in text.splitlines():
    if not line.startswith('{'):
        continue
    data = json.loads(line)
    if data['event'] != 'result':
        continue
    key = tuple(data[f] for f in ('q', 'n', 'k', 'seed'))
    method = data['method']
    assert key in expected and (key, method) not in methods
    assert method in ('gray', 'bz') and data['weight'] > 0 and data['seconds'] > 0
    assert data['s'] == data['k'] // 2
    if method == 'gray':
        assert data['status'] == 'exact_subcode' and len(set(data['S'])) == data['s']
    else:
        assert data['status'] in ('exact_full', 'timeout_incumbent')
    methods[key, method] = data

columns = ('q', 'n', 'k', 's', 'rate', 'seed', 'subcode_dimension', 'gray_weight',
           'gray_seconds', 'bz_weight', 'bz_seconds', 'bz_status', 'weight_gray_minus_bz',
           'time_bz_over_gray', 'S')
counts = Counter()
with Path(sys.argv[2]).open('x', encoding='utf-8', newline='') as stream:
    w = csv.writer(stream)
    w.writerow(columns)
    for q, n, k, seed in sorted(expected):
        key = q, n, k, seed
        a, b = (methods.get((key, method)) for method in ('gray', 'bz'))
        gap = speedup = ''
        status = b['status'] if b is not None else 'not_completed'
        if a is not None and b is not None:
            gap = a['weight'] - b['weight']
            assert status != 'exact_full' or gap >= 0
            speedup = f"{b['seconds']/a['seconds']:.3f}"
            counts[status] += 1
            if status == 'exact_full' and gap == 0:
                counts['matched_full_minimum'] += 1
        row = (q, n, k, k//2, f'{k/n:.9f}', seed,
               a['dim'] if a else '', a['weight'] if a else '', f"{a['seconds']:.6f}" if a else '',
               b['weight'] if b else '', f"{b['seconds']:.6f}" if b else '', status, gap, speedup,
               ' '.join(map(str, a['S'])) if a else '')
        w.writerow(row)
        print(*row[:-1])
print(f'method_results={len(methods)}/{2*len(expected)} counts={dict(counts)}')
