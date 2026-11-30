#!/usr/bin/env python3
"""Read-only validation and summary of the published benchmark observations."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json
from math import isfinite
from pathlib import Path
import re
from statistics import mean, median

DATA = Path(__file__).resolve().parent / 'data'
EXACT = ('acm994', 'gbd_exact_c')
DIRECT = ('direct_c', 'direct_python')
MODES = ('first_hit', 'full_subcode')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def plan(name):
    return json.loads((DATA / f'{name}-plan.json').read_text(encoding='utf-8'))


def records(name):
    with gzip.open(DATA / f'{name}.jsonl.gz', 'rt', encoding='utf-8') as f:
        yield from map(json.loads, f)


def key(row, names):
    return tuple(row[n] for n in names.split())


def add(mapping, k, row):
    require(k not in mapping, ('duplicate', k))
    mapping[k] = row


def cover(rows, expected, label):
    actual = set(rows)
    require(actual == expected, (label, 'missing', len(expected - actual), 'unexpected', len(actual - expected)))


def digest(s):
    return isinstance(s, str) and re.fullmatch(r'[0-9a-f]{64}', s) is not None


def positive(x):
    return isfinite(x) and x > 0


def dist(xs):
    xs = list(xs)
    return {'mean': mean(xs), 'median': median(xs), 'min': min(xs), 'max': max(xs)}


def reduce_binary(x, pivots):
    while x and x.bit_length() in pivots:
        x ^= pivots[x.bit_length()]
    return x


def binary():
    p = plan('binary')
    params = {key(r, 'n k'): (r['s'], r['dgv']) for r in p['params']}
    cover(params, set(product(p['n'], p['k'])), 'binary parameters')
    codes, runs = {}, {}
    for row in records('binary-codes'):
        ident = key(row, 'n k trial')
        n, k, _ = ident
        words = [int(x, 16) for x in row['rows']]
        require(len(words) == k and all(0 < x < (1 << n) for x in words), ('binary generator', ident))
        encoded = b''.join(x.to_bytes((n + 7) // 8, 'little') for x in words)
        require(sha256(encoded).hexdigest() == row['basis_sha'], ('binary basis hash', ident))
        pivots = {}
        for x in words:
            x = reduce_binary(x, pivots)
            require(x != 0, ('binary rank', ident))
            pivots[x.bit_length()] = x
        add(codes, ident, (row, pivots))
    cover(codes, set(product(p['n'], p['k'], range(1, p['trials'] + 1))), 'binary codes')
    heur = [(a, T, m, mode) for a, T in product(p['alpha_pct'], p['T'])
            for m, mode in (*product(DIRECT, ('I', 'U')), ('gbd_old_c', None))]
    expected = {ident + (m, a, T, mode) for ident in codes for a, T, m, mode in heur}
    expected.update(ident + (m, None, None, None) for ident in codes for m in EXACT)
    for r in records('binary-runs'):
        label = key(r, 'n k trial method alpha_pct T basis_mode')
        require(label in expected, ('unexpected binary run', label))
        ident, n, k = label[:3], r['n'], r['k']
        code, pivots = codes[ident]
        m = r['method']
        require(key(r, 'basis_sha seed oracle_seed') == key(code, 'basis_sha seed oracle_seed'), ('binary pairing', label))
        require(r['status'] == 'ok' and positive(r['wall_ns']) and positive(r['cpu_ns']), ('binary status/timing', label))
        w = int(r['word'], 16)
        require(0 < w < (1 << n) and w.bit_count() == r['weight'] and not reduce_binary(w, pivots), ('binary witness', label))
        if m in EXACT:
            require(r['s'] is None and r['t'] is None, ('binary exact options', label))
            if m == 'acm994':
                require(r['cpu_scope'] == 'parent+children', ('ACM timing scope', label))
        else:
            s, dgv = params[(n, k)]
            require(r['s'] == ((k + 1) // 2 if m == 'gbd_old_c' else s) and
                    r['t'] == (r['alpha_pct'] * dgv + 99) // 100 and
                    1 <= r['attempts'] <= r['T'] and r['threshold_hit'] is (r['weight'] <= r['t']),
                    ('binary heuristic options', label))
        add(runs, label, r)
    cover(runs, expected, 'binary runs')
    groups = defaultdict(list)
    same_exact_word = 0
    parity = 0
    for ident in sorted(codes):
        acm, gbd = (runs[ident + (m, None, None, None)] for m in EXACT)
        optimum = gbd['weight']
        require(acm['weight'] == optimum, ('binary exact weight disagreement', ident))
        same_exact_word += acm['word'] == gbd['word']
        for m in EXACT:
            r = runs[ident + (m, None, None, None)]
            groups[(ident[1], m, None, None, None)].append((r, optimum, acm if m != 'acm994' else None))
        for a, T, m, mode in heur:
            r = runs[ident + (m, a, T, mode)]
            require(r['weight'] >= optimum, ('binary heuristic below optimum', ident, m, a, T, mode))
            ref = None
            if m == 'direct_c':
                ref = runs[ident + ('direct_python', a, T, mode)]
                fields = 'word weight attempts words_scanned threshold_hit'
                require(key(r, fields) == key(ref, fields), ('binary C/Python parity', ident, a, T, mode))
                parity += 1
            groups[(ident[1], m, a, T, mode)].append((r, optimum, ref))
    summaries = []
    for (k, m, a, T, mode), rows in sorted(groups.items()):
        times = [(r, ref) for r, _, ref in rows if ref is not None]
        summaries.append(dict(k=k, method=m, alpha_pct=a, T=T, basis_mode=mode,
                              count=len(rows), exact_hits=sum(r['weight'] == w for r, w, _ in rows),
                              threshold_hits=None if m in EXACT else sum(r['threshold_hit'] for r, _, _ in rows),
                              weight=dist(r['weight'] for r, _, _ in rows),
                              gap=dist(r['weight'] - w for r, w, _ in rows),
                              paired_acm_wall_speedup=None if m == 'acm994' else dist(
                                  runs[key(r, 'n k trial') + ('acm994', None, None, None)]['wall_ns'] / r['wall_ns']
                                  for r, _, _ in rows),
                              wall_ms=dist(r['wall_ns'] / 1e6 for r, _, _ in rows),
                              cpu_ms=dist(r['cpu_ns'] / 1e6 for r, _, _ in rows),
                              paired_ref=None if not times else times[0][1]['method'],
                              paired_wall_speedup=None if not times else dist(b['wall_ns'] / r['wall_ns'] for r, b in times),
                              paired_cpu_speedup=None if not times else dist(b['cpu_ns'] / r['cpu_ns'] for r, b in times)))
    pooled = Counter()
    for r in summaries:
        pooled[r['method'] + (':' + r['basis_mode'] if r['basis_mode'] else '')] += r['exact_hits']
    return dict(codes=len(codes), rows=len(runs), exact_weight_agreements=len(codes), same_exact_word=same_exact_word,
                c_python_parity=parity, pooled_exact_hits=dict(sorted(pooled.items())), by_setting=summaries)


def nonbinary_codes(jobs):
    """Verify the systematic matrices regenerated in Sage and prepare row multiplication."""
    matrices = {}
    exported = json.loads((DATA / 'nonbinary-codes.json').read_text(encoding='utf-8'))
    for r in exported:
        q, seed = ident = key(r, 'q seed')
        n, k = key(jobs[ident], 'n k')
        rows = r['rows']
        require(key(r, 'n k') == (n, k) and len(rows) == k and
                all(len(w) == n and all('0' <= c < str(q) for c in w) for w in rows), ('nonbinary generator', ident))
        G = [tuple(map(int, w)) for w in rows]
        require(all(g[:k] == tuple(int(i == j) for j in range(k)) for i, g in enumerate(G)), ('nonbinary systematic generator', ident))
        h = sha256(bytes(x for g in G for x in g)).hexdigest()
        require(h == r['matrix_sha256'], ('nonbinary generator digest', ident))
        add(matrices, ident, (h, G))
    cover(matrices, set(jobs), 'nonbinary matrices')
    return matrices


def in_systematic_span(w, G, q):
    word = tuple(map(int, w))
    coefficients = word[:len(G)]
    active = [(a, row) for a, row in zip(coefficients, G) if a]
    if q == 4:
        # Sage's integer representation uses the polynomial basis with x^2=x+1.
        table = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
        calc = [0] * len(word)
        for a, row in active:
            calc = [v ^ table[a][b] for v, b in zip(calc, row)]
        return tuple(calc) == word
    return all(sum(a * row[j] for a, row in active) % q == b for j, b in enumerate(word))


def nonbinary():
    p = plan('nonbinary')
    jobs = {key(j, 'q seed'): j for j in p['jobs']}
    require(len(jobs) == len(p['jobs']), 'duplicate nonbinary job')
    expected_cs = {ident + (i, a['alpha'], mode) for ident, j in jobs.items()
                   for i, a, mode in product(range(p['repeats']), j['alphas'], MODES)}
    expected_bz = {ident + (i,) for ident in jobs for i in range(p['repeats'])}
    opts = {ident + (a['alpha'],): (j['fixed_s'], a['t']) for ident, j in jobs.items() for a in j['alphas']}
    matrices = nonbinary_codes(jobs)
    cs, bz = {}, {}
    groups, bz_groups = defaultdict(list), defaultdict(list)
    for label, target in [('fixed-s', cs), ('bz', bz)]:
        for r in records('nonbinary-' + label):
            ident = key(r, 'q seed')
            q, seed = ident
            rep, n, k, w = key(r, 'repeat n k word')
            require(ident in jobs and (n, k) == key(jobs[ident], 'n k') and r['R'] == k / n, ('nonbinary input', ident))
            h, G = matrices[ident]
            require(r['matrix_sha256'] == h, ('nonbinary matrix pairing', ident))
            require(len(w) == n and all('0' <= c < str(q) for c in w) and
                    sum(c != '0' for c in w) == r['weight'] > 0 and positive(r['seconds']) and
                    in_systematic_span(w, G, q), ('nonbinary witness/timing', ident, rep))
            if label == 'bz':
                require(r['method'] == 'zimmermann' and r['status'] in ('exact_full', 'timeout_incumbent') and
                        r['revision'] == p['revision'], ('BZ status', ident, rep))
                add(target, ident + (rep,), r)
                bz_groups[q].append(r)
                continue
            a, mode = key(r, 'alpha method')
            s, t = opts[ident + (a,)]
            S = r['witness_S']
            rng_seed = int.from_bytes(sha256(f'{q}:{n}:{seed}:{rep}'.encode()).digest()[:8], 'big')
            require(r['s'] == s and r['t'] == t and r['T'] == 1000 and r['rng_seed'] == rng_seed and
                    1 <= r['attempts'] <= 1000 and r['candidates'] >= 1 and
                    r['threshold_hit'] is (r['weight'] <= t) and (r['threshold_hit'] or r['attempts'] == 1000) and
                    len(S) == len(set(S)) == s and all(0 <= i < n and w[i] == '0' for i in S),
                    ('nonbinary Direct-CS options/witness', ident, rep, a, mode))
            add(target, ident + (rep, a, mode), r)
            groups[(q, a, mode)].append(r)
    cover(cs, expected_cs, 'nonbinary Direct-CS runs')
    cover(bz, expected_bz, 'nonbinary BZ runs')
    require(len({h for h, _ in matrices.values()}) == len(matrices), 'duplicate nonbinary code hash')
    certified = {}
    for ident in jobs:
        ws = {bz[ident + (i,)]['weight'] for i in range(p['repeats']) if bz[ident + (i,)]['status'] == 'exact_full'}
        require(len(ws) <= 1, ('BZ exact disagreement', ident))
        if ws:
            certified[ident], = ws
    by_setting = []
    for (q, alpha, mode), rows in sorted(groups.items()):
        compared = [(r, certified[key(r, 'q seed')]) for r in rows if key(r, 'q seed') in certified]
        require(all(r['weight'] >= true for r, true in compared), ('Direct-CS below certified BZ', q, alpha, mode))
        by_setting.append(dict(q=q, alpha=alpha, method=mode, s=rows[0]['s'], t=rows[0]['t'], count=len(rows),
                               threshold_hits=sum(r['threshold_hit'] for r in rows),
                               exact_hits=sum(r['weight'] == true for r, true in compared), exact_compared=len(compared),
                               weight=dist(r['weight'] for r in rows), seconds=dist(r['seconds'] for r in rows)))
    bz_summary = [dict(q=q, count=len(rows), status=dict(sorted(Counter(r['status'] for r in rows).items())),
                       weight=dist(r['weight'] for r in rows), seconds=dist(r['seconds'] for r in rows))
                  for q, rows in sorted(bz_groups.items())]
    return dict(codes=len(jobs), direct_rows=len(cs), bz_rows=len(bz), certified_codes=len(certified),
                by_setting=by_setting, bz_by_field=bz_summary)


def deepbkz():
    p = plan('deepbkz')
    plan_keys = {key(j, 'seed beta method') for j in p['jobs']}
    expected = {(seed, beta, m) for seed, beta in product(p['seeds'], p['betas'])
                for m in (('direct_cs',) if beta == 30 else ('direct_cs', 'acm994'))}
    require(len(plan_keys) == len(p['jobs']), 'duplicate DeepBKZ job')
    cover(plan_keys, expected, 'DeepBKZ plan')
    runs, basis, groups = {}, {}, defaultdict(list)
    for r in records('deepbkz-runs'):
        label = key(r, 'seed beta method')
        seed, beta, method = label
        sha, w0 = key(r, 'basis_sha initial_w1')
        require(digest(sha) and (sha, w0) == basis.setdefault(seed, (sha, w0)), ('DeepBKZ seed basis', label))
        require(r['status'] == 'completed' and r['rank_ok'] is True and r['rowspace_ok'] is True and
                0 < r['final_w1'] <= w0 <= p['n'] and r['calls'] > 0 and r['cpu'] in p['cpus'] and
                0 < r['solver_seconds'] <= r['adapter_seconds'] <= r['elapsed_seconds'] and
                r['elapsed_seconds'] < float('inf'), ('DeepBKZ status/timing', label))
        if method == 'direct_cs':
            require(0 < r['s'] < r['initial_block_n'] <= p['n'] and 0 < r['initial_block_k'] <= beta and
                    0 < r['attempts'] <= p['config']['T'] * r['calls'] and
                    0 <= r['threshold_hits_on_last_attempt'] <= r['threshold_hits'] <= r['calls'],
                    ('DeepBKZ counters', label))
        add(runs, label, r)
        groups[(beta, method)].append(r)
    cover(runs, expected, 'DeepBKZ runs')
    measures = []
    for (b, m), rows in sorted(groups.items()):
        best = min(rows, key=lambda r: (r['final_w1'], r['elapsed_seconds'], r['seed']))
        measures.append(dict(beta=b, method=m, count=len(rows),
                             final_w1=dist(r['final_w1'] for r in rows),
                             seconds=dist(r['elapsed_seconds'] for r in rows),
                             oracle_seconds=dist(r['solver_seconds'] for r in rows),
                             best_weight_run=dict(weight=best['final_w1'], seed=best['seed'],
                                                  minutes=best['elapsed_seconds'] / 60)))
    pairs = []
    for b in p['betas']:
        if b == 30:
            continue  # cancelled ACM jobs are not observations or failed pairs
        dw, dt, d0 = [], [], []
        for seed in p['seeds']:
            direct, acm = (runs[seed, b, method] for method in ('direct_cs', 'acm994'))
            dw.append(direct['final_w1'] - acm['final_w1'])
            dt.append(direct['elapsed_seconds'] - acm['elapsed_seconds'])
            if direct['first_oracle_weight'] is not None:
                require(acm['first_oracle_weight'] is not None and direct['first_oracle_weight'] >= acm['first_oracle_weight'],
                        ('DeepBKZ first witness below exact minimum', seed, b))
                d0.append(direct['first_oracle_weight'] - acm['first_oracle_weight'])
        pairs.append(dict(beta=b, count=len(dw), delta_w1=dist(dw), delta_seconds=dist(dt),
                          weight_wins=[sum(x < 0 for x in dw), sum(x > 0 for x in dw), dw.count(0)],
                          time_wins=[sum(x < 0 for x in dt), sum(x > 0 for x in dt), dt.count(0)],
                          first_checked=len(d0), delta_first_weight=dist(d0) if d0 else None))
    return dict(rows=len(runs), pairs=sum(r['count'] for r in pairs), by_beta=measures, paired=pairs,
                exclusions=p['campaign_exclusions'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--section', choices=('all', 'binary', 'nonbinary', 'deepbkz'), default='all')
    parser.add_argument('--json', action='store_true', help='print all regenerated aggregates to stdout')
    args = parser.parse_args()
    checks = {'binary': binary, 'nonbinary': nonbinary, 'deepbkz': deepbkz}
    result = {label: check() for label, check in checks.items() if args.section in ('all', label)}
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
        return
    if 'binary' in result:
        b = result['binary']
        print(f"Binary: {b['rows']:,} runs, {b['exact_weight_agreements']} exact-weight agreements; "
              f"{b['c_python_parity']:,} C/Python matches")
    if 'nonbinary' in result:
        n = result['nonbinary']
        bz = Counter()
        for row in n['bz_by_field']:
            bz.update(row['status'])
        print(f"Nonbinary: {n['direct_rows']:,} fixed-s runs across {len(n['by_setting'])} settings; "
              f"BZ {bz['exact_full']} exact, {bz['timeout_incumbent']} timed out")
    if 'deepbkz' in result:
        d = result['deepbkz']
        b30, = (row for row in d['by_beta'] if row['beta'] == 30)
        w = b30['final_w1']
        best = b30['best_weight_run']
        print(f"DeepBKZ: {d['rows']} completed runs, {d['pairs']} checked pairs; beta=30 Direct-CS only: "
              f"{b30['count']} runs, final w1 mean {w['mean']:.3f}, median {w['median']:g}, "
              f"min {best['weight']} in {best['minutes']:.1f} min")
    print('PASS (archived observations; no solver or benchmark executed)')


if __name__ == '__main__':
    main()
