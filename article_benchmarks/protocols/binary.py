#!/usr/bin/env python3
"""Replay selected binary direct-sweep settings on the archived inputs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
import json
import os
from pathlib import Path
from random import Random
import subprocess
import sys
from time import perf_counter_ns, process_time_ns

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1] / 'min_cw_gbd_q/src'))
from verify import DIRECT, EXACT, key, plan, records, reduce_binary, require

METHODS = (*DIRECT, *EXACT, 'gbd_old_c')


@lru_cache(maxsize=None)
def engine(method, path):
    if method == 'direct_python':
        from python_direct_cs import DirectCS
        return DirectCS()
    if method == 'direct_c':
        from native_direct_cs import DirectCS
        return DirectCS(path)
    if method == 'gbd_exact_c':
        from binary_all_collisions.oracle import BinaryAllCollisions
        return BinaryAllCollisions(path)
    if method == 'gbd_old_c':
        from c_bridge import load_c_library
        library, ok = load_c_library(path)
        if not ok:
            raise RuntimeError('cannot load legacy C GBD')
        return library


def legacy(engine, rows, n, s, t, budget, seed):
    from c_bridge import gbd_search_c
    rng = Random(seed)
    split = len(rows) // 2
    best, weight, scanned = None, n + 1, 0
    for attempt in range(1, budget + 1):
        S = sorted(rng.sample(range(n), s))
        keys = [sum(((r >> p) & 1) << j for j, p in enumerate(S)) for r in rows]
        hit, word, w, count = gbd_search_c(engine, rows[:split], keys[:split], rows[split:], keys[split:], n, s, t)
        scanned += count
        if word and w < weight:
            best, weight = word, w
        if hit and word and w <= t:
            break
    return best, None if best is None else weight, dict(attempts=attempt, right_scanned=scanned, threshold_hit=weight <= t)


def acm(path, rows, n):
    import resource
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    data = f'{len(rows)} {n}\n' + ''.join(f'{r:0{n}b}'[::-1] + '\n' for r in rows)
    r = subprocess.run([path], input=data, text=True, capture_output=True, check=True, timeout=300,
                       env={**os.environ, 'OMP_NUM_THREADS': '1'})
    fields, = (line.split() for line in r.stdout.splitlines() if line.startswith('RESULT '))
    _, w, bits = fields
    require(len(bits) == n and not set(bits) - set('01'), 'invalid ACM 994 word')
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    child_cpu = (after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime)
    return int(bits[::-1], 2), int(w), round(child_cpu * 1e9)


def run(job):
    method, path, code, a, T, mode, s, t = job
    eng = engine(method, path)
    rows = tuple(int(x, 16) for x in code['rows'])
    n = code['n']
    wall_start, cpu_start = perf_counter_ns(), process_time_ns()
    stats, children = {}, 0
    if method in DIRECT:
        r = eng.search(rows, n, threshold=t, max_attempts=T, seed=code['oracle_seed'], s=s, article=True, basis_mode=mode)
        word, weight = r.word, r.weight
        stats = dict(attempts=r.attempts, words_scanned=r.words_scanned, threshold_hit=r.threshold_hit)
    elif method == 'gbd_old_c':
        word, weight, stats = legacy(eng, rows, n, s, t, T, code['oracle_seed'])
    elif method == 'gbd_exact_c':
        r = eng.search(rows, n, ())
        word, weight = r.word, r.weight
        stats = dict(right_scanned=r.right_scanned, words_scanned=r.nonzero_collisions)
    else:
        word, weight, children = acm(path, rows, n)
        stats = dict(cpu_scope='parent+children')
    wall, cpu = perf_counter_ns() - wall_start, process_time_ns() - cpu_start + children
    pivots = {}
    for row in rows:
        reduced = reduce_binary(row, pivots)
        pivots[reduced.bit_length()] = reduced
    require(word is not None and 0 < word < (1 << n) and not reduce_binary(word, pivots)
            and word.bit_count() == weight, 'invalid result witness')
    return dict({k: v for k, v in code.items() if k != 'rows'}, method=method, alpha_pct=a, T=T, basis_mode=mode,
                s=s, t=t, wall_ns=wall, cpu_ns=cpu, weight=weight, word=format(word, 'x'), status='ok', **stats)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--method', choices=METHODS, nargs='+', default=['direct_python'])
    p.add_argument('--direct-library', type=Path)
    p.add_argument('--exact-library', type=Path)
    p.add_argument('--legacy-library', type=Path)
    p.add_argument('--acm', type=Path)
    p.add_argument('--k', nargs='+', type=int, default=[15])
    p.add_argument('--alpha-pct', nargs='+', type=int, default=[100])
    p.add_argument('--budget', nargs='+', type=int, default=[500])
    p.add_argument('--trials', type=int, default=1, help='first N trial IDs per dimension')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--full-grid', action='store_true', help='use all k, alphas, budgets and trial IDs; expensive')
    p.add_argument('--check', action='store_true', help='compare outputs/counters, not timings, against the archived run')
    args = p.parse_args()
    meta = plan('binary')
    ks, alphas, budgets, trials = (meta['k'], meta['alpha_pct'], meta['T'], meta['trials']) if args.full_grid else (
        args.k, args.alpha_pct, args.budget, args.trials)
    if not (set(ks) <= set(meta['k']) and set(alphas) <= set(meta['alpha_pct']) and set(budgets) <= set(meta['T']) and
            1 <= trials <= meta['trials'] and args.workers >= 1):
        p.error('select settings and trial counts within the archived grid')
    paths = dict(direct_c=args.direct_library, gbd_exact_c=args.exact_library,
                 gbd_old_c=args.legacy_library, acm994=args.acm, direct_python=None)
    for method in args.method:
        if method != 'direct_python':
            path = paths[method]
            if path is None or not path.is_file():
                p.error(f'{method} requires a corresponding local library or executable')
            paths[method] = str(path.resolve())
    params = {r['k']: (r['s'], r['dgv']) for r in meta['params']}
    jobs = []
    for code in records('binary-codes'):
        if code['k'] not in ks or code['trial'] > trials:
            continue
        k = code['k']
        for m in dict.fromkeys(args.method):
            if m in EXACT:
                jobs.append((m, paths[m], code, None, None, None, None, None))
                continue
            s, dgv = params[k]
            for a, T, mode in product(alphas, budgets, ('I', 'U') if m in DIRECT else (None,)):
                jobs.append((m, paths[m], code, a, T, mode, s if m in DIRECT else (k + 1) // 2, (a * dgv + 99) // 100))
    Random(20261128).shuffle(jobs)
    names = 'n k trial method alpha_pct T basis_mode'
    archived = {key(r, names): r for r in records('binary-runs')} if args.check else None

    def write(rows):
        for r in rows:
            if archived is not None:
                ident = key(r, names)
                a = archived[ident]
                checks = ('weight',) if r['method'] in EXACT else ('weight', 'word', 'attempts', 'threshold_hit',
                          'right_scanned' if r['method'] == 'gbd_old_c' else 'words_scanned')
                require(all(r[f] == a[f] for f in checks), ('binary archived result mismatch', ident))
            print(json.dumps(r), flush=True)

    if args.workers == 1:
        write(map(run, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            write(pool.map(run, jobs))


if __name__ == '__main__':
    main()
