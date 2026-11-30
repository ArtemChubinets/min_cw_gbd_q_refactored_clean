#!/usr/bin/env python3
"""Describe the final DeepBKZ scope or run a selected Sage worker in isolation."""
import argparse
from copy import copy
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter
from types import ModuleType

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE.parent))
from verify import key, plan, records, require

SOURCES = ('shared_cw', 'sepi', 'bkz_deep', 'bkz')


def load_reducer(repo, oracle):
    from sage import all as sage_all
    from sage.repl.load import load
    for name in (*SOURCES, 'lwc'):
        require(name not in sys.modules, f'reducer module already loaded: {name}')
        mod = ModuleType(name)
        mod.__file__ = str(repo / f'{name}.sage')
        sys.modules[name] = mod
    sys.modules['lwc'].MW_Codeword_fast = oracle
    for name in SOURCES:
        ns = sys.modules[name].__dict__
        ns.update({k: v for k, v in vars(sage_all).items() if not k.startswith('_')})
        load(str(repo / f'{name}.sage'), ns)
    return sys.modules['bkz_deep'].bkz_deep


def verify_reducer(path, meta):
    git = ['git', '-C', str(path), '-c', 'core.autocrlf=true', '-c', 'core.filemode=false']
    revision = subprocess.check_output(git + ['rev-parse', 'HEAD'], text=True).strip()
    require(revision == meta['revision'], f"expected reducer {meta['revision']}, got {revision}")
    filenames = [f'{x}.sage' for x in SOURCES]
    subprocess.run(git + ['diff', '--quiet', 'HEAD', '--', *filenames], check=True)
    for name in filenames:
        raw = (path / name).read_bytes()
        allowed = {sha256(raw).hexdigest(), sha256(raw.replace(b'\r\n', b'\n')).hexdigest()}
        require(meta['hashes'][name] in allowed, f'historical source hash mismatch: {name}')


def run(job, n, k, meta, args):
    from sage.all import GF, LinearCode, identity_matrix, random_matrix, set_random_seed, vector
    from min_cw_gbd_q.oracles import acm994_word
    from native_direct_cs import DirectCS
    from qgbd_optimal_s import _d_gv, optimal_s

    seed, beta, method = key(job, 'seed beta method')
    cfg = meta['config']
    F = GF(2)
    set_random_seed(seed)
    B = identity_matrix(F, k).augment(random_matrix(F, k, n - k))
    raw = f'{k},{n}\n' + '\n'.join(''.join(str(int(x)) for x in row) for row in B) + '\n'
    basis_hash = sha256(raw.encode('ascii')).hexdigest()
    reference = None
    if not args.smoke:
        reference, = (r for r in records('deepbkz-runs') if key(r, 'seed beta method') == (seed, beta, method))
        require(reference['basis_sha'] == basis_hash, 'basis mismatch: check Sage version')
    direct = DirectCS(args.direct_library) if method == 'direct_cs' else None
    if direct is not None:
        require(direct.scan_article_subcode_min is not None, 'rebuild the native Direct-CS snapshot with subcode_min')
    T = cfg['T']
    counters = dict(calls=0, attempts=0, threshold_hits=0, threshold_hits_on_last_attempt=0, empty_candidate=0,
                    infeasible_s=0, words_scanned=0, s=None, initial_block_k=None, initial_block_n=None,
                    first_oracle_weight=None, solver_seconds=0.0, adapter_seconds=0.0)

    @lru_cache(maxsize=4096)
    def threshold(nw, kw):
        return (65 * _d_gv(nw, kw, 2) + 99) // 100

    def oracle(Bp, **options):
        require(not any(options.get(key) for key in ('gbd', 'dumer', 'use_cuda', 'lbb')), 'unexpected upstream oracle mode')
        tick = perf_counter()
        support = [i for i, c in enumerate(Bp.columns()) if not c.is_zero()]
        C = LinearCode(Bp.matrix_from_columns(support))
        G = C.generator_matrix()
        nw, kw = int(C.length()), int(C.dimension())
        require(kw > 0, 'projected block has zero dimension')
        counters['calls'] += 1
        if direct is not None:
            if counters['s'] is None:
                counters.update(s=optimal_s(nw, kw, 2, cfg['alpha_s']), initial_block_k=kw, initial_block_n=nw)
            s, t, word = counters['s'], threshold(nw, kw), None
            if s > nw - t:
                counters['infeasible_s'] += 1
            else:
                rows = [sum(int(bit) << j for j, bit in enumerate(row)) for row in G]
                rng = int.from_bytes(sha256(f"{seed}:{beta}:{counters['calls']}".encode()).digest()[:8], 'big')
                started = perf_counter()
                r = direct.search(rows, nw, s=s, threshold=t, max_attempts=T, seed=rng,
                                  article=True, basis_mode=cfg['basis_mode'], stop_mode=cfg['stop_mode'])
                counters['solver_seconds'] += perf_counter() - started
                counters['attempts'] += r.attempts
                counters['threshold_hits'] += int(r.threshold_hit)
                counters['threshold_hits_on_last_attempt'] += int(r.threshold_hit and r.attempts == T)
                counters['words_scanned'] += r.words_scanned
                if r.word is None:
                    counters['empty_candidate'] += 1
                else:
                    word = vector(F, [(r.word >> j) & 1 for j in range(nw)])
                    require(int(word.hamming_weight()) == r.weight, 'invalid native weight')
        else:
            started = perf_counter()
            word = acm994_word(args.acm, G)
            counters['solver_seconds'] += perf_counter() - started
            require(word is not None, 'ACM did not return a witness')
        if word is None:
            result = Bp[0]
        else:
            require(word and word in C, 'invalid window witness')
            result = vector(F, Bp.ncols())
            for j, value in zip(support, word, strict=True):
                result[j] = value
            if counters['calls'] == 1:
                counters['first_oracle_weight'] = int(word.hamming_weight())
        counters['adapter_seconds'] += perf_counter() - tick
        return result

    reduce = load_reducer(args.codes_red, oracle)
    stats = {}
    started = perf_counter()
    R = reduce(copy(B), beta, preproc=cfg['preproc'], approx=cfg['approx'], rounds=cfg['rounds'], verbose=False, stats=stats)
    elapsed = perf_counter() - started
    initial, final = int(B[0].hamming_weight()), int(R[0].hamming_weight())
    rank_ok = bool(R.rank() == k)
    rowspace_ok = bool(R.row_space() == B.row_space())
    require(rank_ok and rowspace_ok and 0 < final <= initial and counters['calls'] > 0, 'invalid reduced basis')
    out = dict(job, n=n, k=k, basis_sha=basis_hash, initial_w1=initial, final_w1=final, elapsed_seconds=elapsed,
               rank_ok=rank_ok, rowspace_ok=rowspace_ok, inserts=int(stats['inserts']), deep_inserts=int(stats['deep_inserts']),
               status='completed', **counters)
    if reference is not None and args.check:
        fields = 'initial_w1 final_w1 calls first_oracle_weight s initial_block_k initial_block_n attempts threshold_hits words_scanned'
        require(key(out, fields) == key(reference, fields), 'reduction differs from archived deterministic results')
    print(json.dumps(out))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', action='store_true', help='run one worker rather than listing selected jobs')
    p.add_argument('--smoke', action='store_true', help='use one small [40,20] reduction at beta 6 (or 7)')
    p.add_argument('--seed', type=int)
    p.add_argument('--beta', type=int)
    p.add_argument('--method', choices=('direct_cs', 'acm994'))
    p.add_argument('--codes-red', type=Path)
    p.add_argument('--direct-library', type=Path)
    p.add_argument('--acm', type=Path)
    p.add_argument('--cpu', type=int, help='pin the worker to the chosen allowed logical CPU')
    p.add_argument('--check', action='store_true', help='compare deterministic final fields to the archive')
    args = p.parse_args()
    meta = plan('deepbkz')
    if args.smoke:
        seed = args.seed if args.seed is not None else meta['seeds'][0]
        beta = args.beta if args.beta is not None else 6
        if beta not in (6, 7):
            p.error('--smoke requires beta 6 or 7')
        jobs = [dict(seed=seed, beta=beta, method=args.method or 'direct_cs')]
    else:
        jobs = [j for j in meta['jobs'] if all(getattr(args, field) in (None, j[field]) for field in ('seed', 'beta', 'method'))]
    if not args.run:
        print(json.dumps(dict(config=meta['config'], jobs=jobs, exclusions=meta['campaign_exclusions']), indent=2))
        return
    if len(jobs) != 1:
        p.error('--run requires a single in-scope job (--seed, --beta, --method) or --smoke')
    job, = jobs
    if args.codes_red is None or not args.codes_red.is_dir():
        p.error('--run requires --codes-red pointing to the clean historical checkout')
    path = args.direct_library if job['method'] == 'direct_cs' else args.acm
    if path is None or not path.is_file():
        p.error('the chosen method requires a local --direct-library or --acm')
    os.environ.update(meta['thread_env'])
    if args.cpu is not None:
        os.sched_setaffinity(0, {args.cpu})
    args.codes_red = args.codes_red.resolve()
    verify_reducer(args.codes_red, meta)
    run(job, 40 if args.smoke else meta['n'], 20 if args.smoke else meta['k'], meta, args)


if __name__ == '__main__':
    main()
