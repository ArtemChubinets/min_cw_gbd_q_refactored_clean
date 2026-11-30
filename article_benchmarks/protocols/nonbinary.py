#!/usr/bin/env python3
"""Regenerate n=320 inputs or replay selected fixed-s / matched-BZ runs with Sage."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from time import monotonic, perf_counter

HERE = Path(__file__).resolve().parent
GHWS_REV = '3af90be10ed712592f9a75cdb731e29741783266'
sys.path.insert(0, str(HERE.parent))
from verify import MODES, key, plan, records, require


def make_matrix(job):
    from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed
    q, n, k, seed = key(job, 'q n k seed')
    F = GF(q)
    set_random_seed(seed)
    G = identity_matrix(F, k).augment(random_matrix(F, k, n - k))
    if F.is_prime_field():
        G = matrix(F, k, n, G.list(), implementation='generic')
    encode = int if F.is_prime_field() else lambda a: int(a.to_integer())
    raw = bytes(map(encode, G.list()))
    h = sha256(raw).hexdigest()
    return G, encode, dict(q=q, n=n, k=k, seed=seed, matrix_sha256=h,
                           rows=[''.join(map(str, raw[i:i + n])) for i in range(0, len(raw), n)])


def scan(G, mode, s, threshold, rng_seed, T, projective_words):
    started = perf_counter()
    rng = Random(rng_seed)
    n = G.ncols()
    best = (None, n + 1, None)
    candidates = 0
    for attempt in range(1, T + 1):
        S = tuple(sorted(rng.sample(range(n), s)))
        B = G.matrix_from_columns(S).left_kernel().basis_matrix() * G
        local = (None, n + 1, S)
        for word in projective_words(B):
            weight = int(word.hamming_weight())
            candidates += 1
            if weight < local[1]:
                local = word, weight, S
            if mode == 'first_hit' and weight <= threshold:
                break
        if local[1] < best[1]:
            best = local
        if local[1] <= threshold:
            return local, dict(attempts=attempt, threshold_hit=True, candidates=candidates, seconds=perf_counter() - started)
    return best, dict(attempts=T, threshold_hit=False, candidates=candidates, seconds=perf_counter() - started)


def use_checkout(repo, revision, *tracked):
    cmd = ['git', '-C', str(repo), '-c', 'core.filemode=false']
    actual = subprocess.check_output(cmd + ['rev-parse', 'HEAD'], text=True).strip()
    require(actual == revision, f'expected historical checkout at {revision}, got {actual}')
    subprocess.run(cmd + ['diff', '--quiet', 'HEAD', '--', *tracked], check=True)
    sys.path.insert(0, str(repo.resolve()))


def use_backend(repo, revision):
    use_checkout(repo, revision, 'min_cw_gbd_q')
    from min_cw_gbd_q.src.python.direct_cs import _projective_words
    from min_cw_gbd_q.zimmermann import ZimmermannTimeout, zimmermann_word
    return _projective_words, ZimmermannTimeout, zimmermann_word


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--historical-repo', type=Path, help='clean checkout of the nonbinary historical revision')
    p.add_argument('--ghws', type=Path, help='clean GHWs checkout at the historical revision (required for BZ)')
    p.add_argument('--kind', choices=('direct', 'bz', 'both'), default='direct')
    p.add_argument('--q', type=int, choices=(3, 4, 5, 7), default=3)
    p.add_argument('--seed', type=int, choices=(20261129, 20261130, 20261201), default=20261129)
    p.add_argument('--repeat', type=int, default=0)
    p.add_argument('--alpha', type=float, nargs='+', default=[1.0])
    p.add_argument('--all-settings', action='store_true', help='all alphas and repeats on the chosen code; expensive')
    p.add_argument('--export-codes', action='store_true', help='print all 12 matrices; do not run the solvers')
    p.add_argument('--check', action='store_true', help='require archived Direct output/counters and archival input hashes')
    args = p.parse_args()
    manifest = plan('nonbinary')
    archived_matrices = {(r['q'], r['seed']): r for r in json.loads(
        (HERE.parent / 'data/nonbinary-codes.json').read_text(encoding='utf-8'))}
    if args.export_codes:
        output = [make_matrix(job)[2] for job in manifest['jobs']]
        require(all(r == archived_matrices[r['q'], r['seed']] for r in output), 'matrix mismatch')
        print(json.dumps(output, indent=2))
        return
    if args.historical_repo is None:
        p.error('--historical-repo is required for solver runs')
    if args.kind in ('bz', 'both'):
        if args.ghws is None:
            p.error('--ghws is required for BZ; see the pinned GHWs checkout in the README')
        use_checkout(args.ghws, GHWS_REV)
        import GHWs
        require(callable(getattr(GHWs, 'information', None)), 'GHWs.information must be available before BZ replay')
    job, = (r for r in manifest['jobs'] if key(r, 'q seed') == (args.q, args.seed))
    alphas = {a['alpha'] for a in job['alphas']} if args.all_settings else set(args.alpha)
    if not 0 <= args.repeat < manifest['repeats'] or not alphas <= {a['alpha'] for a in job['alphas']}:
        p.error('choose repeat and alpha values from the archived grid')
    repeats = range(manifest['repeats']) if args.all_settings else (args.repeat,)
    projective_words, timeout, zimmermann_word = use_backend(args.historical_repo, manifest['revision'])
    q, n, k, seed = key(job, 'q n k seed')
    G, encode, code = make_matrix(job)
    require(code == archived_matrices[q, seed], 'matrix mismatch: check Sage version')
    span = G.row_space()
    ident = 'q seed repeat alpha method'
    expected = {key(r, ident): r for r in records('nonbinary-fixed-s')} if args.check else None

    def emit(word, weight, **more):
        require(word is not None and word in span and int(word.hamming_weight()) == weight > 0, 'invalid codeword')
        out = dict(q=q, n=n, k=k, seed=seed, matrix_sha256=code['matrix_sha256'], repeat=repeat, weight=weight,
                   word=''.join(str(encode(a)) for a in word), **more)
        if expected is not None and out['method'] in MODES:
            ref = expected[key(out, ident)]
            fields = 'word weight attempts candidates threshold_hit rng_seed'
            require(key(out, fields) == key(ref, fields) and out['witness_S'] == ref['witness_S'], 'archive mismatch')
        print(json.dumps(out), flush=True)

    for repeat in repeats:
        if args.kind in ('direct', 'both'):
            rng_seed = int.from_bytes(sha256(f'{q}:{n}:{seed}:{repeat}'.encode()).digest()[:8], 'big')
            direction = 1 if repeat % 2 == 0 else -1
            s, T = job['fixed_s'], manifest['T'][0]
            for row in job['alphas'][::direction]:
                a, t = key(row, 'alpha t')
                if a not in alphas:
                    continue
                for mode in MODES[::direction]:
                    (word, weight, S), timing = scan(G, mode, s, t, rng_seed, T, projective_words)
                    require(word is not None and not any(word[i] for i in S), 'invalid shortened witness')
                    emit(word, weight, method=mode, alpha=a, t=t, s=s, T=T, rng_seed=rng_seed, witness_S=list(S), **timing)
        if args.kind in ('bz', 'both'):
            started = perf_counter()
            status = 'exact_full'
            try:
                word = zimmermann_word(G, deadline=monotonic() + manifest['bz_limit_s'])
            except timeout as exc:
                status, word = 'timeout_incumbent', exc.word
            seconds = perf_counter() - started
            require(word is not None, 'BZ returned no witness')
            emit(word, int(word.hamming_weight()), method='zimmermann', status=status, seconds=seconds)


if __name__ == '__main__':
    main()
