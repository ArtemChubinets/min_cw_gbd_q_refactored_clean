#!/usr/bin/env python3
"""Run Brouwer–Zimmermann using Sage or, for GF(2), ACM 994 in C."""
import argparse
from contextlib import redirect_stdout
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

GHWS_URL = 'https://github.com/RodrigoSanJose/GHWs.git'
GHWS_REV = '3af90be10ed712592f9a75cdb731e29741783266'


def read_matrix(path, field, q, matrix):
    rows = json.loads(path.read_text(encoding='utf-8-sig'))
    if (not isinstance(rows, list) or not rows or not isinstance(rows[0], list)
            or not rows[0] or any(not isinstance(row, list) or len(row) != len(rows[0]) for row in rows)
            or any(type(x) is not int or not 0 <= x < q for row in rows for x in row)):
        raise ValueError('matrix must be a nonempty rectangular JSON array of integers in 0..q-1')
    G = matrix(field, [[field.from_integer(x) for x in row] for row in rows])
    if G.rank() != G.nrows():
        raise ValueError('matrix rows must be linearly independent')
    return G


def checkout_ghws(path):
    print(f'Fetching GHWs ({GHWS_REV[:7]})…', file=sys.stderr)
    cmd = ['git', '-C', str(path)]
    for args in (['init', '--quiet'], ['fetch', '--quiet', '--depth=1', GHWS_URL, GHWS_REV],
                 ['checkout', '--quiet', '--detach', GHWS_REV]):
        subprocess.run(cmd + args, check=True)


def run_c(G, args, parser):
    with redirect_stdout(sys.stderr):
        from min_cw_gbd_q.oracles import _ACM_EXECUTABLE_ENV, _acm_executable, acm994_word

    try:
        try:
            executable = _acm_executable(args.acm_executable)
        except FileNotFoundError:
            if args.acm_executable is not None or os.environ.get(_ACM_EXECUTABLE_ENV) is not None:
                raise
            print('Building ACM 994 (first C run)…', file=sys.stderr)
            build = Path(__file__).resolve().parent / 'min_cw_gbd_q/src/acm994/build.py'
            subprocess.run([sys.executable, str(build)], stdout=sys.stderr, check=True)
            executable = _acm_executable(None)
    except (OSError, subprocess.CalledProcessError) as e:
        parser.exit(2, f'Could not prepare ACM 994: {e}\n'
                    'Use Linux/WSL with an OpenMP C compiler, curl and GNU patch, '
                    'or pass --acm-executable /path/to/acm994-codeword.\n')

    started = monotonic()
    try:
        word = acm994_word(executable, G, timeout=args.timeout)
    except subprocess.TimeoutExpired:
        return 'timeout', None, monotonic() - started
    except (OSError, RuntimeError, ValueError) as e:
        parser.exit(2, f'ACM 994 search failed: {e}\n')
    seconds = monotonic() - started
    if not word or word not in G.row_space():
        parser.exit(2, 'ACM 994 did not return a nonzero word in the input code.\n')
    return 'exact_full', word, seconds


def print_result(G, q, backend, status, word, seconds):
    digits = None if word is None else [int(x) if G.base_ring().is_prime_field()
                                       else int(x.to_integer()) for x in word]
    weight = None if word is None else int(word.hamming_weight())
    print(json.dumps(dict(q=q, n=int(G.ncols()), k=int(G.nrows()), backend=backend, status=status,
                          weight=weight, word=digits, seconds=seconds)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q', type=int, required=True, help='finite field size (prime power)')
    p.add_argument('--n', type=int, help='length of a random systematic code')
    p.add_argument('--k', type=int, help='dimension of a random systematic code')
    p.add_argument('--seed', type=int, default=1, help='random matrix seed (default: 1)')
    p.add_argument('--matrix', type=Path, help='JSON generator matrix instead of --n and --k')
    p.add_argument('--timeout', type=float, help='search time limit in seconds (default: no limit)')
    p.add_argument('--backend', choices=('sage', 'c'), help='GF(2) only; default: sage')
    p.add_argument('--ghws', type=Path, help='local GHWs checkout for offline Sage runs')
    p.add_argument('--acm-executable', help='existing ACM 994 binary for --backend c')
    args = p.parse_args()
    if args.q != 2 and args.backend is not None:
        p.error('--backend is only available for --q 2; other fields use Sage automatically')
    backend = args.backend or 'sage'
    if backend == 'c' and args.ghws is not None:
        p.error('--ghws is only used by the Sage backend')
    if backend != 'c' and args.acm_executable is not None:
        p.error('--acm-executable requires --backend c')
    if args.matrix is not None:
        if args.n is not None or args.k is not None:
            p.error('--matrix cannot be combined with --n or --k')
    elif args.n is None or args.k is None or not 1 <= args.k <= args.n:
        p.error('provide --matrix or both --n and --k, with 1 <= k <= n')
    if args.timeout is not None and (not math.isfinite(args.timeout) or args.timeout <= 0):
        p.error('--timeout must be positive and finite')
    try:
        from sage.all import GF, Integer, identity_matrix, matrix, random_matrix, set_random_seed
    except ModuleNotFoundError as e:
        if e.name == 'sage':
            p.error('run this command with the Python from a SageMath environment')
        raise
    if args.q < 2 or not Integer(args.q).is_prime_power():
        p.error('--q must be a prime power >= 2')
    F = GF(args.q)
    try:
        if args.matrix is None:
            set_random_seed(args.seed)
            G = identity_matrix(F, args.k).augment(random_matrix(F, args.k, args.n - args.k))
        else:
            G = read_matrix(args.matrix, F, args.q, matrix)
    except (OSError, ValueError) as e:
        p.error(str(e))

    if backend == 'c':
        print_result(G, args.q, backend, *run_c(G, args, p))
        return

    # Keep package import diagnostics off the machine-readable stdout.
    with redirect_stdout(sys.stderr):
        from min_cw_gbd_q.zimmermann import ZimmermannTimeout, zimmermann_word

    with TemporaryDirectory(prefix='qgbd-ghws-') as cache:
        ghws = args.ghws.resolve() if args.ghws is not None else Path(cache)
        if args.ghws is None:
            try:
                checkout_ghws(ghws)
            except (OSError, subprocess.CalledProcessError) as e:
                p.exit(2, f'Could not fetch GHWs: {e}\nUse --ghws /path/to/GHWs for an offline checkout.\n')
        if not (ghws / 'GHWs' / '__init__.py').is_file():
            p.error('--ghws must point to the root of the GHWs checkout')
        sys.path.insert(0, str(ghws))
        started = monotonic()
        status = 'exact_full'
        try:
            word = zimmermann_word(G, deadline=None if args.timeout is None else started + args.timeout)
        except ZimmermannTimeout as e:
            status, word = 'timeout_incumbent', e.word
        seconds = monotonic() - started
    print_result(G, args.q, backend, status, word, seconds)


if __name__ == '__main__':
    main()
