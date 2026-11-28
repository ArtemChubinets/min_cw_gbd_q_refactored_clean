"""Paired sweep of nested zero-coordinate sets for two exact solvers."""

import argparse
import os
from random import Random
from time import perf_counter

from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed

from min_cw_gbd_q.direct_enumeration import minimum_weight_by_enumeration
from min_cw_gbd_q.oracles import shortening_basis
from min_cw_gbd_q.zimmermann import zimmermann_word


CAP = 150_000  # Limit the full Gray enumeration per instance.


def main(q):
    field = GF(q)
    methods = (minimum_weight_by_enumeration, zimmermann_word)
    print(f'WORKER q={q} cpu={min(os.sched_getaffinity(0))}', flush=True)
    for n in (40, 100):
        for k in (8, 12):
            sizes = sorted({0, k // 4, k // 3, k // 2 - 1, k // 2,
                            k // 2 + 1, (2 * k + 2) // 3, 3 * k // 4})
            for seed in range(400, 405):
                set_random_seed(seed)
                G = identity_matrix(field, k).augment(random_matrix(field, k, n - k))
                order = Random(seed * 1000 + n * 2 + k).sample(range(n), max(sizes))
                if field.is_prime_field():
                    G = matrix(field, k, n, G.list(), implementation='generic')
                previous_weight = 0
                for s in sizes:
                    S = sorted(order[:s])
                    KG = shortening_basis(G, S)
                    d = KG.nrows()
                    prefix = f'q={q} n={n} k={k} seed={seed} s={s} d={d}'
                    if q**d - 1 > CAP:
                        print(f'SKIP {prefix}', flush=True)
                        continue
                    if field.is_prime_field():
                        KG = matrix(field, d, n, KG.list(), implementation='generic')
                    words, elapsed = [None, None], [0., 0.]
                    for i in ((0, 1) if (seed + s) % 2 == 0 else (1, 0)):
                        start = perf_counter()
                        words[i] = methods[i](KG)
                        elapsed[i] = (perf_counter() - start) * 1000
                    for word in words:
                        if (word is None or len(word) != n or word.base_ring() != field
                                or not word.hamming_weight() or any(word[j] for j in S)
                                or word not in KG.row_space()):
                            raise AssertionError((prefix, 'invalid word'))
                    weight = words[0].hamming_weight()
                    if weight != words[1].hamming_weight() or weight < previous_weight:
                        raise AssertionError((prefix, previous_weight, weight, words[1].hamming_weight()))
                    previous_weight = weight
                    print(f'CASE {prefix} weight={weight} gray_ms={elapsed[0]:.4f} '
                          f'bz_ms={elapsed[1]:.4f}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int, choices=(3, 4, 5, 7))
    main(parser.parse_args().q)
