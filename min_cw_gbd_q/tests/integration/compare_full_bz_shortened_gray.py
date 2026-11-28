"""One-shot shortened Gray vs full-code Brouwer–Zimmermann on paired inputs."""

import argparse
import os
from random import Random
from statistics import median
from time import perf_counter

from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed

from min_cw_gbd_q.direct_enumeration import minimum_weight_by_enumeration
from min_cw_gbd_q.oracles import shortening_basis
from min_cw_gbd_q.zimmermann import zimmermann_word


def measure(search):
    start = perf_counter()
    word, coordinates = search()
    return word, coordinates, 1000 * (perf_counter() - start)


def main(q):
    field = GF(q)
    print(f'WORKER q={q} cpu={min(os.sched_getaffinity(0))}', flush=True)
    for n in (40, 100):
        for k in (6, 8):
            s = k // 2
            rows = []
            for seed in range(400, 403):
                set_random_seed(seed)
                G = identity_matrix(field, k).augment(random_matrix(field, k, n - k))
                if field.is_prime_field():
                    G = matrix(field, k, n, G.list(), implementation='generic')

                def gray():
                    S = sorted(Random(seed * 1000 + n * 2 + k).sample(range(n), s))
                    KG = shortening_basis(G, S)
                    return minimum_weight_by_enumeration(KG), (S, KG.nrows())

                def bz():
                    return zimmermann_word(G), None

                methods = (gray, bz)
                outputs = [None, None]
                for i in ((0, 1) if seed % 2 == 0 else (1, 0)):
                    outputs[i] = measure(methods[i])
                original_space = G.row_space()
                (a, (S, d), ta), (b, _, tb) = outputs
                if (any(word is None or len(word) != n or word.base_ring() != field
                        or not word.hamming_weight() or word not in original_space
                        for word in (a, b)) or any(a[j] for j in S)):
                    raise AssertionError((q, n, k, seed, 'invalid word'))
                wa, wb = int(a.hamming_weight()), int(b.hamming_weight())
                if wa < wb:
                    raise AssertionError((q, n, k, seed, wa, wb))
                rows.append((ta, tb, wa, wb, wa - wb))
                print(f'CASE q={q} n={n} k={k} s={s} d={d} seed={seed} '
                      f'gray_ms={ta:.4f} bz_ms={tb:.4f} gray_weight={wa} bz_weight={wb} '
                      f'gap={wa-wb} S={",".join(map(str, S))}', flush=True)
            a, b, wa, wb, gap = map(median, zip(*rows))
            print(f'SUMMARY q={q} n={n} k={k} s={s} gray_ms={a:.3f} bz_ms={b:.3f} '
                  f'bz_over_gray={b/a:.2f} gray_weight={wa} bz_weight={wb} '
                  f'paired_median_gap={gap} equal={sum(row[-1] == 0 for row in rows)} '
                  f'cases={len(rows)}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int, choices=(3, 4, 5, 7))
    main(parser.parse_args().q)
