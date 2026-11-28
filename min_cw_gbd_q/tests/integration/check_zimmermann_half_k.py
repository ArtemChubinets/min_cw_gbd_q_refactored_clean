"""Paired Gray versus BZ comparison on length-100 codes with s=k/2."""

import argparse
import os
from random import Random
from statistics import median
from time import perf_counter

from sage.all import GF, identity_matrix, matrix, random_matrix, set_random_seed

from min_cw_gbd_q.direct_enumeration import minimum_weight_by_enumeration
from min_cw_gbd_q.oracles import shortening_basis
from min_cw_gbd_q.zimmermann import zimmermann_word


def main(q):
    field = GF(q)
    n = 100
    methods = (minimum_weight_by_enumeration, zimmermann_word)
    print(f'GF({q}) affinity={sorted(os.sched_getaffinity(0))}', flush=True)
    for k in (8, 10, 12, 14):
        s = k // 2
        samples = [[], []]
        dims = []
        for seed in range(400, 405):
            set_random_seed(seed)
            G = identity_matrix(field, k).augment(random_matrix(field, k, n - k))
            S = sorted(Random(seed).sample(range(n), s))
            # Sage 10.10's dense mod-n float backend crashes in this run on
            # odd prime fields. Use the same generic representation for both
            # methods and keep GF(4)'s native extension-field representation.
            if field.is_prime_field():
                G = matrix(field, k, n, G.list(), implementation='generic')
            KG = shortening_basis(G, S)
            if field.is_prime_field():
                KG = matrix(field, KG.nrows(), n, KG.list(), implementation='generic')
            dims.append(KG.nrows())
            elapsed = [None, None]
            words = [None, None]
            for i in ((0, 1) if seed % 2 == 0 else (1, 0)):
                start = perf_counter()
                words[i] = methods[i](KG)
                elapsed[i] = (perf_counter() - start) * 1000
                samples[i].append(elapsed[i])
            for word in words:
                if (word is None or len(word) != n or word.base_ring() != field
                        or not word.hamming_weight() or any(word[j] for j in S)
                        or word not in KG.row_space()):
                    raise AssertionError((q, k, seed, 'invalid word'))
            weights = [word.hamming_weight() for word in words]
            if weights[0] != weights[1]:
                raise AssertionError((q, k, seed, weights))
            print(f'CASE q={q} n={n} k={k} s={s} dim={dims[-1]} seed={seed} '
                  f'weight={weights[0]} gray_ms={elapsed[0]:.3f} bz_ms={elapsed[1]:.3f}',
                  flush=True)
        a, b = map(median, samples)
        print(f'SUMMARY q={q} n={n} k={k} s={s} dim={min(dims)}..{max(dims)} '
              f'gray_ms={a:.3f} bz_ms={b:.3f} gray_over_bz={a/b:.2f} passed={len(dims)}',
              flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', type=int, choices=(3, 4, 5, 7))
    main(parser.parse_args().q)
