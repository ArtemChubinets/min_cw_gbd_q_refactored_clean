"""Differential check of the native kernel and the archived Python search order."""
import argparse
import math
import random

from min_cw_gbd_q.src.binary_direct_cs.oracle import DirectCS, Result


def reference(rows, n, s, threshold, budget, seed, sets=None):
    rng = random.Random(seed)
    best = min(rows, key=int.bit_count)
    used, scanned, seen = 0, 0, set()
    sets = iter(sets) if sets is not None else None
    while best.bit_count() > threshold and used < min(budget, math.comb(n, s)):
        if sets is None:
            S = tuple(sorted(rng.sample(range(n), s)))
        else:
            S = next(sets, None)
            if S is None:
                break
            S = tuple(sorted(S))
        if S in seen:
            continue
        seen.add(S)
        used += 1
        basis = list(rows)
        for j in S:
            pos = next((p for p, row in enumerate(basis) if row >> j & 1), None)
            if pos is not None:
                pivot = basis.pop(pos)
                basis = [row ^ pivot if row >> j & 1 else row for row in basis]
        word = 0
        for i in range(1, 1 << len(basis)):
            scanned += 1
            word ^= basis[(i & -i).bit_length() - 1]
            if word.bit_count() < best.bit_count():
                best = word
                if best.bit_count() <= threshold:
                    break
    return Result(best, best.bit_count(), s, used, scanned, best.bit_count() <= threshold)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('library')
    args = p.parse_args()
    cs = DirectCS(args.library)
    cases = 0
    randomizer = random.Random(27291)
    for n in (3, 7, 31, 64, 65, 127, 129, 640, 1280):
        for k in range(1, min(n, 9)+1):
            for rep in range(12):
                G = [(1 << i) | (randomizer.getrandbits(n-k) << k) for i in range(k)]
                s = randomizer.choice((0, 1, max(1,k//2), k, n))
                threshold = randomizer.choice((0, 1, max(1,n//3), n))
                budget = randomizer.choice((0, 1, 5, 31, 32, 33, 70))
                seed = randomizer.randrange(1 << 32)
                got = cs.search(G, n, s=s, threshold=threshold, max_attempts=budget, seed=seed)
                want = reference(G, n, s, threshold, budget, seed)
                assert got == want, (n,k,rep,got,want)
                cases += 1
    # Pin early stopping to the first lighter word, not the global minimum.
    G = (0b1110000, 0b1101000, 0b0001011)
    early = cs.search(G, 7, s=1, threshold=2, max_attempts=2, coordinate_sets=[(0,), (1,)])
    assert early == Result(0b0011000, 2, 1, 1, 2, True), early
    # No word in a zero-dimensional shortened code: the global incumbent stays valid.
    assert cs.search((1,2),2,s=2,threshold=0,max_attempts=1)==Result(1,1,2,1,0,False)
    # Caller-supplied selector is invoked with actual block parameters.
    def choose(n,k,q,alpha):
        assert (n,k,q,alpha)==(7,3,2,0.7)
        return 1
    assert cs.search(G,7,threshold=2,max_attempts=2,coordinate_sets=[(0,), (1,)],
                     choose_s=choose,alpha=0.7)==early
    # Article semantics: independent attempts may repeat; an empty kernel
    # leaves the global candidate empty, not the lightest generator row.
    repeat = cs.search((0b110,0b101),3,s=1,threshold=1,max_attempts=3,
                       coordinate_sets=[(2,)]*3,seed=13,article=True)
    assert repeat == Result(0b011,2,1,3,3,False), repeat
    empty = cs.search((1,2),3,s=2,threshold=1,max_attempts=2,
                      coordinate_sets=[(0,1)]*2,seed=17,article=True)
    assert empty == Result(None,None,2,2,0,False), empty
    seen = set()
    for seed in range(64):
        a = cs.search((0b0011,0b0101),4,s=1,threshold=3,max_attempts=2,
                      coordinate_sets=[(3,)]*2,seed=seed,article=True)
        assert a.threshold_hit and a.attempts==a.words_scanned==1 and a.weight==2
        seen.add(a.word)
    assert seen == {0b0011,0b0101,0b0110}, seen
    print(f'Passed {cases} differential cases and the explicit legacy/article checks')


if __name__ == '__main__':
    main()
