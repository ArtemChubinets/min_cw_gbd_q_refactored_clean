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
        args = dict(s=1, threshold=3, max_attempts=2, coordinate_sets=[(3,)]*2,
                    seed=seed, article=True)
        a = cs.search((0b0011,0b0101), 4, **args)
        assert a == cs.search((0b0011,0b0101), 4, basis_mode='U', **args)
        assert a.threshold_hit and a.attempts==a.words_scanned==1 and a.weight==2
        seen.add(a.word)
        i = cs.search((0b0011,0b0101), 4, basis_mode='I', **args)
        assert i == Result(0b0011, 2, 1, 1, 1, True), i
    assert seen == {0b0011,0b0101,0b0110}, seen
    # With a fixed shortened basis, the second Gray word here is the first
    # qualifying candidate. The other row in G is eliminated by shortening.
    i = cs.search((0b0001,0b1110,0b0110), 4, s=1, threshold=2, max_attempts=2,
                  coordinate_sets=[(0,)]*2, article=True, basis_mode='I')
    assert i == Result(0b1000, 1, 1, 1, 2, True), i
    assert cs.search((0b110,0b101), 3, s=1, threshold=1, max_attempts=3,
                     coordinate_sets=[(2,)]*3, article=True, basis_mode='I') == repeat
    assert cs.search((1,2), 3, s=2, threshold=1, max_attempts=2,
                     coordinate_sets=[(0,1)]*2, article=True, basis_mode='I') == empty
    # Random coordinate draws can repeat even across native batches, and no
    # generator row may seed the I-mode incumbent on entry or reentry.
    i = cs.search((0b111,), 3, s=1, threshold=1, max_attempts=33,
                  seed=13, article=True, basis_mode='I')
    assert i == Result(None, None, 1, 33, 0, False), i
    for kwargs in (dict(article=True, basis_mode='invalid'), dict(basis_mode='I')):
        try:
            cs.search((1,2), 3, s=1, threshold=1, max_attempts=1, **kwargs)
        except ValueError as exc:
            assert 'basis_mode' in str(exc), exc
        else:
            raise AssertionError(f'Accepted invalid basis selection: {kwargs}')
    # The first qualifying word can be heavier than the subcode minimum.
    G = (0b0110, 0b0100, 0b0001)
    args = dict(s=1, threshold=2, max_attempts=2, article=True,
                basis_mode='I', coordinate_sets=[(0,), (2,)])
    assert cs.search(G, 4, **args) == Result(0b0110, 2, 1, 1, 1, True)
    assert cs.search(G, 4, stop_mode='subcode_min', **args) == Result(0b0010, 1, 1, 1, 3, True)
    for mode in ('I', 'U'):
        args = dict(s=1, threshold=1, max_attempts=3, article=True,
                    basis_mode=mode, stop_mode='subcode_min', seed=17)
        assert cs.search((3,4), 3, coordinate_sets=[(2,), (0,), (2,)], **args) == Result(4,1,1,2,2,True)
        assert cs.search((3,4), 3, coordinate_sets=[(2,)]*3, **args) == Result(3,2,1,3,3,False)
        assert cs.search((1,), 3, coordinate_sets=[(0,)]*3, **args) == Result(None,None,1,3,0,False)
    print(f'Passed {cases} differential cases and the explicit legacy/article U/I and subcode_min checks')


if __name__ == '__main__':
    main()
