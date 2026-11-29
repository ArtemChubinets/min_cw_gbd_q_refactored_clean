/* Direct binary enumeration with a threshold, not a collision search. */
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#define MAX_K 30u

static uint32_t weight(const uint64_t *word, size_t limbs)
{
    uint32_t w = 0;
    for (size_t j = 0; j < limbs; ++j)
        w += (uint32_t)__builtin_popcountll(word[j]);
    return w;
}

/* All vectors are laid out limb-low first, bit i = coordinate i.
 * `best` is an incumbent in the original code, updated in place. Only
 * paper-mode scans accept zero as an empty incumbent.
 * `sets` is a flattened array of count sorted coordinate sets of width s.
 * Returns 1 on threshold hit, 0 otherwise, -1 on failure. Public wrapper
 * guarantees independent rows and zero padding outside the declared length.
 */
static uint64_t draw(uint64_t *state)
{
    uint64_t x = (*state += UINT64_C(0x9e3779b97f4a7c15));
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static void random_basis(uint64_t **rows, uint32_t ell, size_t limbs,
                         uint64_t *out, uint64_t state)
{
    uint32_t echelon[MAX_K] = {0};
    const uint32_t mask = (UINT32_C(1) << ell) - 1;
    for (uint32_t j = 0; j < ell;) {
        uint32_t bits = (uint32_t)draw(&state) & mask;
        uint32_t reduced = bits;
        while (reduced) {
            unsigned p = (unsigned)__builtin_ctz(reduced);
            if (!echelon[p]) {
                echelon[p] = reduced;
                break;
            }
            reduced ^= echelon[p];
        }
        if (!reduced)
            continue; /* rejection outside the growing span gives an ordered GL basis */
        uint64_t *dest = out + j++ * limbs;
        memset(dest, 0, limbs * sizeof(*dest));
        while (bits) {
            const uint64_t *src = rows[__builtin_ctz(bits)];
            for (size_t h = 0; h < limbs; ++h)
                dest[h] ^= src[h];
            bits &= bits - 1;
        }
    }
    for (uint32_t j = 0; j < ell; ++j)
        rows[j] = out + j * limbs;
}

static int scan(const uint64_t *generator, uint32_t n, uint32_t k,
                const uint32_t *sets, uint32_t s, uint32_t count,
                uint32_t threshold, uint64_t *best, uint32_t *used,
                uint64_t *scanned, int article, const uint64_t *basis_seeds,
                int subcode_min)
{
    if (!generator || !sets || !best || !used || !scanned || !n ||
        !k || k > MAX_K || k > n || s > n || threshold > n)
        return -1;
    *used = 0;
    *scanned = 0;
    const size_t limbs = ((size_t)n + 63) / 64;
    const size_t width = limbs * sizeof(uint64_t);
    const uint32_t buffers = (basis_seeds ? 2 * k : k) + 1;
    if (buffers > SIZE_MAX / width || (s && count > SIZE_MAX / s))
        return -1;
    uint64_t best_w = weight(best, limbs);
    if (!best_w) {
        if (!article)
            return -1;
        best_w = (uint64_t)n + 1;
    }
    if (best_w <= threshold)
        return 1;
    uint64_t *tmp = malloc(buffers * width);
    if (!tmp)
        return -1;
    uint64_t *word = tmp + k * limbs;
    uint64_t *rows[MAX_K];
    int status = 0;
    for (uint32_t trial = 0; trial < count; ++trial) {
        memcpy(tmp, generator, k * width);
        for (uint32_t r = 0; r < k; ++r)
            rows[r] = tmp + r * limbs;
        uint32_t ell = k;
        const uint32_t *S = sets + (size_t)trial * s;
        for (uint32_t j = 0; j < s; ++j) {
            const uint32_t c = S[j];
            if (c >= n || (j && c <= S[j - 1])) {
                status = -1;
                goto done;
            }
            const size_t i = c / 64;
            const uint64_t bit = UINT64_C(1) << (c % 64);
            uint32_t p = 0;
            while (p < ell && !(rows[p][i] & bit))
                ++p;
            if (p == ell)
                continue;
            const uint64_t *pivot = rows[p];
            --ell;
            /* Preserve the row order (also fixes the Gray traversal order). */
            memmove(rows + p, rows + p + 1, (ell - p) * sizeof(*rows));
            for (uint32_t r = p; r < ell; ++r)
                if (rows[r][i] & bit)
                    for (size_t h = 0; h < limbs; ++h)
                        rows[r][h] ^= pivot[h];
        }
        if (basis_seeds && ell)
            random_basis(rows, ell, limbs, word + limbs, basis_seeds[trial]);
        ++*used;
        memset(word, 0, width);
        const uint32_t end = UINT32_C(1) << ell;
        for (uint32_t u = 1; u < end; ++u) {
            const uint64_t *row = rows[__builtin_ctz(u)];
            uint32_t w = 0;
            for (size_t h = 0; h < limbs; ++h) {
                word[h] ^= row[h];
                w += (uint32_t)__builtin_popcountll(word[h]);
            }
            if (w && w < best_w) {
                best_w = w;
                memcpy(best, word, width);
                if (!subcode_min && w <= threshold) {
                    *scanned += u;
                    status = 1;
                    goto done;
                }
            }
        }
        *scanned += end - 1;
        /* All earlier attempts missed the threshold, so if the incumbent
         * now meets it, it is the minimum of this fully scanned subcode. */
        if (subcode_min && best_w <= threshold) {
            status = 1;
            goto done;
        }
    }
done:
    free(tmp);
    return status;
}

int direct_cs_scan(const uint64_t *generator, uint32_t n, uint32_t k,
                   const uint32_t *sets, uint32_t s, uint32_t count,
                   uint32_t threshold, uint64_t *best, uint32_t *used,
                   uint64_t *scanned)
{
    return scan(generator,n,k,sets,s,count,threshold,best,used,scanned,0,NULL,0);
}

/* Zero incumbent denotes an empty candidate set in the paper mode. */
int direct_cs_scan_article(const uint64_t *generator, uint32_t n, uint32_t k,
                           const uint32_t *sets, uint32_t s, uint32_t count,
                           uint32_t threshold, uint64_t *best, uint32_t *used,
                           uint64_t *scanned, const uint64_t *basis_seeds)
{
    if (!basis_seeds)
        return -1;
    return scan(generator,n,k,sets,s,count,threshold,best,used,scanned,1,basis_seeds,0);
}

/* Paper I mode: keep the ordered shortened basis, without changing the
 * empty-incumbent semantics of the article scan. */
int direct_cs_scan_article_i(const uint64_t *generator, uint32_t n, uint32_t k,
                             const uint32_t *sets, uint32_t s, uint32_t count,
                             uint32_t threshold, uint64_t *best, uint32_t *used,
                             uint64_t *scanned)
{
    return scan(generator,n,k,sets,s,count,threshold,best,used,scanned,1,NULL,0);
}

/* Paper sampling; finish the current subcode before testing its minimum.
 * A NULL basis_seeds selects I; otherwise use the supplied U seeds. */
int direct_cs_scan_article_subcode_min(const uint64_t *generator, uint32_t n, uint32_t k,
                                       const uint32_t *sets, uint32_t s, uint32_t count,
                                       uint32_t threshold, uint64_t *best, uint32_t *used,
                                       uint64_t *scanned, const uint64_t *basis_seeds)
{
    return scan(generator,n,k,sets,s,count,threshold,best,used,scanned,1,basis_seeds,1);
}
