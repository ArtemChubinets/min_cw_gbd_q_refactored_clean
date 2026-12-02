"""Optimal projective enumeration dimension for the Direct-C_S heuristic.

This module computes the integer ``s`` (number of systematic/coordinate columns
held aside) that minimises a conservative field-operation cost model of the
Direct-C_S algorithm, scanning the *entire* feasible range exactly once per call.

All numerics that could overflow double precision are carried in the log domain
with hand-rolled ``logsumexp`` / ``logaddexp`` and a safe ``log(1 - exp(-x))``;
Gaussian binomials use an O(n) prefix array so each ``[m choose j]_q`` is O(1).
"""

import math

_NEG_INF = float("-inf")


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def _is_prime_power(q):
    """Return True iff integer q >= 2 is p**e for some prime p and e >= 1."""
    if q < 2:
        return False
    n = q
    distinct = 0
    d = 2
    while d * d <= n:
        if n % d == 0:
            distinct += 1
            if distinct > 1:
                return False
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        distinct += 1
    return distinct == 1


def _validate(n, k, q, alpha):
    for name, val in (("n", n), ("k", k), ("q", q)):
        if isinstance(val, bool) or not isinstance(val, int):
            raise ValueError(f"{name} must be an int, got {val!r}")
    if q < 2 or not _is_prime_power(q):
        raise ValueError(f"q must be a prime power >= 2, got {q}")
    if not (n > k >= 1):
        raise ValueError(f"n must satisfy n > k >= 1, got n={n}, k={k}")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValueError(f"alpha must be a real number > 0, got {alpha!r}")
    try:
        finite = math.isfinite(alpha)
    except OverflowError:
        finite = False
    if not finite or alpha <= 0:
        raise ValueError(f"alpha must be a real number > 0 (finite), got {alpha!r}")


# ---------------------------------------------------------------------------
# Gilbert-Varshamov distance (exact integer arithmetic)
# ---------------------------------------------------------------------------

def _d_gv(n, k, q):
    """Minimal t >= 1 with (q**k - 1) * sum_{w=1..t} C(n,w)(q-1)**(w-1) >= q**n - 1."""
    target = q ** n - 1
    coeff = q ** k - 1
    qm1 = q - 1
    C = 1
    S = 0
    pw = 1  # (q-1)**(w-1)
    for w in range(1, n + 1):
        C = C * (n - w + 1) // w
        S += C * pw
        if coeff * S >= target:
            return w
        pw *= qm1
    return n


def _target_weight(d_gv, alpha):
    """t = ceil(alpha * d_GV) (ceil, not round)."""
    prod = alpha * d_gv
    if math.isinf(prod):
        # alpha*d_GV overflowed: t is astronomically large -> infeasible range.
        return 10 ** 30
    return math.ceil(prod)


# ---------------------------------------------------------------------------
# Log-domain numerical helpers
# ---------------------------------------------------------------------------

def _log1mexp(x):
    """log(1 - exp(-x)) for x > 0, stable; returns 0.0 for huge x (underflow)."""
    if x <= 0.0:
        if x == 0.0:
            return _NEG_INF
        raise ValueError("_log1mexp expects x > 0")
    if x >= 709.0:
        return 0.0
    if x < math.log(2.0):
        return math.log(-math.expm1(-x))
    return math.log1p(-math.exp(-x))


def _logaddexp(x, y):
    if x == _NEG_INF:
        return y
    if y == _NEG_INF:
        return x
    if x < y:
        x, y = y, x
    return x + math.log1p(math.exp(y - x))


def _logsumexp(vals):
    m = max(vals)
    if m == _NEG_INF:
        return _NEG_INF
    return m + math.log(sum(math.exp(v - m) for v in vals))


def _log_qm1(m, logq):
    """log(q**m - 1) = m*log q + log1p(-exp(-m*log q))."""
    mlq = m * logq
    return mlq + _log1mexp(mlq)


def _log_p(log_lam):
    """log(1 - exp(-Lambda)) given log(Lambda); p = 1.0 exactly when logLam > 40."""
    if log_lam > 40.0:
        return 0.0
    lam = math.exp(log_lam)
    if lam == 0.0:
        return log_lam  # p ~ Lambda for tiny Lambda
    if lam < 1.0:
        return math.log(-math.expm1(-lam))
    return math.log1p(-math.exp(-lam))


# ---------------------------------------------------------------------------
# Gaussian binomial prefix
# ---------------------------------------------------------------------------

def _gaussian_log_prefix(n, q, logq):
    """A[x] = sum_{i=1..x} log(q**i - 1) for x = 0..n."""
    A = [0.0] * (n + 1)
    for i in range(1, n + 1):
        A[i] = A[i - 1] + _log_qm1(i, logq)
    return A


def _log_gauss(A, mm, j):
    """log [mm choose j]_q = A[mm] - A[mm-j] - A[j]."""
    return A[mm] - A[mm - j] - A[j]


# ---------------------------------------------------------------------------
# Per-s row of the model
# ---------------------------------------------------------------------------

def _compute_row(n, k, q, s, t, logq, loga, log_qm1, log_2n, A):
    nms = n - s  # n - s

    # Lambda_t(s) = a * sum_{w=1..t} C(n-s, w) * (q-1)**(w-1)  (log domain)
    log_terms = []
    logC = math.log(nms)  # C(n-s, 1)
    for w in range(1, t + 1):
        if w > 1:
            logC += math.log(nms - w + 1) - math.log(w)
        log_terms.append(logC + (w - 1) * log_qm1)
    log_Lambda = loga + _logsumexp(log_terms)
    Lambda = math.exp(log_Lambda) if log_Lambda < 709.0 else float("inf")

    # p(s) = 1 - exp(-Lambda)
    log_p = _log_p(log_Lambda)
    p = 1.0 if log_p == 0.0 else math.exp(log_p)

    # Lbar(s) = a * (q**(n-s) - 1) / (q - 1)
    log_Lbar = loga + _log_qm1(nms, logq) - log_qm1
    Lbar = math.exp(log_Lbar) if log_Lbar < 709.0 else float("inf")

    log_enum = log_2n + log_Lbar
    enum = math.exp(log_enum) if log_enum < 709.0 else float("inf")

    # Rank distribution: r in [max(0, k-(n-s)), min(k, s)]
    r_lo = max(0, k - nms)
    r_hi = min(k, s)
    logP = {}
    for r in range(r_lo, r_hi + 1):
        j = k - r
        lg = (r * (nms - k + r) * logq
              + _log_gauss(A, nms, j)
              + _log_gauss(A, s, r)
              - _log_gauss(A, n, k))
        logP[r] = lg
    logZ = _logsumexp(list(logP.values()))

    E_ell = 0.0
    E_ell_sq = 0.0
    log_rank_p = {}
    for r, lg in logP.items():
        pr = math.exp(lg - logZ)
        ell = k - r
        E_ell += ell * pr
        E_ell_sq += ell * ell * pr
        log_rank_p[r] = lg - logZ

    minks = k if k < s else s  # min(k, s)
    prep = (k * s + k * s * minks
            + 2 * n * k * E_ell + 2 * n * E_ell_sq)
    log_prep = math.log(prep)
    logF = _logaddexp(log_prep, log_enum) - log_p

    return {
        "Lambda": Lambda,
        "log_Lambda": log_Lambda,
        "p": p,
        "log_p": log_p,
        "Lbar": Lbar,
        "log_Lbar": log_Lbar,
        "E_ell": E_ell,
        "E_ell_sq": E_ell_sq,
        "prep": prep,
        "enum": enum,
        "logF": logF,
        "log_rank_p": log_rank_p,
    }


# ---------------------------------------------------------------------------
# Solver
# ---------------------------------------------------------------------------

def _solve(n, k, q, alpha):
    _validate(n, k, q, alpha)
    d_gv = _d_gv(n, k, q)
    t = _target_weight(d_gv, alpha)
    s_max = min(k - 1, n - t - 1)
    if s_max < 1:
        raise ValueError(
            f"no feasible s: t={t}, s_max=min(k-1, n-t-1)="
            f"min({k - 1}, {n - t - 1})={s_max}"
        )
    logq = math.log(q)
    log_qm1 = math.log(q - 1)
    log_2n = math.log(2 * n)
    loga = (k - n) * logq + _log1mexp(k * logq) - _log1mexp(n * logq)
    A = _gaussian_log_prefix(n, q, logq)
    rows = {}
    for s in range(1, s_max + 1):
        rows[s] = _compute_row(n, k, q, s, t, logq, loga, log_qm1, log_2n, A)
    return d_gv, t, s_max, rows


def _argmin_logF(rows):
    """Smallest s among those whose logF is within relative tolerance of the min."""
    best_s = None
    best_logF = None
    for s in sorted(rows):
        logF = rows[s]["logF"]
        if best_logF is None:
            best_s = s
            best_logF = logF
        else:
            tol = 1e-12 * max(1.0, abs(best_logF))
            if logF < best_logF - tol:
                best_s = s
                best_logF = logF
    return best_s


def _model_table(n, k, q, alpha):
    """Private diagnostics helper (unstable API). Returns the full model table."""
    d_gv, t, s_max, rows = _solve(n, k, q, alpha)
    return {"d_gv": d_gv, "t": t, "s_max": s_max, "rows": rows}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def optimal_s(n: int, k: int, q: int, alpha: float) -> int:
    """Return the integer s minimising the Direct-C_S field-operation cost model.

    For every feasible s in ``1 <= s <= s_max`` with ``s_max = min(k-1, n-t-1)``
    and ``t = ceil(alpha * d_GV)``, the model computes

        F(s) = (prep(s) + enum(s)) / p(s)

    where

        p(s)     = 1 - exp(-Lambda_t(s)),
        Lambda_t(s) = a * sum_{w=1..t} C(n-s, w) * (q-1)**(w-1),   a = (q**k-1)/(q**n-1),
        Lbar(s)  = a * (q**(n-s) - 1) / (q - 1),
        prep(s)  = k*s + k*s*min(k,s) + 2*n*k*E[ell] + 2*n*E[ell**2],
        enum(s)  = 2*n*Lbar(s),

    and ``ell = k - r`` with r drawn from the exact rank distribution

        P(r) = q**(r*(n-s-k+r)) * [n-s choose k-r]_q * [s choose r]_q / [n choose k]_q.

    The return value is the exact integer argmin of F over the whole feasible
    range, computed by a full scan (no local search). When two s are tied --
    i.e. ``|logF(s1) - logF(s2)| <= 1e-12 * max(1, |logF|)`` -- the smaller s is
    returned.  All computations run in the log domain to avoid overflow of
    q**n, q**(n-s) and Lbar.

    Honest caveat: the result is the optimum of THIS stated heuristic cost
    model in field operations, not a universal minimum of wall-clock time.

    Args:
        n: block length (int).
        k: code dimension (int).
        q: finite-field size, a prime power >= 2 (int).
        alpha: multiplier for the target weight t = ceil(alpha * d_GV) (float).

    Returns:
        The integer s minimising F(s) over the feasible range.

    Raises:
        ValueError: if a parameter is invalid (wrong type, q not a prime power,
            not n > k >= 1, alpha not a positive finite real, or the feasible
            range is empty).
    """
    d_gv, t, s_max, rows = _solve(n, k, q, alpha)
    return _argmin_logF(rows)
