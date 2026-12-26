#!/usr/bin/env python3
"""Exact arithmetic for Uniform polynomial growth of the Neumann-Dirichlet index shift.

Run with Python 3.8+ and SymPy. No data files, network access or random input.
The sign checks are polynomial certificates on whole parameter ranges.
The matrix examples are regression tests, not proofs of analytic inequalities.
"""
from fractions import Fraction
from itertools import permutations, product
from math import comb

import sympy as sp
from sympy import I, Matrix, Poly, QQ, Rational as Q, cancel, expand, symbols

if not __debug__:
    raise RuntimeError("Run without -O so every assertion is active.")

half = Q(1, 2)
x, y = symbols("x y")  # x >= 0, y > 0 in the sign certificates below


def same(left, right):
    error = cancel(left - right)
    assert error == 0, (left, right, error)


def positive(*values, extra=()):
    """Check positivity on x>=0 with y and any extra variables positive."""
    variables = (x, y) + extra
    sample = dict.fromkeys(variables, 1)
    sample[x] = 0
    for value in values:
        p, q = cancel(value).as_numer_denom()
        if q.subs(sample) < 0:
            p, q = -p, -q
        for term in (p, q):
            polynomial = Poly(term, *variables, domain=QQ)
            assert all(c >= 0 for c in polynomial.coeffs()), (value, term)
            # At least one strictly positive monomial survives even at x=0.
            assert polynomial.eval(sample) > 0, (value, term)


def trace_powers():
    """Sections 2-6. Parametrize every 0 < gamma < (d-2)/d by y > 0."""
    d = 3 + x
    beta = (d - 1) / d
    alpha = (d - 2) / d
    gamma = alpha * y / (1 + y)
    gap = cancel(alpha - gamma)
    same(beta - alpha, 1 / d)
    same(2 * beta - 1, alpha)
    same(gamma / gap, y)
    positive(gamma, gap, beta - alpha, 1 - beta)
    assert [alpha.subs(x, i) for i in range(4)] == [Q(1, 3), half, Q(3, 5), Q(2, 3)]

    # The chord density times m_0^2 has no singularity at either end.
    same((d - 2) - (d - 1) + 2 * 2, 3)
    positive((d - 3) / 2 + 2 * 2)
    # A box costs L_0^(d-1) log^d and supplies L_0^d tests.
    same((d - 1) * (d + 1) + d - d * (d + 1), -1)
    same(d * beta, d - 1)

    # Two evaluation norms contribute one squared norm in (6.3).
    integrations = d + 2
    row_cost = 2 * integrations
    decay = (d - 1) / 2
    positive(integrations - d, 2*d - decay - d, row_cost - 2*d)
    same(1 - decay, -x/2)  # Nonpositive, with equality at d=3.
    recovery = d - 2
    cost = 2*d + recovery + row_cost
    same(cost, 5*d + 2)

    # Independent parameters for all N_0 > 16*cost/gap, 0 < tau < gap/16.
    z, w = symbols("z w")
    depth = 16 * cost / gap + z
    tau = gap * w / (16 * (1 + w))
    eps = gap / 4
    loss = cancel((cost + depth * tau) / depth)
    positive(depth - 2, tau, 1 - tau, gap/16 - tau,
             eps/2 - loss, extra=(z, w))
    index_power = 2 * (beta - eps) - 1
    same(index_power, gamma + gap/2)
    positive(index_power - gamma, alpha - index_power)
    print("PASS  All d>=3 and 0<gamma<(d-2)/d, trace losses and strict index gain")
    print("PASS  Upper limits 1/3, 1/2, 3/5, 2/3 for d=3,4,5,6, all excluded")


def projections():
    """The latitude maps and the powers in the crowding bound of Lemma 8."""
    t, s, a = symbols("t s a")
    curve = Matrix([t, t**2/2, t**3/6])
    first, second = curve.diff(t), curve.diff(t, 2)
    normal = first.cross(second)
    assert normal == Matrix([t**2/2, -t, 1])
    same(normal.dot(curve.diff(t, 3)), 1)
    v = Matrix([1 - t**2, 2*t, 0]) / (1 + t**2)
    same(v.dot(v), 1)
    lam = s / (2*a)
    for sign in (-1, 1):
        endpoint = a*v + Matrix([0, 0, sign*s/2])
        D = Matrix([[-lam/2, 0, sign*half], [0, -lam, 0], [lam, 0, sign]])
        same(endpoint.dot(endpoint), a**2 + s**2/4)
        same(D.det(), sign * lam**2)
        for error in D*endpoint - s*normal/(1 + t**2):
            same(error, 0)

    # y/(1+y) runs over (0,1). The loss in (5.4) is 10^(10*3)*sqrt(zeta).
    tau = y/(1 + y)
    alpha = 2 - tau/8
    root = tau / (8 * 10**30)
    zeta = root**2
    positive(alpha, 2 - alpha, 3 - alpha, root, zeta/2, 1 - zeta)
    lower = 2 - 1 - alpha + 10**30 * root
    upper = -1 + tau
    same(lower, -1 + tau/4)
    same(upper - lower, 3*tau/4)
    positive(upper - lower)
    print("PASS  Both latitude identities, osculating normal and crowding exponents")


def grid_and_cut():
    # Lemma 7. Enumerate nonconstant colorings, including tied populations.
    count = 0
    for dims in ((2, 2, 2), (3, 2, 2)):
        grid = list(product(*(range(v) for v in dims)))
        n = len(grid)
        lines = []
        for axis in range(3):
            rows = {}
            for i, point in enumerate(grid):
                key = point[:axis] + point[axis+1:]
                rows[key] = rows.get(key, 0) | (1 << i)
            lines.append(list(rows.values()))
        full = (1 << n) - 1
        for bits in range(1, full):
            count += 1
            black = bin(bits).count("1")
            m = min(black, n - black)
            minority = bits if black == m else full ^ bits
            hits = [sum(bool(mask & minority) for mask in row) for row in lines]
            assert hits[0] * hits[1] * hits[2] >= m**2
            axis = max(range(3), key=lambda j: Fraction(hits[j], len(lines[j])))
            row = lines[axis]
            occupied = Fraction(hits[axis], len(row))
            mixed = Fraction(sum(0 < (mask & minority) < mask for mask in row), len(row))
            assert occupied**3 >= Fraction(m, n)**2
            assert mixed >= occupied - Fraction(m, n) > 0
    assert count == 4348

    # Lemma 5. Each region has a value and a gradient coordinate.
    # u is zero in the second region and b_W(u-w,w)=0 by construction.
    def form(a, b):
        return a[0]*b[0] - a[1]*b[1] + a[2]*b[2] - a[3]*b[3]

    for j in range(1, 101):
        b = Q(j, 101)
        w = (1, 4, b, 4*b)
        u = (form(w, w), 0, 0, 0)
        v = tuple(a - c for a, c in zip(u, w))
        assert form(v, w) == 0 and form(u, u) > 0
        lhs = v[0]**2 - v[1]**2
        same(lhs, form(u, u) - form(w, w) - (w[2]**2 - w[3]**2))
        gain = w[1]**2 + w[3]**2 - 2*(w[0]**2 + w[2]**2)
        assert lhs >= form(u, u) + gain > form(u, u)
    print("PASS  4348 grid colorings and 100 finite exterior form identities")


def cap_powers(d, a):
    """Start from Candy's mixed-norm condition and the two symbol bounds."""
    n = d - 1
    rho = cancel(2 * a / (a + 1))
    dual = cancel(rho / (rho - 1))
    positive(n - 1, rho - 1, 2 - rho, dual - 2,
             (n + 1) / 2 - 1 / rho - (n + 1) / (2 * rho))
    # Powers of the support scale and the gradient separation in (1.9).
    support = n + 1 - (n + 1) / rho - 2 / rho
    velocity = 1 / rho - 1
    cap = cancel(support + velocity)
    same(cap, d - 1 - (d + 1) / rho)
    positive(support, -velocity)
    theta = cancel(1 - 2 / dual)  # interpolation weight on L-infinity
    same(theta, 2 / rho - 1)
    same(a * theta, 1)
    positive(theta, 1 - theta)
    j, N = d + 1, d + 3
    positive(j - d, N - j)
    near = cancel(cap + 2 * theta + half * (1 - theta))
    far = cancel(cap + (2 * N - 2 * j) * theta
                 - (d - 3) * (1 - theta) / 2)
    same(near, (d - 2) / dual)
    same(far, 2 * theta)
    positive(near, far)
    # The operator bound contributes X^(1-theta), trace norm adds sqrt(r)*X.
    x_power = 1 + (1 - theta)
    x_bound = cancel(half / (2 - x_power))
    same(2 * x_bound, a)
    same(half + x_power * x_bound, a)
    # Radial exponents after division by s^4, and in the weighted HS norm.
    same(d - 1 - 4, d - 5)
    same(d - 2 + 4 - (d - 1), 3)
    positive(2 * N + (d - 3) / 2)
    return rho, near


def bilinear_comparison():
    """Recover the middle column of (1.3) from Appendix A."""
    d = x + 3
    amin = (d + 2) / (d - 2)
    # All d >= 3 and all admissible nonendpoint a.
    rho, gain = cap_powers(d, amin + y)
    same((2 * amin / (amin + 1)), (d + 2) / d)
    positive(rho - (d + 2) / d, gain - 2 * (d - 2) / (d + 2))
    print("PASS  Appendix A cap scaling, strict admissibility, both series and trace powers")

    a3 = Q(17, 3)
    p3, _ = cap_powers(sp.Integer(3), a3)
    same(p3, Q(17, 10))
    # s^(3-5) integrated from M^(-1/3) to 1 loses M^(1/3).
    cutoff_loss = Q(-(3 - 5 + 1), 3)
    gamma3 = (1 - cutoff_loss) / (1 + a3)
    same(gamma3, Q(1, 10))
    assert gamma3 < Q(1, 3)
    # y/(4+4y) parametrizes the entire open interval (0,1/4).
    eps = y / (4 * (1 + y))
    a4 = 3 + 8 * eps
    cap_powers(sp.Integer(4), a4)
    assert 4 - 5 == -1
    gamma4 = Q(1, 4) - eps
    slack = 1 - (1 + a4) * gamma4
    same(slack, 2 * eps + 8 * eps**2)
    positive(eps, gamma4, slack, 1 - slack)
    # The remaining log is bounded by a constant times M^slack for M >= 1.
    same((1 - slack) / (1 + a4), gamma4)
    for d0 in [3, 4]:
        same(1 - d0 * Q(1, d0), 0)  # M u^d at u=c M^(-1/d)
    positive(Q(1, 4) - gamma4, half - Q(1, 4))
    print("PASS  Bilinear comparison, d=3: 1/10 attained, d=4: 0<gamma<1/4")

    d = x + 5
    amin = (d + 2) / (d - 2)
    target = amin + 3 / (d - 1)
    positive(d - 4, 2 * (d - 2) / (d + 2) - half)
    # Keep 1/2 of a power in the layer estimate, then divide by s^3.
    cost = 3 - half
    below = d - 5 + 1
    u_exponent = 1 / (below + cost)
    same(u_exponent, 2 / (2 * d - 3))
    small = 1 - u_exponent * below
    large = u_exponent * cost
    same(small, large)
    same(large, 5 / (2 * d - 3))
    # Solve backwards for a, without asking Candy for equality at his endpoint.
    a = cancel(target - large)
    same(a - amin, (d - 4) / ((d - 1) * (2 * d - 3)))
    positive(cost, below, u_exponent, small, a - amin)
    _, gain = cap_powers(d, a)
    positive(gain - half)
    gamma = cancel(1 / (a + small))
    same(gamma, 1 / target)
    limit = (d - 2) / d
    same(gamma.subs(x, 0), Q(12, 37))
    same(1/gamma - 1/limit, 2/(d - 2) + 3/(d - 1))
    positive(gamma, limit - gamma, 1 - gamma)
    # Without a gain on the layer the same calculation forces the excluded a.
    same(target - 3 / (below + 3), amin)
    print("PASS  Bilinear comparison, d=5: 12/37 attained, "
          "d>=6: ((d+2)/(d-2)+3/(d-1))^(-1) attained")


def short_scales(beta):
    # Bound exponents in powers of M. Positive gaps mean that errors tend to 0.
    h, tail, sigma = -20, -50, -10
    assert 0 < beta < half
    # log(2) > 1/2 by integration on [1,2]. Iteration must pay for a square.
    assert 256 * half > -2 * tail
    assert 2 + max(h, sigma) < 0 and 2 + 2 * max(h, tail) < 0
    assert 1 + max(h, tail) < sigma  # projected divergence is o(sigma)
    assert 10 - 1 - (1 + 1) - 2 * 2 > 0  # h*C after correction for h<=1, ||y||<=||f||
    assert 2**5 > 10  # 2^(-floor(5 log_10 M)) M is bounded
    assert -20 - 5 == -25 > tail
    h_star = -1 + beta / 2
    # a in [M^-25,h_star]. Relative to 1/a the worst error is at h_star.
    loss = beta / 2 + 2 * (1 - beta + h_star)
    assert loss == -beta / 2 < 0 and 1 > Q(2, 10)
    steps = sp.ceiling(48 / beta + 1)
    assert h_star - steps * beta / 2 <= -25
    assert h_star + 1 == beta / 2 == Q(1, 2 * 10**9)
    assert beta / 2 < half and Q(1, 10) < Q(2, 3) and Q(1, 4) < Q(3, 4)
    # The crossing event has length at most t_i-t_j. Check all ways an
    # interval can meet [h/2,h] on an exact grid, including a repeated level.
    h = Q(1, 16)
    for i, j in product(range(1, 25), repeat=2):
        u, v = Q(i, 256), Q(j, 256)
        length = max(0, min(u, h) - max(v, h / 2))
        probability = length / (h / 2)
        assert 0 <= probability <= 1
        assert probability <= 2 * max(0, u - v) / h
    assert 2 * Q(1, 4) == half  # two coordinates in the sum rule
    print("PASS  Weak identity errors, both recurrences, crossing probabilities and short clusters")


def sparse_scales():
    # All numbers are rational, including enlargement losses.
    alpha, delta = Q(2, 10**4), Q(2, 10**6)
    c0, b0, beta = Q(1, 10**7), Q(1, 10**8), Q(1, 10**9)
    short_scales(beta)
    scale = Q(101, 100)  # R=M^scale
    A = b0
    assert 1 < scale and 0 < A < alpha < scale / 2
    K = alpha / scale  # from here through J, exponents are powers of R
    eps1, eps2 = Q(1, 1000), Q(1, 10**8)
    assert 0 < eps2 < eps1 < 1 and eps1 * scale / 2 == Q(101, 200000)
    assert eps1 / 2 > K and A / scale > eps2 / 2
    assert K < Q(1, 1000)
    fine_caps, offsets_max = half, 1 - half
    assert fine_caps + offsets_max <= 1  # packet positions meeting the ball
    assert 1 - 100 < -90 and 1 - 10 < 0  # small norms and small square areas
    assert scale > 1 + delta  # the ambient ball dominates the cluster scale

    # Selected centers have count qt/s. WW gives an additional Delta^(1/2)
    # from density, and loses Delta^(eta+eps1/2). Divide by R^zeta per tube.
    eta, zeta_max = Q(1, 2000), Q(1, 10**4)
    two_ends = eta + eps1 / 2
    assert two_ends == Q(1, 1000)
    incidence = half + half * (half + two_ends) + zeta_max
    coarse = Q(3, 4) + Q(2, 1000)
    assert incidence < coarse
    l_power = 1 + half
    # Supremum bound and squared GIOW-Hoelder bound after eliminating W.
    p = 2 * Q(2 + 1, 2 - 1)
    occ = 2 * (half - 1 / p)
    assert p == 6 and occ == 1 - 2 / p == Q(2, 3)
    sup_R, sup_l = K - half + coarse, 2 - l_power
    dec_R, dec_l = 2 * eta + occ * (K + coarse), occ * (1 - l_power)
    assert sup_l == half and dec_l == -Q(1, 3)
    assert sup_R < Q(253, 1000) and dec_R < Q(504, 1000)
    split = Q(3, 10)
    J = max(Q(253, 1000) + sup_l * split, Q(504, 1000) + dec_l * split)
    assert J == Q(404, 1000) < Q(42, 100)
    broad_sq = 2 * alpha + scale * Q(42, 100)
    assert broad_sq < Q(48, 100) and Q(24, 100) < Q(1, 4) - c0
    print("PASS  Angular selection, two ends, incidence, both packet bounds and logarithmic margins")

    # Strip covering and four row bounds on the complement, in powers of M.
    width = 1 - alpha / 2
    angle = width - (1 - 4 * delta)
    enlarged = width + 6 * delta
    assert 1 - 4 * delta < 1 - 2 * delta and angle < 0
    assert 1 + delta + angle < enlarged
    overlap = 2 * (2 * delta) + enlarged + b0
    assert overlap == 1 + 10 * delta - alpha / 2 + b0 <= 1 - delta
    assert (1 - delta) / 2 < half - c0
    assert 1 + delta - alpha < width
    rows = [(1 - delta / 2) / 2, 1 - (1 + delta) / 2,
            1 - delta - (1 - delta / 2) / 2, 1 - width]
    assert rows == [half - delta / 4, half - delta / 2,
                    half - 3 * delta / 4, alpha / 2]
    assert max(rows) == half - delta / 4
    assert (A + max(rows)) / 2 < Q(1, 4) - c0
    # Low-frequency deletion, planar chord weight and one trace pairing.
    assert 0 < 1 - b0 < 1 - 2 * beta < 1 - beta
    # Inverse transform of the excised symbol costs U^(-2) on scale U.
    assert -2 + 1 == -1 and 4 > 2

    assert 2 * 1 + Q(2 - 3, 2) == Q(3, 2)
    chord = Matrix([2, 1])  # powers of s and (1-s^2/4) in T
    density = Matrix([-1, -half])
    multiplier = Matrix([-1, -half])
    assert chord + density + multiplier == sp.zeros(2, 1)
    op = half - c0 + (1 + 4 + 2) * b0
    rank = 2 * (1 - 2 * beta - half - op)
    assert rank == 2 * c0 - 14 * b0 - 4 * beta > beta > 0
    print("PASS  Strip intersections, narrow rows, multiplier cost, trace pairing and long clusters")


def rellich():
    # Check row curls independently using the first jets of an arbitrary
    # symmetric tensor. No distributional differentiations are simulated.
    a, b, c, u, v = symbols("a b c u v", real=True)
    S = Matrix([[a, b], [b, c]])
    ax, ay, bx, by, cx, cy = symbols("ax ay bx by cx cy", real=True)
    Dx = Matrix([[ax, bx], [bx, cx]])
    Dy = Matrix([[ay, by], [by, cy]])
    curl = Dx[:, 1] - Dy[:, 0]
    for sign in [1, -1]:
        def spin(B):
            return B[0, 0] - B[1, 1] - 2 * I * sign * B[0, 1]
        first = (-Dx.trace() + I * sign * Dy.trace()
                 + spin(Dx) + I * sign * spin(Dy))
        same(first, -2 * curl[1] - 2 * I * sign * curl[0])
    # Reconstruct any symmetric tensor from the two spin components and trace.
    transform = Matrix([[1, 0, 1], [1, -2*I, -1], [1, 2*I, -1]])
    assert transform.det() != 0
    coord = Matrix([x, y])
    g = Matrix([u, v])
    J = Matrix([[0, -1], [1, 0]])
    w = J*g

    def derivative(p, j):
        return expand(p.diff(coord[j]) + sum(p.diff(g[i])*S[i, j] for i in range(2)))

    def divergence(B):
        return expand(sum(derivative(B[j], j) for j in range(2)))

    B1, B2 = w * w.dot(coord), coord * g.dot(g)
    assert divergence(w) == 0
    assert (B2 - B1 - g * g.dot(coord)).applyfunc(expand) == sp.zeros(2, 1)
    def grad(p):
        return Matrix([p.diff(x), p.diff(y)])

    for j in range(2):
        test = sum(g[k] * w.dot(grad(coord[j]*(J.T*coord)[k])) for k in range(2))
        same(test, (B1+B2)[j])
    same(divergence(B1), g.dot(g) + w.dot(S*J.T*coord))
    same(divergence(B2), 2 * (g.dot(g) + g.dot(S*coord)))
    diff = divergence(B2-B1) - divergence(B2)/2
    same(diff, S.trace() * g.dot(coord))
    assert expand(diff + S.trace() * g.dot(coord)) != 0
    print("PASS  Curl identities, quadratic tests and both formal divergences")


def inertia(A):
    """Exact symmetric congruences, including null and zero-diagonal blocks."""
    A = Matrix(A)
    assert A == A.T and all(c.is_Rational for c in A)
    pos = neg = 0
    while A.rows:
        n = A.rows
        pivot = next((i for i in range(n) if A[i, i]), None)
        if pivot is None:
            pair = next(((i, j) for i in range(n) for j in range(i) if A[i, j]), None)
            if pair is None:
                break
            i, j = pair
            # Replace e_i by e_i+e_j in a real symmetric matrix.
            B = sp.eye(n)
            B[j, i] = 1
            A = B.T*A*B
            pivot = i
        A.row_swap(0, pivot)
        A.col_swap(0, pivot)
        h = A[0, 0]
        assert h != 0
        if h > 0:
            pos += 1
        else:
            neg += 1
        A = A[1:, 1:] - A[1:, :1]*A[:1, 1:] / h
    return pos, neg, A.rows


def finite_models():
    # Gram partition test. With all vectors equal, discarding cross terms
    # instead of paying the number of cells would give 16 <= 8.
    G = Matrix([[Q(3, 5), Q(4, 5)*I], [Q(4, 5), Q(3, 5)],
                [Q(5, 13), -Q(12, 13)], [0, I]])
    A = G*G.H
    W = A.multiply_elementwise(A.conjugate()).applyfunc(expand)
    assert inertia(W)[1] == 0
    for labels in product(range(3), repeat=4):
        inside = sum(W[i, j] for i, j in product(range(4), repeat=2)
                     if labels[i] == labels[j])
        assert inside <= sum(W) <= len(set(labels)) * inside
    assert sum(sp.ones(4)) == 2 * (2 * 4) > 2 * 4
    # Nontrivial discrete Fourier compression including its squared factor.
    D = Matrix(3, 2, lambda j, k: I**(j*k)/2)
    F = Matrix(3, 3, lambda i, j: (1 + I**(i-j))/2)
    assert D*D.H == half*F
    same(((D.H*D)**2).trace(), half**2 * sum(F.multiply_elementwise(F.conjugate())))
    assert inertia(sp.ones(2))[0] == 1  # two positive compressions need not add
    print("PASS  81 Gram partitions and a discrete Fourier compression")

    # A two-atom phase average on 24 rational directions. Use a basis of
    # vectors fixed by antipodal conjugation, giving a real symmetric form.
    cloud = sorted({tuple(s*t for s, t in zip(signs, p))
                    for p in permutations((0, 3, 4))
                    for signs in product((-1, 1), repeat=3)})
    assert len(cloud) == 24
    P = Matrix(cloud)/5
    dot = P*P.T
    one = sp.ones(24)
    weight = (one + dot)/2
    C = sp.zeros(24)
    flip = sp.zeros(24)
    for i in range(12):
        j = 23-i
        assert P[i, :] == -P[j, :]
        C[i, i] = C[j, i] = 1
        C[i, j], C[j, j] = I, -I
        flip[i, j] = flip[j, i] = 1
    assert C.H*C == 2*sp.eye(24) and flip*C.conjugate() == C
    examples = {(1, 0, 0): [(2, 6, 16), (2, 8, 14), (8, 14, 2)],
                (1, 2, 3): [(2, 6, 16), (2, 10, 12), (8, 16, 0)]}
    for direction, expected in examples.items():
        phase = Matrix([I**sum(a*b for a, b in zip(p, direction)) for p in cloud])
        K = (one-dot).multiply_elementwise((one+phase*phase.H)/2)
        assert K == K.H and flip*K.conjugate()*flip == K
        results = []
        for N in range(3):
            L = K.multiply_elementwise(weight.applyfunc(lambda z: z**N))
            assert L.trace() == 0
            if N:
                assert all(L[i, 23-i] == 0 for i in range(24))
            results.append(inertia((C.H*L*C).applyfunc(expand)))
            r = results[0][0]
            assert results[-1][0] <= r*comb(3+N, 3) < 24
        assert results == expected and results[2][0] > r
    print("PASS  24 directions, real structure and nonvacuous weighted index bounds")

    # Signs in the Schur complement with a pole on either side of the energy.
    L = sp.diag(3, 2, -5)
    B = Matrix([[2, -1], [3, 0], [6, 0]])
    H = sp.eye(2)
    full = L.row_join(B).col_join(B.T.row_join(H))
    low = H - B[:2, :].T*L[:2, :2].inv()*B[:2, :]
    corrected = H - B.T*L.inv()*B
    assert inertia(low)[0] == 1 < inertia(corrected)[0] == 2
    assert inertia(full) == tuple(a+b for a, b in zip(inertia(L), inertia(corrected)))
    # A multiple level needs a complete initial segment. Test ceiling shifts
    # with and without the finite-dimensional planar defect.
    D, N = [1, 2, 2, 2, 5], [0, 1, 1, 2, 2, 3]
    assert sum(1 for u in D if u < Q(5, 2)) == 4 > 2
    assert sum(u <= D[1] for u in N) - 2 == 3
    assert sum(u < D[1] for u in N) - 2 == 1
    for k in range(1, 33):
        for a in range(1, k*4+1):
            z = Q(a, 4)
            for defect in [0, 1, 3, k]:
                shift = max(1, sp.ceiling(z) - defect)
                assert 1 <= shift <= k
                assert shift == 1 or shift - 1 + defect < z
    print("PASS  Two-sided elimination, repeated levels, ceilings and planar defect")


if __name__ == "__main__":
    print("SymPy", sp.__version__)
    trace_powers()
    projections()
    grid_and_cut()
    bilinear_comparison()
    sparse_scales()
    rellich()
    finite_models()
    print("All exact checks passed.")
