"""Layered clocks of Section 4: auxiliary paths, rates, spectra, cost.

Time is measured in units of 1/a, entropy in units of k_B.  Only numpy is needed.
"""
import math
import numpy as np

A = 0.25 * math.gamma(0.75) * math.gamma(0.5) / math.gamma(1.25)
C_STAR = 4 * math.pi * A**2          # = (pi/4) B(3/4,1/2)^2


def cumulative(f, t):
    """Cumulative trapezoidal rule."""
    return np.r_[0.0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))]


def path(k_end, n, fine=400_000):
    """Path with n layers from the curve of Section 2, cut at slope k_end.

    Returns the masses p_1..p_n (input first) and the resistances r_1..r_n
    (r_j between layers j and j+1, r_n to the ground).
    """
    th = np.linspace(0.0, math.acos(k_end), fine + 1)
    k, root = np.cos(th), np.sin(th)
    x = cumulative(np.sqrt(k), th) / (2 * np.sqrt(k))
    y = root - k * x
    f = np.full_like(k, 0.5)
    f[1:] = y[1:] / (x[1:] + k[1:] * y[1:])
    mu = np.exp(-cumulative(f, k))
    T = mu * root
    s = cumulative(1 / mu, x)
    M = T[-1]
    grid = 0.5 * T / M + 0.5 * np.log1p(s) / np.log1p(s[-1])
    idx = np.unique(np.searchsorted(grid, np.linspace(0, 1, n + 1)).clip(0, fine))
    idx[-1] = fine
    return (np.diff(T[idx]) / M)[::-1], (np.diff(s[idx]) * M)[::-1]


def limit_saving(p, r):
    """2 pi (Re Z - R), the saving of the path in the limit of Proposition 4.1."""
    v, cur = 0.0, 1.0
    for pj, rj in zip(p[::-1], r[::-1]):
        v = v + cur * rj
        cur = cur + 1j * pj * v
    behind = np.cumsum(p[::-1])[::-1][1:]          # masses p_{j+1}+...+p_n
    return 2 * math.pi * ((v / cur).real - np.sum(r[:-1] * behind**2))


class Clock:
    """Finite clock with one driven layer (index 0) and the path (p, r) behind it."""

    def __init__(self, p, r, rho, eps, m, margin):
        n = len(p)
        K = np.zeros((n, n))
        for j in range(n - 1):
            c = 1 / r[j]
            K[j, j] += c / p[j]
            K[j, j + 1] -= c / p[j]
            K[j + 1, j + 1] += c / p[j + 1]
            K[j + 1, j] -= c / p[j + 1]
        H = np.eye(n) - np.outer(np.ones(n), p) + rho * K
        g = eps / (1 - eps)
        self.pi = np.r_[eps, (1 - eps) * p]
        sq = np.sqrt(self.pi)

        def exchange(u):
            """Minus the exchange generator, symmetrized."""
            X = np.zeros((n + 1, n + 1))
            X[0, 0], X[0, 1] = u, -u
            X[1, 0] = -g * u / p[0]
            X[1:, 1:] = H
            X[1, 1] += g * u / p[0]
            S = sq[:, None] * X / sq[None, :]
            return 0.5 * (S + S.T)

        # smallest exchange rate u for which the gap of mode 0 is 1 + margin
        lo, hi = 0.2, 3.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if np.linalg.eigvalsh(exchange(mid))[1] < 1 + margin:
                lo = mid
            else:
                hi = mid
        self.S = exchange(hi)
        self.gap0 = np.linalg.eigvalsh(self.S)[1]
        self.D = np.zeros(n + 1)
        self.D[-1] = rho / (p[-1] * r[-1])
        # rates of the driven layer from the exact eigenvalue equation
        col = self.S[1:, 0]
        block = self.S[1:, 1:] + np.diag(self.D[1:]) - (1 - 1j * rho) * np.eye(n)
        Z = col @ np.linalg.solve(block, col)
        self.D[0] = 1 - hi + Z.real
        self.w = np.zeros(n + 1)
        self.w[0] = rho - Z.imag
        self.m, self.rho = m, rho
        t = 2 * math.pi / m
        ratio = self.w[0] / self.D[0] * math.tan(t / 2)
        assert 0 < ratio < 1, "m is too small for positive rates"
        self.sigma = eps * 2 * self.w[0] * math.atanh(ratio) / math.sin(t)
        self.saving = 2 * math.pi * rho - 2 * math.pi * self.sigma / rho

    def block(self, j):
        """Fourier block j of the backward generator, symmetrized."""
        h = math.pi / self.m
        d = (math.sin(j * h) / math.sin(h)) ** 2
        b = math.sin(2 * j * h) / math.sin(2 * h)
        return -self.S - np.diag(d * self.D) + 1j * np.diag(b * self.w)

    def decay_bound(self, j):
        """Lower bound for all decay rates in the modes j, ..., m/2 (Rayleigh quotient)."""
        h = math.pi / self.m
        d = (math.sin(j * h) / math.sin(h)) ** 2
        return np.linalg.eigvalsh(self.S + np.diag(d * self.D))[0]

    def generator(self):
        """Full generator as a dense matrix, built from the jump rates."""
        n, m, sq = len(self.pi), self.m, np.sqrt(self.pi)
        t = 2 * math.pi / m
        up = 0.5 * (self.D / (1 - math.cos(t)) + self.w / math.sin(t))
        down = 0.5 * (self.D / (1 - math.cos(t)) - self.w / math.sin(t))
        rate = -self.S * sq[None, :] / sq[:, None]
        G = np.zeros((n * m, n * m))
        i = np.arange(m)
        for r in range(n):
            G[r * m + i, r * m + (i + 1) % m] += up[r]
            G[r * m + i, r * m + (i - 1) % m] += down[r]
            for s in range(n):
                if s != r:
                    G[r * m + i, s * m + i] += rate[r, s]
        assert G.min() >= 0
        return G - np.diag(G.sum(1))
