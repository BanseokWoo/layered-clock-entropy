"""Numerical example of Section 7: equilibrium exchange with phase-dependent rates.

A driven chain of three rings of l sites is turned into a layered clock with
3l vertex layers, one driven auxiliary layer and l triangle layers, as in the
proof of Lemma 6.2.  The full generator is diagonalized without using symmetry.
"""
import math
import numpy as np

l, m = 30, 30
p = 0.12                      # stationary mass of the driven ring A; B and C share the rest
q = (1 - p) / 2
J, b_star, s = 0.0275, 0.0012, 0.0788   # triangle current, back flow, symmetric B-C flow
up, down = 0.573, 0.063                 # flows along ring A
side = 18.5                             # symmetric flow along rings B and C
fast, mu = 2.0e4, 1.0e-5                # fast flow, mass of each auxiliary layer


def report(name, G, sigma):
    ev = np.linalg.eigvals(G)
    ev = ev[np.argsort(-ev.real)]
    lead = ev[1]
    a, om = -lead.real, abs(lead.imag)
    N, dS = om / (2 * math.pi * a), 2 * math.pi * sigma / om
    print(f"{name}: {len(ev)} states, eigenvalues {np.round(ev[:5], 5)}")
    print(f"  sigma {sigma:.5f}  rho {om / a:.4f}  Delta S {dS:.4f}"
          f"  4 pi^2 N {4 * math.pi**2 * N:.4f}  saving {4 * math.pi**2 * N - dS:.4f}")


def generator(flow, mass):
    assert np.abs(flow.sum(0) - flow.sum(1)).max() < 1e-9 * flow.max()   # stationarity
    G = flow / mass[:, None]
    return G - np.diag(G.sum(1))


A, B, C = (np.arange(l) + r * l for r in range(3))
nxt = (np.arange(l) + 1) % l
sigma = (up - down) * math.log(up / down) + 3 * J * math.log1p(J / b_star)

# the three driven rings
flow = np.zeros((3 * l, 3 * l))
sym = np.zeros_like(flow)                         # part without current
for X, Y in ((B, C), (C, B)):
    sym[X, Y] += s / l
for R in (B, C):
    sym[R, R[nxt]] += side / l
    sym[R[nxt], R] += side / l
flow += sym
for X, Y in ((A, B), (B, C), (C, A)):
    flow[X, Y] += (J + b_star) / l
    flow[Y, X] += b_star / l
flow[A, A[nxt]] += up / l
flow[A[nxt], A] += down / l
mass = np.repeat([p, q, q], l) / l
# On the edges between B and C the symmetric flow and the cycle use the same transitions,
# so the target chain itself produces less entropy than the layered clock.
merged = J * (math.log1p(J / b_star) - math.log1p(J / (b_star + s)))
report("driven target chain", generator(flow, mass), sigma - merged)

# the layered clock: vertex layers 0..3l-1, driven layer 3l, triangle layers 3l+1..4l
layers = 4 * l + 1
cycles = [(A, up / l, down / l)] + [((A[i], B[i], C[i]), (J + b_star) / l, b_star / l)
                                    for i in range(l)]
flow = np.zeros((layers * m, layers * m))
mass_v = mass.copy()
ph = np.arange(m)
step = (ph + 1) % m
for x in range(3 * l):
    flow[x * m + ph, x * m + step] += fast / m / l
    flow[x * m + step, x * m + ph] += fast / m / l
    for y in np.flatnonzero(sym[x]):
        flow[x * m + ph, y * m + ph] += sym[x, y] / m
for c, (seq, a, b) in enumerate(cycles):
    row = (3 * l + c) * m
    at = np.array([seq[i % len(seq)] for i in ph])
    flow[row + ph, row + step] += a * len(seq) / m
    flow[row + step, row + ph] += b * len(seq) / m
    flow[row + ph, at * m + ph] += fast / m / l
    flow[at * m + ph, row + ph] += fast / m / l
    np.subtract.at(mass_v, at, mu / m)
assert mass_v.min() > 0
mass_all = np.repeat(np.r_[mass_v, np.full(l + 1, mu)], m) / m
report("layered clock", generator(flow, mass_all), sigma)
