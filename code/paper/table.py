"""Numbers of Section 7: discretized paths, finite clocks, two dense checks."""
import math
import numpy as np
from clock import C_STAR, Clock, limit_saving, path

print(f"C* = {C_STAR:.10f}\n")

print("limit saving of discretized paths")
for k_end in (1e-1, 1e-3, 1e-5):
    p, r = path(k_end, 3000)
    print(f"  slope {k_end:g}  layers {len(p)}  saving {limit_saving(p, r):.6f}")

print("\nfinite clocks (Fourier modes 0 and 1 computed, modes j >= 2 by a lower bound)")
ROWS = [(6, .1, 10, 1e-3 / 10**1.5), (6, .1, 100, 1e-6), (6, .1, 3000, 1e-3 / 3000**1.5),
        (10, .056, 1000, 1e-8), (20, .0316, 1000, 1e-8), (40, .01, 1000, 1e-8)]
for n, k_end, rho, eps in ROWS:
    p, r = path(k_end, n)
    m = int(300 * math.pi * rho**1.5 / eps)
    c = Clock(p, r, rho, eps, m, margin=eps * 1e-4 / rho)
    ev = np.linalg.eigvals(c.block(1))
    ev = ev[np.argsort(-ev.real)]
    bound = 2 * math.pi * (rho - C_STAR / (4 * math.pi)) ** 2 / rho
    print(f"  layers {n + 1:2d}  rho {rho:5d}  eps {eps:.1e}  m {m:.1e}"
          f"  saving {c.saving:.4f}  limit {limit_saving(p, r):.4f}"
          f"  max by theorem {2 * math.pi * rho - bound:.4f}"
          f"  | gap0-1 {c.gap0 - 1:.1e}  mode 1: {ev[0]:.6f}, next {-ev[1].real:.2f}"
          f"  modes>=2: {c.decay_bound(2):.4f}")

print("\nsmall clocks, all eigenvalues of the full generator")
for n, k_end, rho, eps, m in ((1, .5, 1.5, .05, 300), (2, .3, 2.0, .04, 500)):
    p, r = path(k_end, n)
    c = Clock(p, r, rho, eps, m, margin=1e-3 * eps / rho)
    ev = np.linalg.eigvals(c.generator())
    ev = ev[np.argsort(-ev.real)]
    lead = ev[1]
    dS = 2 * math.pi * c.sigma / abs(lead.imag)
    N = abs(lead.imag) / (2 * math.pi * -lead.real)
    print(f"  states {len(ev)}  leading {np.round(ev[1:4], 6)}  sigma {c.sigma:.5f}"
          f"  sigma a/omega^2 {c.sigma / rho**2:.4f}  saving {4 * math.pi**2 * N - dS:.4f}")
