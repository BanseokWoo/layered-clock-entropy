"""Coordinates of the auxiliary curve of Section 2, as used in Figure 2."""
import math
import numpy as np
from clock import A, cumulative

th = np.linspace(0.0, math.acos(1e-4), 400_001)
k, root = np.cos(th), np.sin(th)
x = cumulative(np.sqrt(k), th) / (2 * np.sqrt(k))
y = root - k * x
print(f"c = {2 * A**2:.10f}")
print("curve ", end="")
X = np.r_[np.arange(0, 2, .1), np.arange(2, 4.61, .2)]
print(" ".join(f"({a:.2f},{b:.4f})" for a, b in zip(X, np.interp(X, x, y))))
print("H     ", end="")
Y = np.interp(X[1:], x, y)
print("(0,0) " + " ".join(f"({a:.2f},{a / b - b / a - a * b:.4f})" for a, b in zip(X[1:], Y)))
