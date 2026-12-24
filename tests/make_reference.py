"""Print reference values for check_mie.c calculated by miepython.

    make reference

Q lines: x m.real m.imag qext qsca qback g tolerance
S lines: x m.real m.imag mu S1.real S1.imag S2.real S2.imag tolerance
"""

import miepython
import numpy as np

INDICES = [0, 0.75, 1.05, 1.33, 1.55, 3.41, 1.33 - 1e-5j, 1.5 - 0.1j, 1.5 - 1j, 3 - 0.01j, 7.2 - 2.65j, 10 - 10j]
SIZES = [0.01, 0.03, 0.07, 0.099, 0.101, 0.15, 0.25, 0.4, 0.7, 1, 1.3, 2, 3.7, 5.213, 10, 31, 100, 700, 5000, 20000]
MU = [-1, -0.5, 0, 0.3, 0.9, 1]


def text(*values):
    """Return the values separated by spaces."""
    return " ".join(f"{float(v) + 0.0:.12g}" for v in values)


print(f"# made by make_reference.py using miepython {miepython.__version__}; do not edit")
print("# Q x m.real m.imag qext qsca qback g tolerance")
print("# S x m.real m.imag mu S1.real S1.imag S2.real S2.imag tolerance")
for m in INDICES:
    m = complex(m)
    for x in SIZES:
        print("Q", text(x, m.real, m.imag, *miepython.efficiencies_mx(m, x), 1e-6))
    for x in (0.05, 0.099, 0.25, 1, 10, 100):
        s1, s2 = miepython.S1_S2(m, x, np.array(MU), norm="wiscombe")
        for mu, a, b in zip(MU, s1, s2):
            print("S", text(x, m.real, m.imag, mu, a.real, a.imag, b.real, b.imag, 1e-6))
