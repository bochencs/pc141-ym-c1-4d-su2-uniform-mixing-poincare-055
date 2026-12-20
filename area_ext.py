"""Exact checks for the early stop bound in AREA-EXT.md. No dependencies."""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")


def certificate(d, t, a, m, depth):
    x = t / 4
    delta = 2 * (d - 1)
    assert 0 < x < 1 / (delta - F(1, 3)) and 1 < a and x * a < 3
    assert 0 < m < 1 and 3 * m >= delta * t * (1 - m * m)
    c = x * (a + 1 / a + delta - 2 - delta * x / 3) / (1 - x * x / 9)
    vp = (1 - x / (3 * a)) / (1 - x * x / 9)
    p, q, r = m, m * m, m * m
    for _ in range(depth):
        # Uniform bounds for distance >= 3, >= 2 and >= 1, respectively.
        r_new = min(m * m, x * delta * q)
        q_new = max(r_new, min(m * m, x * (2 * p + (delta - 2) * r)))
        p_new = max(q_new, min(m, x * (1 + (delta - 1) * q)))
        p, q, r = p_new, q_new, r_new
    assert c < 1 and a * p <= vp
    # Decimal output is for convenience only.
    print("dimension", d, "T", t, "a", a, "C", float(c),
          "p", float(p), "margin", float(vp - a * p))


if __name__ == "__main__":
    for dim, upper, tilt, mean, k in [
        (4, ".50", "3.985", ".75", 8),
        (4, ".54", "3.365", ".75", 8),
        (4, ".55", "3.222", ".75", 8),
        (4, ".69", "1.417", ".75", 1),
        (4, ".70", "1.235", ".75", 0),
        (4, ".705", "1.085", ".75", 0),
        (4, ".7058", "1.025", ".75", 0),
        (3, "1.05", "1.432", ".705", 1),
        (2, "2.395", "1.054", ".75", 0),
    ]:
        certificate(dim, F(upper), F(tilt), F(mean), k)
