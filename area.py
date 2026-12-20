"""Exact comparisons for the area-law supplement."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError('Enable assertions')
# Non-backtracking barrier for an arbitrary signed twisted layer.
for d, upper, a in [(4,F(1,2),F(39,10)), (4,F(27,50),F(33,10)), (4,F(11,20),F(31,10)),
                    (4,F(69,100),F(5,4)), (3,F(21,20),F(6,5))]:
    x = upper/4
    deg = 2*(d-1)
    limit = x*(a + 1/a - x/3 + (deg-2)/(1+x/3))
    print('dimension, upper, a, tilted sum:', d, upper, a, limit, float(limit))
    assert 1 < a and 0 < 1-x*a/3 and limit < 1
