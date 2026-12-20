"""Supplement to the single plaquette proof. Python 3, assertions on."""
from fractions import Fraction as R


if not __debug__:
    raise RuntimeError('Assertions are required.')


def Fratio(x):
    # Valid at 0 <= x <= 2. The ratio is F(x)=A1(x²)/(4*A0(x²)).
    assert 0 <= x <= 2
    def series(n, last):
        y = last
        for i in range(10,0,-1):
            y = 1+x*x*y/(4*i*(n+i+1))
        return y
    return series(1,R(101,100))/(4*series(0,R(1)))


k = R(835,1000)
r,u,z,g,q = [R(a,1000) for a in (140,141,278,83,158)]
a, cap = R(11,20), R(541,1000)
A = 1-2*a*R(44,1000)
B = R(582,1000)
assert r*r*(1-r*r) > a*a/16
assert u*u*(1-u*u) > a*a*R(256,1000)/4
assert z*z*(1-u*u) > a*a/4
assert Fratio(2-cap*a) < R(486,1000)**2*A
assert 4*g*g*A > (z*B)**2
assert 4*q*q*A > (z*(R(1,2)+B))**2
assert q > 2*z*B*R(486,1000)
assert 1-r > k

T = u*u
H = 3-k-(1+2*r)
L = 1-T-k*(1+q)
X = (1+2*r)*T+2*(1-r)*g*g-(T+q)**2/(1+q)
assert H > 0 and L > 0
assert H+1+2*r > 2*(T+q)/(1+q)
assert k*H > 1-((1-T)/(1+q))**2
assert H*L-X > R(16,10**4)
assert 1-6*(1-k) == R(1,100)
print('H, L, X, determinant:', H, L, X, H*L-X)
print('Three-variable gap at least',k,'and pinned heat-bath gap at least',1-6*(1-k))

theta,v = R(9,100),R(103,10000)
assert 18*r*theta**2/(2*(1-theta**2/12))<v
assert R(22,5)*v < theta-R(44,1000) and 1/v<100
