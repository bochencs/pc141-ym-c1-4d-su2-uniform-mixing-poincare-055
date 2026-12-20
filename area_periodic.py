"""Exact checks for the two-direction estimates in Appendix C.6."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError('Enable Python assertions')


def check(d,T,a,b,m=None):
    x=T/4
    delta=2*(d-1)
    assert 1<b<a and 0<x*a<3
    if m is None:
        C=x*(a+1/a-x/3+(delta-2)/(1+x/3))
        p=1
        q=1-x*a/3
        assert 0<q<=p and C<1
        assert C*b*(a**2+a) < a**3+q
        M=Q(1)
        e=0
    else:
        assert 0<m<1 and 3*m>=delta*T*(1-m**2)
        assert b*m<=1
        C=x*(a+1/a+delta-2-delta*x/3)/(1-x**2/9)
        p=(1-x/(3*a))/(1-x**2/9)
        q=(1-x*a/3)/(1-x**2/9)
        assert 0<q<=p<=1 and C<1
        M=m
        e=1
    # K >= R, so the worst value for R >= 2 occurs at K = R.
    for R in range(2,201):
        r=R-e
        assert 2*C*M*b**R <= p*a**r + q*a**(-r)
    assert 2*C*M*b**200 <= p*a**(200-e)
    print('d, T, a, shift, periodic base',d,T,a,e,b)


for d,T,a,b in [(4,'.50','3.9','2.7'),(4,'.54','3.3','2.3'),
                (4,'.55','3.1','2.2')]:
    check(d,Q(T),Q(a),Q(b))
for d,T,a,b,m in [(4,'.69','1.36','1.17','.702'),
                   (4,'.70','1.23','1.12','.705'),
                   (4,'.705','1.08','1.05','.707'),
                   (4,'.7058','1.025','1.017','.707'),
                   (3,'1.05','1.32','1.15','.705'),
                   (2,'2.395','1.054','1.01','.75')]:
    check(d,Q(T),Q(a),Q(b),Q(m))
