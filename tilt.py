"""Pure integer and rational certificates for averaged vMF tilts in dimension four."""
from fractions import Fraction as R
from math import factorial as f,comb
from functools import lru_cache
D=10**14
ZERO=0,0
ONE=D,D
def I(a,b=None):
 if b is None:b=a
 return a*D//1,-((-b*D)//1)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
 a,b=x;c,d=y
 t=(a*c,a*d,b*c,b*d)
 return min(t)//D,-(-max(t)//D)
def div(x,y):
 a,b=x;c,d=y
 assert c>0
 return a*D//(c if a<0 else d),-((-b*D)//(d if b<0 else c))
def sq(x):
 a,b=x
 return (0 if a<=0<=b else min(a*a,b*b)//D),-(-max(a*a,b*b)//D)
def mag(x):return max(-x[0],x[1])
def powi(x,n):
 if n==0:return ONE
 return mul(pow2(x,n//2),x) if n%2 else pow2(x,n//2)
def pow2(x,n):return sq(powi(x,n))
def aff(x,k):return (k*x[0],k*x[1]) if k>=0 else (k*x[1],k*x[0])
# A_n(w)=sum_k w^k/(4^k k! (n+2)_k)
def A(n,w):
 v=I(1,R(102,100))
 for k in range(15,0,-1):v=add(ONE,mul(mul(v,w),I(R(1,4*k*(n+1+k)))))
 return v
# Single vMF coefficient m=I2/I1, r_j=I_{j+1}/I1, r_2/m^2 and r_3/m^3 via A_n.
prior=[]
def one():
 L=[10*D]*2;U=[0]*2
 hi=[0]*4
 for j in range(1200):
  a=I(R(j,480),R(j+1,480))
  w=sq(a)
  q=[A(n,w) for n in range(4)]
  g=div(q[1],aff(q[0],4))
  h=mul(a,g)
  rr=[]
  for n in (2,3):
   z=mul(I(R(2**n,f(n+1))),div(mul(q[n],powi(q[0],n-1)),powi(q[1],n)))
   rr.append(z)
   L[n-2]=min(L[n-2],z[0]);U[n-2]=max(U[n-2],z[1])
  prior.append((h[1],rr))
  def slope(t):return div(A(1,t),aff(A(0,t),4))
  up=slope(sq(sub(a,I(R(1,2))))) if j>240 else I(R(1,4))
  lo=slope(sq(add(a,I(R(1,2)))))
  delta=sub(up,lo)
  b=[h[1],mul(a,add(up,lo))[1]//2+1,mul(a,delta)[1]//2+1,mul(add(a,I(R(1,2))),delta)[1]//2+1]
  hi=[max(x,y) for x,y in zip(hi,b)]
 print('one',[float(R(k,D)) for k in L+U+hi],flush=True)
 return L,U,hi
N=16
tail=I(-R(1,10**8),R(1,10**8))
@lru_cache(None)
def terms(n):
 poly=[]
 for k in range((N-n)//2+1):
  for l in range(n//2+1):
   c=R((-1)**l*(n+1)*comb(n-l,l),4**(k+l)*f(k)*f(n+1+k))
   poly.append((n-2*l,k+l,c))
 return [(i,j,tuple(I(c*m) for m in [1,i,j,i*(i-1),i*j,j*(j-1)])) for i,j,c in poly]
shift=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
@lru_cache(None)
def tensor(s,w):
 P=[powi(s,n) for n in range(N+1)]
 Q=[powi(w,n) for n in range(N//2+1)]
 v=[]
 for n in range(N+1):
  z=[ZERO]*6
  for i,j,c in terms(n):
   for a,(a1,a2) in enumerate(shift):
    if i>=a1 and j>=a2:
     z[a]=add(z[a],mul(c[a],mul(P[i-a1],Q[j-a2])))
  v.append(z)
 return v
def coeff(M,m):
 # r_n<=m1**n follows by monotonicity of A_{i+1}/(2(i+2)A_i) in i, or direct coefficient ratios.
 result=[ONE,M]
 filt=[v for x,v in prior if x*508**(m-1)>=M[0]*1000**(m-1)]
 if not filt: return None
 for n in range(2,N+1):
  r=(0,D)
  if n<=3:r=min(y[n-2][0] for y in filt),max(y[n-2][1] for y in filt)
  h=mul(powi(M,n),powi(r,m))
  result.append(h)
 return result
def bound(h,v):
 z=[tail]*6
 for p,row in zip(h,v):
  for i,r in enumerate(row):z[i]=add(z[i],mul(p,r))
 F,S,W,SS,SW,WW=z
 s,w=div(S,F),div(W,F)
 ss=sub(div(SS,F),sq(s))
 sw=sub(div(SW,F),mul(s,w))
 ww=sub(div(WW,F),sq(w))
 # For |v|=1, y=|v.axis|<=1. Upper bound on v^T d2 log K v
 # 2w + 4*positive ww*(v.h)^2 + 4*|sw| |v.h| y + ss*y*y, |h|<=1/2.
 e=mag(sw)
 correction=-(-e*e//(-ss[1])) if -ss[1]>e else 2*e+ss[1]
 H=2*w[1]+max(0,ww[1])+correction
 M=h[1]
 # K_s/F +- deviation relative to M. 2*K_w/F deviation from .24 for m=2.
 err=mag(div(sub(S,mul(M,F)),F))
 res=mag(sub(aff(w,2),I(R(24,100))))//2+1
 return H,err,res,M[1]*505//1000+err+res+1
def run(m,nm=128,ns=16,nw=4):
 lim=R(508,1000)**m
 carry=[0]*4
 cases=[None]*4
 for a in range(nm):
  M=I(lim*a/nm,lim*(a+1)/nm)
  h=coeff(M,m)
  if h is None:continue
  for k in range(ns):
   s=I(R(k,ns)-R(1,2),R(k+1,ns)-R(1,2))
   for l in range(nw):
    w=I(R(l,4*nw),R(l+1,4*nw))
    if sq(s)[0]>w[1]:continue
    result=bound(h,tensor(s,w))
    for i,r in enumerate(result):
     if carry[i]<r:carry[i]=r;cases[i]=(a,k,l)
 print('m',m,'res',[x/D for x in carry],cases,flush=True)
 return carry
def finish():
 q=17
 term=R(5,4)**q*48*q*q/f(q)
 assert term*R(10,9) < R(1,10**8)
 assert R(5,4)*(q+1)/(q*q)<R(1,10)
 _,_,B=one()
 assert all(x*10000<d*D for x,d in zip(B,[5080,5080,350,415]))
 h,e,_,v=run(2,240,32,8)
 assert h*100<26*D and e*10000<195*D and v*10000<1559*D
 assert run(3)[0]*100<26*D
 r=R(1261,10000)
 T=R(129,1000)
 b=R(775,10000)
 g=R(76,1000)
 c=R(394,10000)
 p=R(187,1000)
 k=R(836,1000)
 assert 16*r*r*(1-r*r)>R(1,4)
 assert 16*T*T*(1-T*T)>R(26,100)
 # exp(x) <= 1/(1-x)
 assert R(505,1000)**2*4*(1-R(195,10000))>1
 for x,y in [(g,R(1,4)),(b,R(26,100))]:
  assert (4*x*R(9916,10000)-R(415,10000))**2*(1-R(35,1000))>R(508,1000)**2*y
 assert 1-T*T>R(9916,10000)**2
 assert 4*c*R(9916,10000)>R(1559,10000)
 assert p*p*(1-c)>2*T*T
 q=3*c
 L=1-T*T-k*(1+q)
 H=4-k-2*(1+r)-(1-r)*(1+4*g+p)/3
 X=T*T+3*(b*b+r*(T*T-b*b))-(T*T+q)**2/(1+q)
 assert k*H>1-((1-T*T)/(1+q))**2
 assert (L>0 and H>0 and L*H-X>R(7,10000))
 assert 6*k-5==R(2,125)
 print('verified', 'low',float(L),'high',float(H),'cross',float(X),'margin',float(L*H-X))
if __name__=='__main__':finish()
