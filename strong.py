"""Rigorous estimates for a four-edge plaquette with independent fields."""
import tilt as T
from tilt import D, I, ONE, ZERO, add,sub,mul,div,sq,powi,aff,mag,A,R,f
from math import isqrt
from itertools import combinations, combinations_with_replacement
from functools import lru_cache
if not __debug__:
 raise RuntimeError('Assertions are required')
t=R(11,20)
B=5*t
Rcap=R(541,1000)
tt=I(t)
@lru_cache(None)
def slope(x):
 assert x[0]>=0 and x[1]<=D*12
 return div(A(1,x),aff(A(0,x),4))
def F(a):return slope(sq(a))
def one(K=200):
 T.prior.clear()
 assert (B*K).denominator==(t*K).denominator==1
 hi=[0]*5
 for j in range(int(B*K)):
  a=I(R(j,K),R(j+1,K))
  d2=sq(a)
  v=[A(k,d2) for k in range(4)]
  h=mul(a,div(v[1],aff(v[0],4)))
  rr=[]
  for n in (2,3):
   z=mul(I(R(2**n,f(n+1))),div(mul(v[n],powi(v[0],n-1)),powi(v[1],n)))
   rr.append(z)
  T.prior.append((h[1],rr))
  g=F(a)
  c=sub(g,mul(I(R(1,2)),sub(add(sq(h),aff(g,4)),ONE)))
  up=F(sub(a,tt)) if R(j,K)>=t else I(R(1,4))
  lo=F(add(a,tt))
  hi[0]=max(hi[0],h[1]);hi[1]=max(hi[1],mul(a,up)[1])
  hi[2]=max(hi[2],mul(a,sub(up,g))[1],mul(a,sub(g,lo))[1])
  for k in range(max(0,j-int(t*K)),j+int(t*K)+1):
   d=I(R(k,K),R(k+1,K))
   p=F(d)
   u=sub(p,g);v0=sub(p,c)
   # |u a y + v h|^2 = u^2 a^2 + uv(d^2-a^2) + v(v-u) w
   e=add(mul(sq(u),d2),mul(mul(u,v0),sub(sq(d),d2)))
   e=add(e,mul(mul(v0,sub(g,c)),I(0,t*t)))
   # radial decomposition
   beta=sub(g,c)
   q=add(sq(add(mul(u,d),mul(beta,sub(d,a)))),mul(mul(v0,beta),(0,max(0,I(t*t)[1]-sq(sub(d,a))[0]))))
   hi[3]=max(hi[3],min(e[1],q[1]))
  hi[4]=max(hi[4],mul(a,sub(up,lo))[1]//2+1)
 print('one: R, aU, slope error, residual, half range',*[round(u/D,8) if i!=3 else round((u/D)**.5,8) for i,u in enumerate(hi)],flush=True)
 assert hi[0]<Rcap*D
 return hi

def coeff(M,m):
 result=[ONE,M]
 filt=[v for x,v in T.prior if x*Rcap**(m-1)>=M[0]]
 if not filt:return None
 for n in range(2,T.N+1):
  r=(0,D)
  if n<=3:r=min(y[n-2][0] for y in filt),max(y[n-2][1] for y in filt)
  result.append(mul(powi(M,n),powi(r,m)))
 return result
eps=R(2,10**8)
tail=I(-eps,eps)
def bound(h,v,s,w):
 z=[tail]*6
 for p,row in zip(h,v):
  for i,r in enumerate(row):z[i]=add(z[i],mul(p,r))
 A0,S,W,SS,SW,WW=z
 ds,dw=div(S,A0),div(W,A0)
 ss=sub(div(SS,A0),sq(ds))
 sw=sub(div(SW,A0),mul(ds,dw))
 ww=sub(div(WW,A0),sq(dw))
 # Bound 4ww h^2 + 4sw h z + ss z^2 with |h| <= t and |z| <= 1.
 e=mag(sw)
 l=mul((e,e),I(2*t))[1]
 C=mul(I(4*t*t),(0,max(0,ww[1])))[1]
 C+=-(-l*l//(-ss[1])) if -ss[1]>l else 2*l+ss[1]
 if ss[1]<0:C=min(C,mul(I(4*t*t),(0,max(0,ww[1]-(-e*e//(-ss[1])))))[1])
 if ww[1]<0:C=min(C,max(0,ss[1]-(-e*e//(-ww[1]))))
 H=2*dw[1]+C
 M=h[1]
 c=sub(mul(I(R(1,4)),sub(ONE,h[2])),mul(I(R(1,2)),sub(sq(M),h[2])))
 u=div(sub(S,mul(M,A0)),A0)
 v0=sub(aff(dw,2),c)
 res=add(add(sq(u),mul(sq(v0),w)),aff(mul(s,mul(u,v0)),2))
 return H,mag(u),res[1]
def run(m,nm=240,ns=40,nw=10):
 lim=Rcap**m
 carry=[0]*3
 cases=[None]*3
 for a in range(nm):
  M=I(lim*a/nm,lim*(a+1)/nm)
  h=coeff(M,m)
  if h is None:continue
  for k in range(ns):
   s=I(t*(2*k-ns)/ns,t*(2*k+2-ns)/ns)
   for l in range(nw):
    w=I(t*t*l/nw,t*t*(l+1)/nw)
    if sq(s)[0]>w[1]:continue
    result=bound(h,T.tensor(s,w),s,w)
    for i,r in enumerate(result):
     if carry[i]<r:carry[i]=r;cases[i]=(a,k,l)
 print('m',m,'hessian, slope error, residual',[round(x/D,8) if i<2 else round((x/D)**.5,8) for i,x in enumerate(carry)],cases,flush=True)
 return carry
def kernels():
 assert (B+t)**2<12 and (t*200).denominator==1
 q=T.N+1;z=R(5,2)*t
 assert z*(q+1)/q**2< R(1,10)
 assert 48*q*q*z**q/f(q)*R(10,9)<eps
 a=one()
 b=run(2)
 c=run(3,160,24,6)
 return a,b,c


def sqrtI(x):
 a,b=x
 assert a>=0
 return isqrt(a*D),1+isqrt(b*D)
def smallroot(x):
 return div(aff(x,2),add(ONE,sqrtI(sub(ONE,aff(x,4)))))
def hi(x):return x[1],x[1]
def product(*args):
 v=ONE
 for x in args:v=mul(v,x)
 return v
def delta(n):return I(R(n,1000))
def pd(M):
 # Exact fraction-free elimination
 den=1
 for i in range(4):
  e=M[i][i]
  if e<=0:return False
  for j in range(i+1,4):
   for k in range(j,4):
    z=M[j][k]*e-M[i][j]*M[i][k]
    assert z%den==0
    M[j][k]=z//den
  den=e
 return True

def matrix(N=24,k0=R(835,1000),slack=R(1,10**5)):
 t2=I(t*t)
 V=delta(256)
 k=I(k0)
 d=delta(115)
 e1=delta(44);e2=delta(26)
 b1=delta(33);b2=delta(26)
 A1=I(1-2*t*R(e1[1],D))
 A2=I(1-2*t*R(e2[1],D))
 F0=[];F1=[];F2=[];R1=[];u=[];z=[]
 for i in range(N):
  a0=B*i/N
  a1=B*(i+1)/N
  q=hi(F(I(max(0,a0-t))))
  F0.append(q)
  F1.append(hi(sqrtI(div(F(I(max(0,a0-Rcap*t))),A1))))
  F2.append(hi(sqrtI(div(F(I(max(0,a0-Rcap**2*t))),A2))))
  R1.append(hi(mul(I(a1),F(I(a1)))))
  assert R1[-1][1]<=Rcap*D
  u.append(hi(smallroot(product(t2,q,V))))
  z.append(hi(mul(tt,sqrtI(div(q,sub(ONE,u[-1]))))))
 def g1(i,j):return hi(product(z[i],delta(582),F1[j]))
 def c1(i,j,P):return hi(mul(z[i],add(mul(P,F2[j]),b2)))
 cmax=c1(0,0,sq(I(Rcap)))
 assert 3*cmax[1]<D
 sV=hi(sqrtI(div(V,A1)))
 def b(i,j):return hi(mul(z[i],add(mul(R1[j],sV),b1)))
 def coeff(i,j):
  r=hi(sqrtI(smallroot(product(t2,F0[i],F0[j]))))
  g=g1(i,j)
  p=hi(sqrtI(div(aff(u[i],2),sub(ONE,cmax))))
  H=sub(sub(sub(aff(ONE,4),k),aff(add(ONE,r),2)),div(mul(sub(ONE,r),add(ONE,add(aff(g,4),p))),I(3)))
  assert H[0]>0
  L=sub(sub(mul(H,sub(ONE,k)),sq(d)),I(slack))
  A=add(add(H,ONE),sub(aff(r,3),aff(d,2)))
  E=sub(ONE,r)
  Q=add(sub(mul(k,H),aff(d,2)),sq(d))
  assert Q[0]>0
  return L,A,E,Q
 bsq=[[sq(b(i,j)) for j in range(N)] for i in range(N)]
 pairs=list(combinations(range(4),2))
 comp=[sorted(set(range(4))-{i,j}) for i,j in pairs]
 @lru_cache(None)
 def off(i,j,a,b):
  P=mul(R1[a],R1[b])
  return min(c1(i,j,P)[1],c1(j,i,P)[1])
 @lru_cache(None)
 def diagonal(i,j):return coeff(i,j)
 count=0;bad=0
 for x in combinations_with_replacement(range(N),4):
  L,A,E,Q=diagonal(x[0],x[1])
  M=[[0]*4 for _ in range(4)]
  for i in range(4):
   btotal=sum(bsq[x[i]][x[j]][1] for j in range(4) if j!=i)
   M[i][i]=L[0]-mul(A,u[x[i]])[1]+((-E[1]*btotal)//D)
  for (i,j),(a,b1_) in zip(pairs,comp):
   M[i][j]=-Q[1]*off(x[i],x[j],x[a],x[b1_])//D
  count+=1
  if not pd(M):
   if bad<2:print('failed',x)
   bad+=1
 print('matrix N',N,'k',k0,'slack',slack,'total',count,'fail',bad,flush=True)
 return bad

def finish():
 a,b,c=kernels()
 assert a[1]<delta(582)[0] and a[2]<delta(44)[0] and a[3]<sq(delta(33))[0]
 assert max(b[0],c[0])<delta(256)[0]
 assert b[1]<delta(26)[0] and b[2]<sq(delta(26))[0]
 assert t==R(11,20) and D==10**14 and T.N==16
 assert (4*t**2)*R(256,1000)/4<R(1,10)
 assert matrix()==0
 assert 6*R(835,1000)-5==R(1,100)
 print('verified endpoint',t,'global gap',R(1,100),'Poincare',R(200,3))
if __name__=='__main__':finish()
