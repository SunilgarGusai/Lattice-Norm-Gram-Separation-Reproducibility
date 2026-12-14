from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import lcm,gcd,isqrt
import sympy as S,json
r=Path(__file__).resolve().parent
k,t=S.symbols("k t", integer=True,positive=True)
A=S.Matrix([[6*k,k-1,2*k],[k-1,6*k+2,-1],[2*k,-1,8*k+2]])
B=S.Matrix([[6*k,k,1],[k,6*k+2,2*k],[1,2*k,8*k+2]])
P=S.Matrix([[4,2,0,1],[2,8,3,1],[0,3,10,5],[1,1,5,10]])
Q=S.Matrix([[4,0,1,1],[0,8,1,-4],[1,1,8,2],[1,-4,2,10]])
assert S.expand(A.det()-B.det())==0
# Alternative uniform certificate: generate every integer vector in sphere via recursive norm budget.
def sphere(n,b):
 if n==0:yield ();return
 for a in range(-isqrt(b),isqrt(b)+1):
  for x in sphere(n-1,b-a*a):yield (a,)+x
def norm(M,x):return sum(x[i]*M[i,j]*x[j] for i in range(len(x)) for j in range(len(x)))
def affine(M):
 vals=Counter()
 for x in sphere(3,7):
  if not any(x):continue
  f=S.Poly(norm(M,x),k);a=int(f.nth(1));b=int(f.nth(0))
  if a<=22 and 2*a+b<=46:vals[a,b]+=1
  else:assert a>=22 and 2*a+b>46
 return vals
a,b=affine(A),affine(B);assert b==a+Counter({(22,2):2})
# Exact rational LDL recursion enumerates the ellipsoid, not a coordinate box.
def enumerate_ellipsoid(M,R):
 n=M.rows;L,D=M.LDLdecomposition(hermitian=False);L=[[F(v) for v in row] for row in L.tolist()];D=[F(D[i,i]) for i in range(n)]
 assert min(D)>0
 x=[0]*n
 def rec(i,remain):
  if i<0:yield tuple(x);return
  shift=sum(L[j][i]*x[j] for j in range(i+1,n));rad=remain/D[i]
  # conservative integer radius and exact filtering
  u=isqrt(rad.numerator//rad.denominator)+1;center=(-shift).__floor__()
  for z in range(center-u-1,center+u+2):
   cost=D[i]*(z+shift)**2
   if cost<=remain:
    x[i]=z;yield from rec(i-1,remain-cost)
 yield from rec(n-1,F(R))
def level(M):
 inv=M.inv();return lcm(*(int((inv[i,j]/(2 if i==j else 1)).q) for i in range(M.rows) for j in range(M.cols)))
def extend(M,i,t):
 e=S.eye(4)[:,i];return (2*M).row_join(M*e).col_join((e.T*M).row_join(S.Matrix([[t+M[i,i]/2]])))
levels=[];hist=[];basis=[];witnesses=[]
for M,i in ((P,0),(Q,1)):
 assert M.det()==1729 and level(M)==1729
 assert all(M[j,j]%2==0 for j in range(4))
 H=Counter(int(norm(M,x))//2 for x in enumerate_ellipsoid(M,746));hist.append([H[j] for j in range(374)])
 small=list(enumerate_ellipsoid(M,10))
 for j in range(4):
  assert not any(0<norm(M,x)<M[j,j] and norm(M,x)==sum(x[u]*M[u,j] for u in range(4)) for x in small)
 basis.append(len(small))
 assert min(norm(M,x) for x in small if any(x) and all((x[j]-(j==i))%2==0 for j in range(4)))==M[i,i]
 # unaffected entries force a multiple of 4*1729 in level(2G)
 C=M.adjugate();L=lcm(*(int((S.Rational(C[u,v],4*1729)/(2 if u==v else 1)).q) for u in range(4) for v in range(4) if (u,v)!=(i,i)))
 assert L==4*1729
 witnesses.append(dict(i=i,adjugate=C.tolist(),unaffected_level=L))
 G=extend(M,i,t);assert S.factor(G.det())==27664*t
 for T in list(range(21,81))+[97,127,169,247,273,1729,3458]:
  g=G.subs(t,T);actual=level(2*g);formula=16*lcm(1729,T);assert actual==formula,(T,actual,formula)
  levels.append(dict(base=i,t=T,level=actual,det=int(g.det())))
assert hist[0]==hist[1]
old=json.loads((r/"data/reference_theta.json").read_text())
assert hist[0]==old["theta_counts"]
# exact cumulative Gram power sum on ternary first two shells
def gram2(M):return S.expand(4*M[0,0]**2+4*M[1,1]**2+8*M[0,1]**2)
assert S.expand(gram2(A)-gram2(B))==8-16*k
out=dict(affine_signed_vectors=80,affine_forms=2,det_polynomial=str(S.expand(A.det())),theta_coefficients=len(hist[0]),theta_points=sum(hist[0]),theta_counts=hist[0],base_levels=[1729,1729],basis_vectors_checked=8,small_ellipsoid_points=basis,level_cases=len(levels),level_formula="16*lcm(1729,t)",level_witnesses=witnesses,levels=levels)
(r/"data/arithmetic_results.json").write_text(json.dumps(out,indent=2,default=int))
print("PASS", {k:v for k,v in out.items() if k not in ("theta_counts","level_witnesses","levels")},flush=True)
