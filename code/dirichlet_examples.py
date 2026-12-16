from fractions import Fraction
import math
# labels b1,b2,b3 squarefree distinct. roots are b^{3/2} * m.
# alpha_i = (b1/b_i)^{3/2}; Dirichlet: find q<=N with ||q*alpha_i|| small for i=2,3
def run(b1,b2,b3,N):
    a2=(b1/b2)**1.5; a3=(b1/b3)**1.5
    best=None
    for q in range(1,N+1):
        e2=abs(q*a2-round(q*a2)); e3=abs(q*a3-round(q*a3))
        e=max(e2,e3)
        if best is None or e<best[1]:
            best=(q,e)
    q,e=best
    m1=q; m2=round(q*a2); m3=round(q*a3)
    if m2<1 or m3<1: return None
    x=[b1**3*m1*m1, b2**3*m2*m2, b3**3*m3*m3]
    x.sort()
    span=x[2]-x[0]
    return q,e,x,span
def powerful(n):
    d=2; f={}
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return all(v>=2 for v in f.values())

print("Dirichlet simultaneous approximation on labels (1,2,3):")
print(f"{'N':>9} {'q':>9} {'x (smallest)':>22} {'span':>12} {'x^(1/4)':>10} {'ratio':>7} {'all powerful'}")
for N in [10**3,10**4,10**5,10**6,10**7]:
    r=run(1,2,3,N)
    if not r: continue
    q,e,x,span=r
    allp=all(powerful(v) for v in x)
    print(f"{N:>9} {q:>9} {x[0]:>22} {span:>12} {x[0]**0.25:>10.0f} {span/x[0]**0.25:>7.2f}  {allp}")
print()
print("same for labels (2,3,5):")
for N in [10**4,10**5,10**6,10**7]:
    r=run(2,3,5,N)
    if not r: continue
    q,e,x,span=r
    allp=all(powerful(v) for v in x)
    print(f"{N:>9} {q:>9} {x[0]:>22} {span:>12} {x[0]**0.25:>10.0f} {span/x[0]**0.25:>7.2f}  {allp}")
