from mpmath import mp, zeta, mpf, factorial
mp.dps=40
P=[None]+[zeta(mpf(3)*l/2)/zeta(mpf(3)*l) for l in range(1,12)]
e=[mpf(1)]
for j in range(1,11):
    e.append(sum((-1)**(l-1)*e[j-l]*P[l] for l in range(1,j+1))/j)
print("Point process: roots of powerful numbers, mean density P1 =", mp.nstr(P[1],8), "per unit length")
print("A Poisson process of the same intensity would give coefficient P1^k/(k-1)!")
print()
print(f"{'k':>2} {'actual: k e_k':>16} {'Poisson: P1^k/(k-1)!':>22} {'ratio':>10}")
for k in range(2,7):
    act=k*e[k]; poi=P[1]**k/factorial(k-1)
    print(f"{k:>2} {mp.nstr(act,10):>16} {mp.nstr(poi,10):>22} {mp.nstr(act/poi,6):>10}")
print()
print("equivalently ratio = k! e_k / P1^k  (sub-Poissonian: each label contributes <=1 point)")
