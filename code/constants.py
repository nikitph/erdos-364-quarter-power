from mpmath import mp, zeta, mpf, binomial, factorial

mp.dps = 90

K = 60
P = [None] + [zeta(mpf(3)*l/2) / zeta(mpf(3)*l) for l in range(1, K+2)]

# Newton: j e_j = sum_{l=1}^{j} (-1)^{l-1} e_{j-l} P_l
e = [mpf(1)]
for j in range(1, K+1):
    s = mpf(0)
    for l in range(1, j+1):
        s += (-1)**(l-1) * e[j-l] * P[l]
    e.append(s / j)

print("P1 =", mp.nstr(P[1], 20))
print("P2 =", mp.nstr(P[2], 20))
print("P3 =", mp.nstr(P[3], 20))
W = P[1]
print("W  =", mp.nstr(W, 20))

coef_paper = (P[1]**3 - 3*P[1]*P[2] + 2*P[3]) / 2
print("\n(P1^3-3P1P2+2P3)/2 =", mp.nstr(coef_paper, 20))
print("3*e3               =", mp.nstr(3*e[3], 20))
print("difference         =", mp.nstr(coef_paper - 3*e[3], 5))
print("paper states        2.333009145918...")

print("\n2*e2 =", mp.nstr(2*e[2], 20), " (k=2 leading coeff)")
print("4*e4 =", mp.nstr(4*e[4], 20))
print("5*e5 =", mp.nstr(5*e[5], 20))

# e_j <= W^j / j!
print("\ncheck e_j <= W^j/j! :", all(e[j] <= W**j/factorial(j) for j in range(1, K+1)))

def R(k, h, jmax=50):
    h = mpf(h)
    tot = mpf(0)
    for j in range(k, jmax+1):
        tot += (-1)**(j-k) * binomial(j-2, k-2) * j * e[j] * h**(j-1)
    return tot

T = mpf(10)**7
print("\n h        3e3*T*h^2          T*R3(h)            paper 3e3Th^2   paper T R3(h)")
paper = {0.02: (9332, 9194), 0.04: (37328, 36233), 0.10: (233301, 216557),
         0.20: (933204, 804000), 0.40: (3732815, 2770075), 0.60: (8398833, 5367801)}
for h in [0.02, 0.04, 0.10, 0.20, 0.40, 0.60]:
    lead = 3*e[3]*T*mpf(h)**2
    corr = T*R(3, h)
    a, b = paper[h]
    print(f"{h:<8} {mp.nstr(lead,10):<18} {mp.nstr(corr,10):<18} {a:<15} {b}")

# tail / convergence claims
print("\nterm magnitudes for k=3, h=0.6, j=48..52:")
for j in range(48, 53):
    t = binomial(j-2,1)*j*e[j]*mpf('0.6')**(j-1)
    print("  j=",j, mp.nstr(t, 6))
print("majorant W^51/51! * stuff:", mp.nstr(W**51/factorial(51), 6))
for k in [2,3,4,5]:
    j = 51
    maj = binomial(j-2,k-2)*j*(W**j/factorial(j))*mpf('0.6')**(j-1)
    print(f"  k={k} majorant first omitted term:", mp.nstr(maj, 6))
