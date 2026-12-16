from mpmath import mp, zeta, mpf, binomial, factorial, sqrt, log
mp.dps = 60
K = 60
P = [None] + [zeta(mpf(3)*l/2)/zeta(mpf(3)*l) for l in range(1, K+2)]
e = [mpf(1)]
for j in range(1, K+1):
    e.append(sum((-1)**(l-1)*e[j-l]*P[l] for l in range(1, j+1))/j)
def R(k, h, jmax=55):
    h = mpf(h)
    return sum((-1)**(j-k)*binomial(j-2, k-2)*j*e[j]*h**(j-1) for j in range(k, jmax+1))

obs = {
 7: {0.02:9220, 0.04:35980, 0.10:214403, 0.20:797989, 0.40:2749600, 0.60:5329647},
 6: {0.02:908,  0.04:3584,  0.10:21333,  0.20:79125,  0.40:272918,  0.60:528864},
 5: {0.02:73,   0.04:318,   0.10:2057,   0.20:7699,   0.40:26644,   0.60:51979},
}
pairs = {7:{0.02:695408,0.04:1373473,0.10:3302110,0.20:6188881,0.40:10893959,0.60:14426932}}
starts = {7:21691967, 6:2164505, 5:215449}

print("=== triples: observed vs T*R3(h), relative residual ===")
print(f"{'T':>6} {'h':>5} {'observed':>10} {'T*R3':>12} {'rel.resid':>10} {'sigma':>8}")
for p in (5,6,7):
    T = mpf(10)**p
    for h in [0.02,0.04,0.10,0.20,0.40,0.60]:
        pred = T*R(3,h); o = obs[p][h]
        rel = (o-pred)/pred
        sig = (o-pred)/sqrt(pred)
        print(f"1e{p:<4} {h:>5} {o:>10} {mp.nstr(pred,9):>12} {mp.nstr(rel*100,3):>9}% {mp.nstr(sig,3):>8}")
    print()

print("=== does the residual scale like T^(-1/3)?  (secondary zeta(2/3)/zeta(2) X^(1/3) term) ===")
for h in [0.10,0.20,0.40,0.60]:
    r = {}
    for p in (5,6,7):
        T = mpf(10)**p; pred = T*R(3,h)
        r[p] = (obs[p][h]-pred)/pred
    print(f"h={h}: resid 1e5/1e6/1e7 = {mp.nstr(r[5]*100,3)}% {mp.nstr(r[6]*100,3)}% {mp.nstr(r[7]*100,3)}%  "
          f"ratios {mp.nstr(r[5]/r[6],4)} {mp.nstr(r[6]/r[7],4)}   (T^(1/3)=2.154)")

print("\n=== point-count check: powerful numbers in [T^2,4T^2) ===")
c1 = zeta(mpf(3)/2)/zeta(3); c2 = zeta(mpf(2)/3)/zeta(2)
for p in (5,6,7):
    T = mpf(10)**p
    X2, X1 = 4*T*T, T*T
    main = c1*(sqrt(X2)-sqrt(X1))
    sec  = c2*(X2**(mpf(1)/3)-X1**(mpf(1)/3))
    print(f"1e{p}: observed {starts[p]:>10}  main {mp.nstr(main,10):>12}  +secondary {mp.nstr(main+sec,10):>12}"
          f"  resid vs main {mp.nstr((starts[p]-main)/main*100,3)}%")

print("\n=== pairs (k=2) at T=1e7, never tabulated in the draft ===")
T = mpf(10)**7
for h in [0.02,0.04,0.10,0.20,0.40,0.60]:
    pred = T*R(2,h); o = pairs[7][h]
    print(f"h={h:<5} observed {o:>9}  2e2*T*h {mp.nstr(2*e[2]*T*mpf(h),9):>12}  T*R2 {mp.nstr(pred,9):>12}"
          f"  rel {mp.nstr((o-pred)/pred*100,3)}%")

print("\n=== varying-width leading estimates ===")
hs = {4:0.07356, 5:0.06812, 6:0.06308, 7:0.05842}
ob = {4:96, 5:981, 6:8652, 7:75644}
paper_lead = {4:126, 5:1083, 6:9283, 7:79623}
for p in (4,5,6,7):
    T = mpf(10)**p; h = mpf(str(hs[p]))
    lead = 3*e[3]*T*h**2; corr = T*R(3,h)
    print(f"1e{p}: h={hs[p]}  observed {ob[p]:>6}  leading {mp.nstr(lead,8):>10} (paper {paper_lead[p]})"
          f"  T*R3 {mp.nstr(corr,8):>10}  obs/TR3 {mp.nstr(ob[p]/corr,5)}")

print("\n=== chi-square on the ten shape bins at h=0.02, T=1e7 ===")
bins = [940,937,816,988,924,928,911,921,911,944]
n = sum(bins); exp_ = mpf(n)/10
chi2 = sum((mpf(b)-exp_)**2/exp_ for b in bins)
print("n =", n, " expected per bin =", mp.nstr(exp_,6), " chi2 =", mp.nstr(chi2,6), " df = 9")
import math
# survival of chi2_9
def chi2_sf(x, k):
    # k=9 odd -> use series via regularized upper incomplete gamma
    from mpmath import gammainc, gamma
    return gammainc(mpf(k)/2, mpf(x)/2, mp.inf)/gamma(mpf(k)/2)
print("p-value =", mp.nstr(chi2_sf(chi2,9),5))
z = (mpf(816)-exp_)/mp.sqrt(exp_*mpf('0.9'))
print("bin-3 z-score =", mp.nstr(z,4), " two-sided p =", mp.nstr(2*(1-mp.ncdf(abs(z))),4),
      " Bonferroni x10 =", mp.nstr(20*(1-mp.ncdf(abs(z))),4))
print("bin 3 at T=1e6:", 112, "of", 908, "(mean 90.8) -> z =", mp.nstr((mpf(112)-mpf('90.8'))/mp.sqrt(mpf('90.8')*mpf('0.9')),3))
