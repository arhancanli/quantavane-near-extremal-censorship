# Radial wave equation on a Reissner-Nordstrom-de Sitter black hole, units Lambda = 3, neutral scalar field without mass, l(l+1) = L.
# A hole is given by r_+ and d = r_+ - r_-. Power series at the horizons, Taylor steps between them. Numerical, not a proof.
import cmath, math
import mpmath as mp
mp.mp.dps = 30

def horizons(rp, d):
    """r_-, r_+, r_c and minus the negative root, from r_-^2+r_+^2+r_c^2+r_-r_++r_-r_c+r_+r_c = 1"""
    rm = rp - d; b = rm + rp; c = rm*rm + rp*rp + rm*rp - 1
    rc = (-b + mp.sqrt(b*b - 4*c))/2
    return rm, rp, rc, rm + rp + rc

def pmul(a, b):
    o = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): o[i + j] += x*y
    return o

def shift(roots, lead, r0):
    """lead*prod(r-root) in powers of r-r0"""
    p = [lead]
    for q in roots: p = pmul(p, [r0 - q, 1])
    return p

class Hole:
    def __init__(s, rp, d, num=mp.mpf):
        s.num = num; h = horizons(mp.mpf(rp), mp.mpf(d)); s.rm, s.rp, s.rc, s.s = [num(v) for v in h]
        s.d = num(mp.mpf(d)); g = lambda r: (s.rc - r)*(r + s.s)/r**2
        s.kp = s.d*g(s.rp)/2; s.km = s.d*g(s.rm)/2; s.kc = (s.rc - s.rm)*(s.rc - s.rp)*(s.rc + s.s)/s.rc**2/2
        s.roots = [s.rm, s.rp, s.rc, -s.s]; s.k = s.rp**2*g(s.rp)
    def F(s, r): return (r - s.rm)*(r - s.rp)*(s.rc - r)*(r + s.s)/r**4
    def taylor(s, r0, u, v, r1, w, L, N):
        """u, u' at r0 -> u, u' at r1"""
        D = shift(s.roots, -1, r0); dD = [k*D[k] for k in range(1, 5)]; r2 = pmul([r0, 1], [r0, 1]); r4 = pmul(r2, r2); h = r1 - r0
        Q2 = pmul(D, D); Q1 = pmul(D, dD); Q0 = [w*w*r4[k] - L*D[k] for k in range(5)]
        q2 = [Q2[j]*h**j for j in range(len(Q2))]; q1 = [Q1[j]*h**(j + 1) for j in range(len(Q1))]; q0 = [Q0[j]*h**(j + 2) for j in range(5)]
        c = [u, v*h]
        for n in range(N):
            S = 0
            for j in range(1, min(n, 8) + 1): S += q2[j]*(n - j + 2)*(n - j + 1)*c[n - j + 2]
            for j in range(0, min(n, 7) + 1): S += q1[j]*(n - j + 1)*c[n - j + 1]
            for j in range(0, min(n, 4) + 1): S += q0[j]*c[n - j]
            c.append(-S/(q2[0]*(n + 2)*(n + 1)))
        return sum(c), sum(k*c[k] for k in range(1, len(c)))/h
    def frobenius(s, side, w, L, N, frac=0.5):
        """the solution that is smooth across r_+ (side '+') or r_c (side 'c'), at a point near this horizon: r, u, u'"""
        r0, k = (s.rp, s.kp) if side == '+' else (s.rc, s.kc)
        others = [q for q in s.roots if q != r0]; R = min(abs(r0 - q) for q in others); x = frac*R if side == '+' else -frac*R
        D = shift(others, -1, r0); xDp = [(j + 1)*D[j] for j in range(4)]
        P2 = pmul(D, D); P1 = pmul(D, xDp); r2 = pmul([r0, 1], [r0, 1]); P0 = [w*w*q for q in pmul(r2, r2)]
        for j in range(4): P0[j + 1] -= L*D[j]
        rho = -1j*w/(2*k); a = [1]
        p2 = [P2[j]*x**j for j in range(7)]; p1 = [P1[j]*x**j for j in range(7)]; p0 = [P0[j]*x**j for j in range(5)]
        for n in range(1, N):
            S = 0
            for j in range(1, min(n, 6) + 1):
                e = n - j + rho; S += (p2[j]*e*(e - 1) + p1[j]*e + (p0[j] if j < 5 else 0))*a[n - j]
            e = n + rho; a.append(-S/(p2[0]*e*(e - 1) + p1[0]*e + p0[0]))
        return r0 + x, sum(a), sum((j + rho)*a[j] for j in range(N))/x
    def W(s, w, L, N=70, tol=0.45):
        """r^2 f (u_+' u_c - u_+ u_c'), u_+ = xi^(-iw/2k_+)(1+...)/Gamma(1-iw/k_+), xi = (r-r_+)/d. The zeros are the modes."""
        mid = s.rp + (s.rc - s.rp)*(s.num(1)/2); r, u, v = s.frobenius('+', w, L, N)
        while r < mid:
            r1 = min(mid, r + s.num(tol)*min(abs(r - q) for q in s.roots)); u, v = s.taylor(r, u, v, r1, w, L, N); r = r1
        rr, U, V = s.frobenius('c', w, L, N)
        while rr > mid:
            r1 = max(mid, rr - s.num(tol)*min(abs(rr - q) for q in s.roots)); U, V = s.taylor(rr, U, V, r1, w, L, N); rr = r1
        D = -(mid - s.rm)*(mid - s.rp)*(mid - s.rc)*(mid + s.s)
        return D*(v*U - u*V)*mp.rgamma(1 - 1j*mp.mpc(w)/s.kp)*(s.num(1)/2)**(-1j*w/(2*s.kp))
    def W_scaled(s, w, L, N=44):
        """ordinary floating point numbers: Gamma(1-iw/k_+)*W times a positive factor; for counting zeros"""
        mid = s.rp + (s.rc - s.rp)*0.5
        def step(r):
            R = min(abs(r - q) for q in s.roots); f = abs(s.F(r))*r*r
            return min(0.4*R, 4*f/(abs(w) + 1e-9), 4*math.sqrt(f)*r/math.sqrt(L + 1e-9))
        r, u, v = s.frobenius('+', w, L, N, min(0.45, 5/(abs(w)/(2*s.kp) + 1e-9)))
        while r < mid:
            r1 = min(mid, r + step(r)); u, v = s.taylor(r, u, v, r1, w, L, N); m = max(abs(u), abs(v)); u /= m; v /= m; r = r1
        rr, U, V = s.frobenius('c', w, L, N, min(0.45, 5/(abs(w)/(2*s.kc) + 1e-9)))
        while rr > mid:
            r1 = max(mid, rr - step(rr)); U, V = s.taylor(rr, U, V, r1, w, L, N); m = max(abs(U), abs(V)); U /= m; V /= m; rr = r1
        return (v*U - u*V)/math.sqrt((abs(u)**2 + abs(v)**2)*(abs(U)**2 + abs(V)**2))

def secant(f, x0, x1, n=30):
    f0, f1 = f(x0), f(x1)
    for _ in range(n):
        if f1 == f0: break
        x2 = x1 - f1*(x1 - x0)/(f1 - f0); x0, f0, x1 = x1, f1, x2; f1 = f(x1)
        if abs(x1 - x0) < mp.mpf(10)**(-20)*abs(x1): break
    return x1

class Report:
    def __init__(s): s.bad = 0
    def check(s, ok, text): s.bad += not ok; print(("ok      " if ok else "FAILED  ") + text, flush=True)
    def end(s): print("RESULT ALL CHECKS PASSED" if not s.bad else "RESULT %d FAILED" % s.bad)
