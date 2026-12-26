# The inequalities that exclude modes, evaluated on the two kinds of paths of the paper (ordinary floating point numbers, not a proof).
# On a path z(s), |z'| = 1, z' = e^(i phi), a = arg r^2, b = (log|r|^2)':  K = sin(phi-beta-a), P = Im(e^(i(phi+beta+a))(omega^2-U)), and
#   K > 0,  K(P+h'+hb) > (|h|+|beta'|/2)^2   is needed everywhere.  Field without mass, units Lambda = 3.
import cmath, math
from rnds import Report
T = Report()

def hole(rp, d):
    rm = rp - d; b = rm + rp; c = rm*rm + rp*rp + rm*rp - 1; rc = (-b + math.sqrt(b*b - 4*c))/2; return rm, rp, rc, rm + rp + rc

def rotated(rp, d, th, L, sig2fac, zero_point=1.0, wrong=False):
    """straight path z = s e^(i theta) through the photon sphere; sigma^2 = sig2fac*max F*L, gamma = kappa_+. Returns the minimum of (K(P+h'+hb)-(|h|+|beta'|/2)^2)/theta^2"""
    rm, rp, rc, s0 = hole(rp, d); f = lambda r: (r - rm)*(r - rp)*(rc - r)*(r + s0)/r**2; kp = d*(rc - rp)*(rp + s0)/rp**2/2
    M = (rm + rp)*(rm*rp + rc*s0)/2; Q2 = rm*rp*rc*s0; rph = (3*M + math.sqrt(9*M*M - 8*Q2))/2; F = lambda r: f(r)/r**2; Fm = F(rph)
    sig2 = sig2fac*Fm*L; w2 = complex(math.sqrt(sig2), -kp)**2; e = cmath.exp(1j*th); c1 = 1e99
    def rk(r, hs, k, sgn):
        R = lambda r: sgn*k*f(r); k1 = R(r); k2 = R(r + hs*k1/2); k3 = R(r + hs*k2/2); k4 = R(r + hs*k3); return r + hs*(k1 + 2*k2 + 2*k3 + k4)/6
    for sgn in (-1, 1):
        r = complex(rph); s = 0.0
        while s < 2: r = rk(r, .01, e, sgn); s += .01; c1 = min(c1, -F(r).imag/th/s**2)
    H = zero_point*math.sqrt(c1*L)/4; worst = 1e99
    for sgn in (-1, 1):
        r = complex(rph); s = 0.0; rr = rph; ramp = None
        while min(abs(r - rp), abs(r - rc)) > 1e-9:
            hs = .02*min(1.0, max(.02, abs(s))) if abs(s) < 1 else .02*abs(s); hs = min(hs, .05*abs(r - rp)/abs(f(r)), .05*abs(r - rc)/abs(f(r)))
            r = rk(r, hs, e, sgn); rr = rk(rr, hs, 1, sgn).real; s += sgn*hs
            if ramp is None and F(rr) <= sig2/L/4: ramp = abs(s)
            eta = 0 if ramp is None else th*min(1, abs(s) - ramp); etap = 0 if ramp is None or abs(s) - ramp > 1 else sgn*th
            ap = (2*f(r)/r*e).imag; b = (2*f(r)/r*e).real; K = math.sin(-2*th - eta if wrong else 2*th - eta); P = (cmath.exp(1j*eta)*(w2 - L*F(r))).imag
            if abs(s) <= 1: h = th*H*s; hp = th*H
            elif abs(s) <= 2: h = th*H*sgn*(2 - abs(s)); hp = -th*H
            else: h = hp = 0
            worst = min(worst, (K*(P + hp + h*b) - (abs(h) + abs(etap - ap)/2)**2)/th**2)
    return worst

def broken(rp, d, p1, siglam, beta0=.1, wrong=False):
    """broken path at the event horizon, p1 = kappa_+ rho_1, siglam = sigma/kappa_+, gamma = kappa_+. Returns the minimum of (4KP-beta'^2)/sigma^2 and of K"""
    rm, rp, rc, s0 = hole(rp, d); g = lambda r: (rc - r)*(r + s0)/r**2; gp = g(rp); k = d*gp/2
    X = lambda y: d/(cmath.exp(-2*k*y) - 1) if -2*k*y.real < 600 else 0j; F = lambda x: x*(x + d)*g(rp + x)/(rp + x)**2
    sig = siglam*k; r1 = p1/k; L = 40*sig*sig/F(X(complex(-r1))).real; w2 = complex(sig, -k)**2
    t1 = math.tan(beta0/2); t2 = math.tan(1.25*beta0)*(-1 if wrong else 1); l1 = min(r1, 1/k); lb = min(r1/2, 1/k); worst = 1e99
    def point(y, yp, be, bedot):
        nonlocal worst
        x = X(y); r = rp + x; dz = gp/g(r); phi = cmath.phase(yp) + cmath.phase(dz); a = 2*cmath.phase(r); sp = abs(yp*dz)
        K = math.sin(phi - be - a); P = (cmath.exp(1j*(phi + be + a))*(w2 - L*F(x))).imag; worst = min(worst, (4*K*P - (bedot/sp)**2)/sig**2, K)
    for i in range(4001):
        u = i/4000; be = -math.pi/2 + (math.pi/2 - beta0)*u; point(complex(-(r1 - lb + lb*u), 0), 1, be, (math.pi/2 - beta0)/lb)
        rho = r1 + l1*u; point(complex(-rho, -t1*(rho - r1)), complex(1, t1), -beta0, 0)
        rho = r1 + l1 + (400/k + 100*r1)*u**3; point(complex(-rho, -(t1*l1 + t2*(rho - r1 - l1))), complex(1, t2), -beta0, 0)
    return worst

print("1. Rotated path: (r_+, d, theta, L, sigma^2/(L max F)): minimum")
for a in ((.25, 1e-7, .05, 1e6, 1.0), (.25, 1e-7, .05, 1e6, .3), (.25, 1e-7, .05, 1e6, 3.), (.25, 1e-7, .02, 1e7, 1.0), (.1, 1e-7, .05, 1e6, 1.0), (.38, 1e-7, .05, 1e7, 1.0), (.25, 1e-7, .05, 1e6, .1)):
    q = rotated(*a); T.check(q > 0, "%s: %.3g" % (a, q))
q = rotated(.25, 1e-7, .05, 1e6, 1.0, zero_point=0.0); T.check(q < 0, "control: without the function h the condition fails at the photon sphere (%.3g)" % q)
q = rotated(.25, 1e-7, .05, 1e6, 1.0, wrong=True); T.check(q < 0, "control: wrong sign of the angle (%.3g)" % q)
print("2. Broken path: (r_+, d, kappa_+ rho_1, sigma/kappa_+): minimum")
for a in ((.25, 1e-8, 1e-4, 1e7), (.25, 1e-8, .1, 1e4), (.25, 1e-8, 1., 1e4), (.25, 1e-8, 5., 1e4), (.1, 1e-9, 1e-3, 1e6), (.38, 1e-8, .3, 1e4)):
    q = broken(*a); T.check(q > 0, "%s: %.3g" % (a, q))
q = broken(.25, 1e-8, .1, 1e4, wrong=True); T.check(q < 0, "control: last segment bent the wrong way (%.3g)" % q)
T.end()
