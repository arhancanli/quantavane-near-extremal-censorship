# Numerical illustration of the theorems on the modes of size kappa. gamma = -Im omega; units Lambda = 3; d = r_+ - r_-.
# Each part contains a control: a wrong statement that the program must reject.
import mpmath as mp
from rnds import Hole, secant, Report
T = Report(); mpf = mp.mpf; st = lambda x, n=7: mp.nstr(x, n)

print("1. Comparison with printed values: Cardoso et al., arXiv:1711.10502, Table I, Lambda M^2 = 0.06, Q/Q_max = 0.996, omega/kappa_-")
M = mp.sqrt(mpf('0.02')); r0 = mp.findroot(lambda r: r - 2*r**3 - M, M); Q2 = mpf('0.996')**2*r0**2*(1 - 3*r0**2)
rt = sorted(mp.re(z) for z in mp.polyroots([-1, 0, 1, -2*M, Q2], maxsteps=200, extraprec=100)); b = Hole(rt[2], rt[2] - rt[1])
for l, x in ((0, -0.8539013779j), (1, 3.2426164126 - 0.7958326323j), (1, -1.5003853731j), (2, 5.4796067815 - 0.7754179185j)):
    z = secant(lambda q: b.W(q*b.km, l*(l + 1)), mp.mpc(x)*mpf('1.001'), mp.mpc(x)*mpf('0.999'))
    T.check(abs(z - x) < 1e-9, "l = %d: printed %s, found %s" % (l, x, st(z, 11)))

print("2. The lowest mode, l = 0: gamma = kappa_+(1 + A d + o(d)), A = (r_c^2-r_+^2)/((r_c^2+r_+^2) r_+), and gamma/kappa_- = 1 - c d + o(d)")
for rp in ('0.1', '0.25', '0.38'):
    dev = []; devm = []; raw = []
    for d in ('0.01', '0.005', '0.0025', '0.00125'):
        b = Hole(rp, d); A = (b.rc**2 - b.rp**2)/(b.rc**2 + b.rp**2)/b.rp; c = 2/b.rp + 1/(b.rc - b.rp) - 1/(3*b.rp + b.rc) - A
        q = mp.re(secant(lambda q: b.W(-1j*q*b.kp, 0)/(q*b.kp), 1 + A*b.d*mpf('0.9'), 1 + A*b.d*mpf('1.1')))
        dev.append((q - 1)/b.d - A); devm.append((1 - q*b.kp/b.km)/b.d - c); raw.append((q - 1)/b.d)
        print("   r_+ = %s, r_c = %s, d = %s: gamma/kappa_+ = %s, (gamma/kappa_+ - 1)/d = %s, A = %s, gamma/kappa_- = %s, 1 - c d = %s" % (rp, st(b.rc, 5), d, st(q, 9), st(raw[-1]), st(A), st(q*b.kp/b.km), st(1 - c*b.d)))
    T.check(all(1.6 < dev[i]/dev[i + 1] < 2.6 for i in (1, 2)), "the distance from A halves with d: ratios %s, %s" % (st(dev[1]/dev[2], 4), st(dev[2]/dev[3], 4)))
    T.check(all(1.6 < devm[i]/devm[i + 1] < 2.6 for i in (1, 2)), "the distance from c halves with d: ratios %s, %s" % (st(devm[1]/devm[2], 4), st(devm[2]/devm[3], 4)))
    T.check(not 1.6 < (raw[2] - A/2)/(raw[3] - A/2) < 2.6, "control: with A/2 in place of A it does not halve (%s)" % st((raw[2] - A/2)/(raw[3] - A/2), 4))

print("3. l = 1, 2: gamma/kappa_+ -> nu+1, nu(nu+1) = l(l+1)/(1-6r_+^2)")
for rp in ('0.1', '0.25', '0.38'):
    for l in (1, 2):
        dev = []; guess = None
        for d in ('0.00125', '0.0025', '0.005'):                                     # smallest d first: twice the last distance is the next start value
            b = Hole(rp, d); L = l*(l + 1); nu = (-1 + mp.sqrt(1 + 4*L/(1 - 6*b.rp**2)))/2; g = guess or 9*b.d
            q = mp.mpc(secant(lambda q: b.W(-1j*q*b.kp, L), nu + 1 + g*mpf('0.95'), nu + 1 + g*mpf('1.05'))); dev.insert(0, mp.re(q) - nu - 1); guess = 2*dev[0]
        T.check(all(1.6 < dev[i]/dev[i + 1] < 2.6 for i in (0, 1)) and abs(mp.im(q)) < 1e-15, "r_+ = %s, l = %d, nu+1 = %s: distances %s, %s, %s" % (rp, l, st(nu + 1, 6), st(dev[0], 3), st(dev[1], 3), st(dev[2], 3)))
T.check(abs(mp.re(q) - (l + 1)) > 1, "control: l+1 in place of nu+1 is wrong at r_+ = 0.38, l = 2 (found %s)" % st(mp.re(q), 6))

print("4. The Wronskian W(w), omega = kappa_+ w, at w = 0.3-0.6i, divided by its limit")
w = mp.mpc('0.3', '-0.6'); w2 = mp.mpc(1)
for rp in ('0.1', '0.25', '0.38'):
    for l in (0, 1):
        e = []
        for d in ('0.0025', '0.00125', '0.000625'):
            b = Hole(rp, d); L = l*(l + 1)
            if l == 0: q = b.W(w*b.kp, 0)/(-1j*w*b.kp)/((b.rp**2 + b.rc**2)*mp.rgamma(1 - 1j*w))
            else: nu = (-1 + mp.sqrt(1 + 4*L/(1 - 6*b.rp**2)))/2; q = b.W(w*b.kp, L)/b.W(w2*b.kp, L)*mp.rgamma(nu + 1 - 1j*w2)/mp.rgamma(nu + 1 - 1j*w)
            e.append(abs(q - 1))
        T.check(e[2] < e[1] < e[0] < .1, "r_+ = %s, l = %d%s: |ratio - 1| = %s, %s, %s" % (rp, l, " (W(w)/W(1))" if l else "", st(e[0], 3), st(e[1], 3), st(e[2], 3)))
T.end()
