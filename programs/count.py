# Number of zeros of the Wronskian in boxes |Re omega| <= S, -0.3 kappa_+ <= -Im omega <= G kappa_+, from the change of its argument along the boundary
# (ordinary floating point numbers, not a proof). S is above the frequency of the photon sphere, S = 1.3 sqrt(L max F) + 0.8, and many times kappa_+.
# Expected for G = 1.5 close to extremality: l = 0: two zeros (0 and the lowest mode); l = 1, 2: none.  Controls: G = nu+1.6 must give one zero for l = 1;
# and at r_+ = 0.38, d/r_+ = 0.06, not close enough to extremality, the box for l = 1 contains the two photon sphere modes.
import cmath, math
import mpmath as mp
from rnds import Hole, Report
T = Report()
def winding(f, c, kmin):
    tot = 0.0
    for a, b in zip(c, c[1:] + c[:1]):
        st = [(a, b, f(a), f(b), 0)]
        while st:
            p, q, fp, fq, k = st.pop(); m = (p + q)/2; fm = f(m); d1 = cmath.phase(fm/fp); d2 = cmath.phase(fq/fm)
            if k >= kmin and abs(d1) < .8 and abs(d2) < .8 and .25 < abs(fm/fp) < 4 and .25 < abs(fq/fm) < 4: tot += d1 + d2
            elif k > 40: return None
            else: st += [(m, q, fm, fq, k + 1), (p, m, fp, fm, k + 1)]
    return tot/(2*math.pi)
def zeros(rp, rel, l, G=1.5, kmin=6):
    b = Hole(rp, mp.mpf(rp)*mp.mpf(rel), float); L = l*(l + 1); Fm = max(b.F(b.rp + (b.rc - b.rp)*i/400) for i in range(1, 400)); S = 1.3*math.sqrt(L*Fm) + .8
    if G is None: G = (-1 + math.sqrt(1 + 4*L/(1 - 6*b.rp**2)))/2 + 1.6
    c = [complex(x*S + .01*b.kp*(x == 0), y*b.kp) for x, y in ((-1, -G), (0, -G), (1, -G), (1, .3), (0, .3), (-1, .3))]
    t = winding(lambda w: b.W_scaled(w, L), c, kmin); return (None if t is None else t + math.floor(G)), S/b.kp                    # 1/Gamma has floor(G) zeros in the box
for rp, rel, l, G, want, name in (('0.25', '0.04', 0, 1.5, 2, ''), ('0.25', '0.04', 1, 1.5, 0, ''), ('0.25', '0.04', 2, 1.5, 0, ''), ('0.1', '0.04', 0, 1.5, 2, ''), ('0.1', '0.04', 1, 1.5, 0, ''),
                                  ('0.25', '0.04', 1, None, 1, 'control: '), ('0.38', '0.06', 1, 1.5, 2, 'control: ')):
    n, S = zeros(rp, rel, l, G); T.check(n is not None and abs(n - want) < .01, "%sr_+ = %s, d/r_+ = %s, l = %d, G = %s, S = %.0f kappa_+: %s zeros, expected %d" % (name, rp, rel, l, G or 'nu+1.6', S, n if n is None else round(n, 3), want))
T.end()
