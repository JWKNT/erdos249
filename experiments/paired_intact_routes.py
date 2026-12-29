"""Rational certificate for paired-intact-routes.md. Run with assertions on."""
from fractions import Fraction as F

# The enclosure for rho is deliberately wider than in Weighted.
pl, ph = F(".83498887"), F(".83498888")
ul, uh = F(".76299383"), F(".76299386")
assert ul**2 < pl**3 < ph**3 < uh**2
tl, th = pl - uh, ph - ul
dl, dh = 1 - ph, 1 - pl

k = F("1.066")
beta_r = F(".82369647")
beta_c_upper = (1 - tl * beta_r) / ul
c = F("1.75801863")
a = 1 - (1 - ul) * c
b = a + c
assert F(".58") < a and 1 + uh*c + F(".396")/pl < F("2.82")
assert beta_r < beta_c_upper < F("1.24") and b > k * beta_c_upper
gain = [a*ul*ul, a*ul*tl, b*tl*ul, b*tl*tl,
        (b-k*beta_c_upper)*dl*ul, (b-k*beta_r)*dl*tl]

K = F("12.21")
margin = (F("2.5") - F(61, 2)/K)/11
assert 0 < margin and 11/K + 3*margin < 1
x, y, z = map(F, (".03498740", ".00511946", ".01271070"))
assert x < ul*dl and y + z < ul*tl + x
u, t, d = uh, th, dh
charge = [u*u + 2*(u*d-x), u*t + x-y-z,
          t*u + x+t*d+d*d+y+K*z, t*t+t*d+2*y,
          d*u+d, d*t+d*d]

for label, g, q in zip(("CC", "CR", "RC", "RR", "DC", "DR"), gain, charge):
    print(label, float(F("3.394") * g/q))
    assert F("3.394") * g > F("1.5085") * q
