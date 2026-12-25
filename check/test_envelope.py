"""Small exact checks of the envelope construction with ties and constant lines."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from fractions import Fraction as Q
import random
from envelope import lines, breaks, interior, respond, D, S, integer


def test():
    rng = random.Random(7391)
    for count in range(500):
        records = [tuple(float(rng.randint(0,7)) for _ in range(3)) for _ in range(13)]
        data = lines(records,integer(rng.choice((0.,.18,.27,1.)),D),
                     rng.choice(('local','original')),integer(rng.choice((0.,1e-4,.125,1.)),D))
        points = breaks(data)
        e,b,c,t,y,band = data
        for lo,hi in zip(points,points[1:]+[None]):
            base,_ = respond(data,*interior(lo,hi))
            for j in range(len(b)):
                for k in range(len(b)):
                    if b[j] <= b[k]: continue
                    for n in (y[k]-y[j],y[k]-y[j]+band,y[k]-y[j]-band,t[k]-t[j]):
                        x = Q(n,b[j]-b[k])
                        if lo < x and (hi is None or x < hi):
                            z,_ = respond(data,x.numerator,x.denominator)
                            assert z == base, (data,x,lo,hi,z,base)
    print("All 500 finite action sets passed.")


if __name__ == '__main__':
    test()
