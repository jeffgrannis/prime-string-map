#!/usr/bin/env python3
"""Two string models for prime pairs. No third-party dependencies.

Examples
    python3 Prime_String_Map.py
    python3 Prime_String_Map.py --loop 41 43
    python3 Prime_String_Map.py --loop 419 421 --detail
    python3 Prime_String_Map.py --loop 103 107
    python3 Prime_String_Map.py 420 --radius 9 --detail
    python3 Prime_String_Map.py 33180 --radius 8 --part pair --detail
    python3 Prime_String_Map.py 420 --radius 9 --omit 103 107
    python3 Prime_String_Map.py --check

The periodic model extracts one angular harmonic per prime from the
Number-n channel in Fold_Atlas.html. Angles are in radians, shifted by
one radian from the original atlas. Positive time advances the wave.
For the pinned model, N is measured on the 4x axis of Why_420.md.
The endpoints in x are (N +/- radius)/4. Units give a length-one string
with tension, density and wave speed one. 'pair' retains primes at N +/- 1.
The results are floating-point evaluations of finite formulas.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from math import cos, exp, fsum, isqrt, log, log1p, pi, sin, sqrt


@dataclass(frozen=True)
class Bend:
    s: float
    force: float
    q: int
    x: float


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def loop_parameters(p, q):
    """Two equal harmonics, one Atlas layer, common floor(log2) phase."""
    if not (2 < p < q <= 1000000 and prime(p) and prime(q)):
        raise ValueError('Specify two odd primes with 2 < p < q <= 1000000.')
    if p.bit_length() != q.bit_length() or not (p & (p+1) and q & (q+1)):
        raise ValueError('This slice requires equal bit lengths and no Mersenne primes.')
    return (p+q)//2, (q-p)//2, p.bit_length()-1


def loop(params, phi, t=0):
    """Right-moving periodic solution. Radius in the drawing is a display choice."""
    m,d,h = params
    return cos(m*(phi-t)-h)*cos(d*(phi-t))


def atlas_term(p, theta):
    """Single prime harmonic in the original coordinates at radius 1/2."""
    return .5*cos(p*theta-(p+p.bit_length()-1))


def check_loop():
    for p,q in [(41,43),(419,421),(103,107),(101,109),(107,109),(569,571),(599,601)]:
        params = loop_parameters(p,q)
        m,d,h = params
        for i in range(201):
            phi = 2*pi*i/201
            for t in (0.,.213,pi/2):
                direct_sum = atlas_term(p,phi+1-t)+atlas_term(q,phi+1-t)
                assert abs(direct_sum-loop(params,phi,t)) < 2e-12
            assert abs(loop(params,phi,pi)+loop(params,phi)) < 2e-12
            assert abs(loop(params,phi,2*pi)-loop(params,phi)) < 2e-12
        for j in range(q-p):
            assert abs(loop(params,(j+.5)*pi/d)) < 1e-14
        # A 256-point angular grid aliases a frequency to its signed residue.
        for k in (p,q):
            alias = (k+128)%256-128
            for j in range(256):
                theta = 2*pi*j/256
                assert abs(atlas_term(k,theta)-.5*cos(alias*theta-(k+h))) < 2e-12


def loads(n, radius=8, part='all', omit=()):
    """Interior slope changes at J = 16*x = k*q. Ignore affine terms."""
    if not (1 < radius < n) or part not in ('all', 'pair', 'rest'):
        raise ValueError('Require 1 < radius < center and part = all, pair or rest')
    a, b = 4*(n-radius), 4*(n+radius)
    h = log1p((b-a)/a)
    out = []
    for k, jump in [(1, 1), (4, -2), (16, -3), (64, 8), (256, -4)]:
        for q in range(max(2, a//k+1), (b-1)//k+1):
            if q in omit or not prime(q):
                continue
            if part != 'all' and ((abs(n-q) == 1) != (part == 'pair')):
                continue
            s = log1p((k*q-a)/a)/h
            out.append(Bend(s, -h*jump*log(q)/(2*sqrt(q)), q, k*q/16))
    return sorted(out, key=lambda e: e.s)


def shape(events, s):
    """Pinned displacement at release. The triangular kernel solves -f''=delta."""
    return fsum(e.force * (min(s, e.s) - s*e.s) for e in events)


def motion(events, s, cycle):
    """Exact ideal-string evolution, zero initial velocity. cycle=1 is a period."""
    def odd(z):
        z %= 2
        return shape(events, z) if z <= 1 else -shape(events, 2-z)
    return (odd(s-2*cycle) + odd(s+2*cycle))/2


def amplitude(events, k):
    return 2*fsum(e.force*sin(k*pi*e.s) for e in events)/(k*pi)**2


def energy(events):
    # At a point load, use its displacement. This includes all modes.
    return fsum(e.force*shape(events,e.s) for e in events)/2


def share(events, k):
    total = energy(events)
    if total <= 0:
        raise ValueError('No displacement in this selection')
    return (k*pi*amplitude(events,k))**2/(4*total)


def direct(x, primes):
    # Check independently from the weights in Why 107?
    def window(t):
        return fsum(log(q)/(2*sqrt(q))*max(0.,log(4)-abs(log(q/t))) for q in primes)
    return window(4*x)-4*window(x/4)


def check():
    if not __debug__:
        raise SystemExit('Run --check without -O or PYTHONOPTIMIZE to enable assertions.')
    check_loop()
    for n,r in [(420,8),(420,9),(342,8),(42,8),(570,8),(33180,8)]:
        a, b = (n-r)/4, (n+r)/4
        events = loads(n,r)
        primes = [q for q in range(2,int(16*b)+1) if prime(q)]
        left,right = direct(a,primes),direct(b,primes)
        for i in range(17):
            s = i/16
            u = direct(a*exp(s*log(b/a)),primes) - ((1-s)*left+s*right)
            assert abs(u-shape(events,s)) < 3e-12
            assert abs(motion(events,s,.5)+shape(events,1-s)) < 1e-14
            assert abs(motion(events,s,1)-shape(events,s)) < 1e-14
        points = [0]+[e.s for e in events]+[1]
        e2 = fsum((shape(events,v)-shape(events,u))**2/(2*(v-u))
                  for u,v in zip(points,points[1:]))
        assert abs(energy(events)/e2-1) < 1e-11
        for k in (1,3):
            # Piecewise integration of f(s) sin(k*pi*s), independently of the jump formula.
            omega = k*pi
            terms = []
            for u,v in zip(points,points[1:]):
                y,z = shape(events,u),shape(events,v)
                terms.append((y*cos(omega*u)-z*cos(omega*v))/omega
                    +(z-y)*(sin(omega*v)-sin(omega*u))/((v-u)*omega**2))
            assert abs(2*fsum(terms)-amplitude(events,k)) < 1e-12
    assert [b.q for b in loads(420)] == [
        1657, 1663, 1667, 1669, 419, 421, 1693, 1697, 1699, 1709
    ]
    assert [b.q for b in loads(420,9) if b.x in (103,107)] == [103,107]
    assert not prime(341) and not prime(343)
    assert round(share(loads(342),3)*100,3) == 74.386
    assert round(share(loads(420,part='pair'),1)*100,3) == 89.100
    assert round(share(loads(420),3)*100,3) == 67.901
    assert round(share(loads(420,9),3)*100,3) == 1.099
    assert round(share(loads(420,9,omit=(103,107)),3)*100,3) == 67.091
    print('Checks passed for the loop, sampling, pinned profile, energy, modes 1 and 3, and return.')


def row(name, ev):
    if not ev:
        print(name, 'No interior force.')
        return
    print(f'{name:27} {len(ev):3d}  {amplitude(ev,1):+.8e}  {amplitude(ev,3):+.8e}'
          f'  {100*share(ev,1):8.3f}%  {100*share(ev,3):8.3f}%')


def main():
    parser = ArgumentParser(description=__doc__.split('Examples')[0])
    parser.add_argument('center', type=int, nargs='?', default=420)
    parser.add_argument('--loop',nargs=2,type=int,metavar=('P','Q'),help='Use the periodic model')
    parser.add_argument('--radius',type=int,default=8)
    parser.add_argument('--part', choices=['all','pair','rest'],default='all',help='Source for --detail')
    parser.add_argument('--omit',type=int,nargs='*',default=[])
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--detail',action='store_true')
    args=parser.parse_args()
    if args.check:
        check()
    if args.loop:
        p,q=args.loop
        try:
            params=loop_parameters(p,q)
        except ValueError as exc:
            parser.error(str(exc))
        m,d,h=params
        print(f'{p} and {q}: carrier {m}, half-gap {d}, phase {h} rad')
        print(f'u(phi,0) = cos({m}*phi - {h}) * cos({d}*phi)')
        print('Envelope zeros per turn:',q-p)
        print('Signed frequencies on the 256-point grid:', *((x+128)%256-128 for x in (p,q)))
        if args.detail:
            print('angle_degrees,displacement,envelope_magnitude')
            for j in range(16*m+1):
                phi=2*pi*j/(16*m)
                print(f'{phi*180/pi:.8f},{loop(params,phi):.10f},{abs(cos(d*phi)):.10f}')
        return
    n,r = args.center,args.radius
    if not (1 < r < n <= 1000000 and r <= 1000):
        parser.error('Use 1 < radius < center <= 1000000 and radius <= 1000.')
    print(f'N = {n}, x in [{(n-r)/4:g}, {(n+r)/4:g}], omitted {args.omit}')
    print('Source                      Bends      A1               A3           E1/E       E3/E')
    for part in ('pair','rest','all'):
        row(part,loads(n,r,part,args.omit))
    if n==420 and r==8 and not args.omit:
        row('all, wider',loads(420,9))
        row('wider, omit 103 and 107',loads(420,9,omit=(103,107)))
        row('control N=342, all',loads(342))
    if args.detail:
        events=loads(n,r,args.part,args.omit)
        print('Interior bends for',args.part)
        for e in events:
            print(f'q={e.q:6d} x={e.x:12.4f} s={e.s:.8f} force={e.force:+.8e}')
        if events:
            for k in range(1,13):
                print(f'Mode {k:2}  {amplitude(events,k):+.9e}  {100*share(events,k):8.4f}%')
            print('Remaining energy fraction',format(1-fsum(share(events,k) for k in range(1,13)),'.9f'))


if __name__ == '__main__':
    main()
