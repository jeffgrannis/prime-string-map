#!/usr/bin/env python3
"""Write a vector poster to stdout. Only the standard library is needed.

    python3 poster.py > Why_Two_Lobes.svg

All curves use the same phase convention and radial scale as the interactive
loop. One turn is 2*pi. The guide circle is the zero-displacement radius.
"""
from math import cos, sin, pi
from xml.sax.saxutils import escape

from Prime_String_Map import loop, loop_parameters


INK = '#102740'
GREEN = '#006957'
BLUE = '#1057c2'
RUST = '#b83f0c'
MUTED = '#40586f'
RULE = '#bed0de'
WHITE = '#ffffff'


def label(x, y, value, size, weight=400, color=INK, anchor='middle', family=None):
    face = f' font-family="{family}"' if family else ''
    print(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}"'
          f' font-weight="{weight}" fill="{color}"{face}>{escape(value)}</text>')


def rule(x, y, end, color=RULE, width=0.8, dashed=False):
    dash = ' stroke-dasharray="3 2"' if dashed else ''
    print(f'<path d="M{x} {y}H{end}" stroke="{color}" stroke-width="{width}"{dash}/>')


def circle(x, y, radius, fill, stroke, width):
    print(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{radius}" fill="{fill}"'
          f' stroke="{stroke}" stroke-width="{width}"/>')


def trace(values, color, width, dashed=False):
    points = ' '.join(f'{x:.3f},{y:.3f}' for x, y in values)
    dash = ' stroke-dasharray="2.8 1.8"' if dashed else ''
    print(f'<polygon points="{points}" stroke="{color}" stroke-width="{width}"'
          f' stroke-linejoin="round" fill="none"{dash}/>')


def angles(count):
    return (2*pi*i/count for i in range(count))


def panel(x, y, p, q):
    params = loop_parameters(p,q)
    m, d, _ = params
    base = 58.5
    scale = base*36/105

    def point(a, val):
        r = base+scale*val
        return x+r*cos(a), y-r*sin(a)

    print(f'<g><title>{p} and {q}, midpoint {m}, gap {q-p}</title>')
    circle(x,y,base,'none','#a9bdcc',0.66)
    width = 1.0 if m < 80 else (0.63 if m < 200 else 0.225)
    trace((point(a,loop(params,a)) for a in angles(m*24)),BLUE,width)
    for sign in (-1,1):
        trace((point(a,sign*cos(d*a)) for a in angles(640)),RUST,1.18,True)
    for j in range(q-p):
        angle = (j+.5)*pi/d
        assert abs(loop(params,angle)) < 1e-12
        circle(*point(angle,0),3.1,INK,WHITE,0.8)
    label(x,y-1,f'{p} & {q}',13.1 if p>99 else 14.4,700)
    label(x,y+15,f'gap {q-p}',11.7,700,GREEN)
    label(x,y+98,f'{m} carrier cycles  ·  {q-p} lobes',13.2,700)
    print('</g>')


def main():
    print('<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="2000"'
          ' viewBox="0 0 576 720" role="img" aria-labelledby="title description"'
          ' font-family="DM Sans, DejaVu Sans, sans-serif">')
    print('<title id="title">Why two lobes?</title>')
    print('<desc id="description">Four pairs of equal-amplitude harmonics on a loop.'
          ' The pairs 41 and 43, and 419 and 421, share two envelope lobes.'
          ' At midpoint 105, the pair 103 and 107 has four lobes while 101 and 109'
          ' has eight. These are geometric consequences of the frequency gap.</desc>')
    print('<rect width="576" height="720" fill="white"/>')
    label(30,27,'JEFF GRANNIS     /     PRIME PAIRS ON A STRING',10.2,700,GREEN,'start')
    label(546,27,'29 DEC 2026     /     1.0',10.2,700,MUTED,'end')
    rule(30,39,546,GREEN,1.1)
    label(29,86,'Why two lobes?',46,700,INK,'start')
    label(31,113,'The midpoint sets the ripples. The gap sets the outline.',16.9,500,INK,'start')
    panel(157,213,41,43)
    panel(419,213,419,421)
    rule(31,328,545)
    panel(157,423,103,107)
    panel(419,423,101,109)
    rule(70,548,89,BLUE,1.7)
    label(96,552,'Combined wave',11.9,400,MUTED,'start')
    rule(233,548,254,RUST,1.4,True)
    label(261,552,'Envelope',11.9,400,MUTED,'start')
    circle(368,548,3,INK,WHITE,0.5)
    label(377,552,'Envelope zeros',11.9,400,MUTED,'start')
    print('<rect x="30" y="569" width="516" height="77" fill="#e6f5ef"/>')
    label(288,593,'Give the two waves equal amplitude and the same phase H.',13.6,700,GREEN)
    label(288,625,'½ [cos(pθ − H) + cos(qθ − H)] = cos(Mθ − H) cos(dθ)',17.65,400,INK,
          family='STIXGeneral, DejaVu Serif, serif')
    label(288,668,'M = (p + q) / 2 is the midpoint.   The gap 2d = q − p counts the lobes.',13.35,500)
    rule(30,684,546)
    label(30,702,'This holds for all integers 0 < p < q, including composite pairs.',10.45,400,MUTED,'start')
    label(546,702,'github.com/jeffgrannis',10.35,700,GREEN,'end')
    print('</svg>')


if __name__ == '__main__':
    main()
