"""Draw certified bit lengths. Run with python-flint to regenerate height_curve.svg."""
from pathlib import Path
from three import solve, totients

d = 1030
phi = totients(2200)
curve = []
shared = None
for h in range(3, 49):
    stats = solve(d, h, phi, track=True)
    point = []
    for kind in ('odd', 'even'):
        low, high, _ = stats[kind]
        assert low.bit_length() == high.bit_length()
        point.append(low.bit_length())
    curve.append((h, *point))
    if 17 <= h <= 32:
        [odd], [even] = stats['odd_triples'], stats['even_triples']
        if shared is None:
            shared = odd
        assert shared == odd and odd[0] > 0 and even[0] > 0
        assert abs(odd[0]*even[1]-even[0]*odd[1]) == 1
    if h in (16, 33):
        [other] = stats['odd_triples']
        if h == 16:
            previous = other
        else:
            assert previous != shared != other
print('Common (U, A, B) at widths 17 to 32', shared)
print('Bit lengths', [v.bit_length() for v in shared])

# Simple SVG, independent of plotting packages.
def x(h):
    return 74+(h-3)*19

def y(bits):
    return 103+(520-bits)*9

svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="980" height="512" viewBox="0 0 980 512" role="img" aria-label="Minimum peak coefficient at depth 1030. At widths 17 to 32 the optimal odd projection stays fixed.">',
       '<rect width="980" height="512" fill="#fbfcff"/>',
       '<g font-family="system-ui,sans-serif" fill="#192942" font-size="14">']

def label(xx, yy, value, attr=''):
    svg.append(f'<text x="{xx}" y="{yy}" {attr}>{value}</text>')

label(30, 36, 'Minimum peak coefficient at depth 1,030', 'font-size="23" font-weight="650"')
label(30, 63, 'Bit length', 'fill="#52627a"')
svg.append(f'<rect x="{x(17)-8}" y="83" width="{x(32)-x(17)+16}" height="364" fill="#e1eef0"/>')
for b in range(485,521,5):
    svg.append(f'<path d="M74 {y(b)} H929" stroke="#ccd6e0"/>')
    label(60, y(b)+5, b, 'text-anchor="end" fill="#52627a"')
for h in [3, 6, 10, 14, 17, 20, 24, 28, 32, 36, 40, 44, 48]:
    label(x(h), 466, h, 'text-anchor="middle" fill="#52627a"')
label(502, 495, 'Number of columns', 'text-anchor="middle" font-size="15"')
label(x(24)+9, 114, 'Widths 17–32', 'text-anchor="middle" fill="#215855" font-weight="650"')
label(x(24)+9, 136, 'Same optimal odd projection', 'text-anchor="middle" fill="#215855"')
for i, color, title, key in [(2, '#c25928', 'Even pairing, odd first digit', 691),
                             (1, '#1853ab', 'Odd pairing', 519)]:
    coord = ' '.join(f'{x(v[0])},{y(v[i])}' for v in curve)
    style = 'stroke-dasharray="6 4"' if i == 2 else ''
    svg.append(f'<polyline points="{coord}" stroke="{color}" stroke-width="2.5" fill="none" {style}/>')
    svg.append(f'<path d="M{key} 58 h30" stroke="{color}" stroke-width="2.5" {style}/>')
    label(key+37, 63, title, f'fill="{color}"')
    for v in curve:
        if i == 2:
            svg.append(f'<rect x="{x(v[0])-3}" y="{y(v[i])-3}" width="6" height="6" fill="{color}"/>')
        else:
            svg.append(f'<circle cx="{x(v[0])}" cy="{y(v[i])}" r="3" fill="{color}"/>')
svg.append('</g></svg>')
Path(__file__).with_name('height_curve.svg').write_text('\n'.join(svg)+'\n')
