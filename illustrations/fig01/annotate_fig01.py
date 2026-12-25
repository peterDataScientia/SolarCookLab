import base64, json
from pathlib import Path
from xml.sax.saxutils import escape

def annotate(folder):
    folder = Path(folder)
    points = json.loads((folder / 'Fig01_anchors_v03.json').read_text())
    png = base64.b64encode((folder / 'Fig01_3D_v03.png').read_bytes()).decode()
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="4400" height="2400" viewBox="0 0 4400 2400">', '<rect width="4400" height="2400" fill="white"/>', f'<image x="400" y="0" width="3600" height="2400" xlink:href="data:image/png;base64,{png}"/>']
    labels = [('Solar reflector', 'right', 350), ('Glass cover', 'left', 850), ('Cooking pot', 'right', 1250), ('Absorber plate', 'left', 1500), ('Rock thermal storage', 'left', 1750), ('Insulation', 'left', 2000), ('Outer casing', 'right', 2050)]
    for name, side, y in labels:
        x0, y0 = points[name]
        x0 += 400
        x = 90 if side == 'left' else 4310
        elbow = 850 if side == 'left' else 3550
        end = 730 if side == 'left' else 3670
        anchor = 'start' if side == 'left' else 'end'
        svg.append(f'<path d="M{x0:.1f},{y0:.1f} L{elbow},{y} H{end}" fill="none" stroke="#344454" stroke-width="5" stroke-linejoin="round"/>')
        svg.append(f'<circle cx="{x0:.1f}" cy="{y0:.1f}" r="10" fill="#344454" stroke="white" stroke-width="3"/>')
        svg.append(f'<text x="{x}" y="{y-18}" text-anchor="{anchor}" font-family="Tahoma, sans-serif" font-size="54" font-weight="700" fill="#172b42">{escape(name)}</text>')
    svg.append('</svg>')
    (folder / 'Fig01_Annotated_v03.svg').write_text('\n'.join(svg), encoding='utf-8')

if __name__ == '__main__':
    annotate(Path(__file__).parent / 'output')
