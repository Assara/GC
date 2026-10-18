from pathlib import Path
from html import escape
from math import hypot
import subprocess

root=Path(__file__).resolve().parent
terms=[]
for line in (root/'cycle.txt').read_text().splitlines():
    if line.startswith('#'): continue
    coefficient,raw=line.split(':')
    a=list(map(int,raw.split()))
    terms.append((int(coefficient),a[:2],list(zip(a[2::2],a[3::2]))))
p=['<svg xmlns="http://www.w3.org/2000/svg" width="595pt" height="842pt" viewBox="0 0 595 842">', '<rect width="595" height="842" fill="white"/>']
def text(x,y,s,size=10,color='#192939',bold=False):
    p.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans" font-size="{size}" fill="{color}" font-weight="{"bold" if bold else "normal"}">{escape(s)}</text>')
def line(x,y,X,Y,color='#33495a',arrow=True):
    p.append(f'<path d="M{x},{y} L{X},{Y}" stroke="{color}" stroke-width="1.3" fill="none"/>')
    if arrow:
        dx,dy=X-x,Y-y; n=hypot(dx,dy);ux,uy=dx/n,dy/n
        p.append(f'<path d="M{X-6*ux+2.6*uy},{Y-6*uy-2.6*ux} L{X},{Y} L{X-6*ux-2.6*uy},{Y-6*uy+2.6*ux}" stroke="{color}" stroke-width="1.3" fill="none"/>')
text(30,36,'A tetrahedron lift to wheeled hoLieB',21,bold=True)
text(30,58,'(c,d) = (0,1)   •   1 input + 1 output   •   degree −2   •   loop order 3',10)
text(30,79,'z = −3 G₁ − 3 G₂ − 3 G₃ − 3 G₄ + G₅',15,bold=True)
for i,(coefficient,hairs,edges) in enumerate(terms):
    cx=155+285*(i%2);cy=205+220*(i//2)
    text(cx-120,cy-105,f'G{i+1}     coefficient {coefficient:+d}',12,bold=True)
    attachment=next(b for a,b in edges if a==0)
    others=[v for v in range(1,5) if v!=attachment]
    pos={0:(cx,cy-74),attachment:(cx,cy-33),others[0]:(cx-65,cy+54),others[1]:(cx+65,cy+54),others[2]:(cx,cy+23)}
    for j,(target,source) in enumerate(edges):
        x,y=pos[source];X,Y=pos[target];dx,dy=X-x,Y-y;n=hypot(dx,dy);ux,uy=dx/n,dy/n
        line(x+8*ux,y+8*uy,X-9*ux,Y-9*uy)
        lx,ly=(x+X)/2+5*uy,(y+Y)/2-5*ux
        p.append(f'<circle cx="{lx}" cy="{ly}" r="5.5" fill="white"/>')
        text(lx-2.6,ly+3,str(j+1),8,'#9b522d')
    x,y=pos[0]
    line(x-48,y-22,x-8,y-4,'#227a92');text(x-70,y-25,'in',9,'#227a92')
    line(x+8,y-4,x+48,y-22,'#227a92');text(x+48,y-25,'out',9,'#227a92')
    for v,(x,y) in pos.items():
        p.append(f'<circle cx="{x}" cy="{y}" r="8" fill="white" stroke="#192939" stroke-width="1.2"/>')
        text(x-3,y+3.5,str(v),10,bold=True)
    labels=[f'{source}→{target}' for target,source in edges]
    text(cx-115,cy+79,'Edges 1–4:  '+', '.join(labels[:4]),8)
    text(cx-115,cy+94,'Edges 5–7:  '+', '.join(labels[4:]),8)
text(325,557,'Verification',14,bold=True)
for y,s in zip(range(581,714,19),[
    '5 graphs; each has 5 vertices and 7 edges.',
    'Connected, with no tadpoles.',
    'Splitting differential: dz = 0 over Z.',
    'Not a boundary over Q (also F₃₂₇₈₃):',
    'rank(d incoming) = 141',
    'rank([d incoming | z]) = 142',
    '150 parent basis graphs checked.'
]): text(325,y,s,9)
text(30,782,'Orientation: internal edges are ordered by their small brown labels 1,…,7.',9)
text(30,800,'An odd permutation of the edge order changes the sign. Vertices carry no permutation sign.',9)
text(30,818,'Blue arrows are external legs; vertex labels are zero-based. Exact certificates are on page 2.',8)
p.append('</svg>')
svg=root/'tetrahedron_lift.svg';svg.write_text('\n'.join(p))
p=['<svg xmlns="http://www.w3.org/2000/svg" width="595pt" height="842pt" viewBox="0 0 595 842">','<rect width="595" height="842" fill="white"/>']
text(30,40,'Why it is a cycle, and why it is nontrivial',19,bold=True)
text(30,70,'Only the unique four-valent vertex in each Gᵢ can split.',11)
text(30,90,'Its admissible splits give the following signed coefficients:',11)
xcols=[38,150,215,280,345,410,480]
for x,label in zip(xcols,['Target','dG₁','dG₂','dG₃','dG₄','dG₅','dz']):text(x,124,label,12,bold=True)
certificate=(root/'splitting_certificate.txt').read_text().splitlines()
rows=[s.split() for s in certificate if s.startswith('H') and ':' not in s]
for i,row in enumerate(rows):
    for x,label in zip(xcols,row): text(x,150+24*i,label,12)
text(30,367,'d(G₁ + G₂ + G₃ + G₄) = −H₁       and       dG₅ = −3H₁',13,bold=True)
text(30,393,'Therefore d[−3(G₁ + G₂ + G₃ + G₄) + G₅] = 0 over the integers.',11)
text(30,438,'An explicit obstruction to being a boundary',15,bold=True)
text(30,467,'There is an integer-valued functional w, supported on 27 basis graphs, with',10)
text(50,495,'w(dP) = 0 for every parent P,      w(G₁,…,G₅) = (0,0,0,0,3).',12,bold=True)
text(30,523,'Consequently w(z) = 3. If z = dB over Q, then 3 = w(z) = w(dB) = 0.',11)
text(30,551,'This proves that z is not a boundary in the tadpole-free complex.',11,bold=True)
text(30,595,'Independent verification',14,bold=True)
for y,s in zip(range(622,735,20),[
    'The verifier uses exhaustive vertex permutations and exact rational arithmetic.',
    'It independently enumerates all 150 parent basis graphs (V=4, E=6, arity (1,1)).',
    'It checks w on every parent differential, rather than relying on a rank estimate.',
    'Exact rank: 141; rank after adjoining z: 142.',
    'Files: verify.py, splitting_certificate.txt, rational_witness.txt.',
    'Edge lists for H₁,…,H₈ and all 27 values of w are in the certificate files.'
]):text(30,y,s,10)
text(30,793,'The graph ordering used by the independent verifier can differ from the C++ ordering.',9)
text(30,811,'Edge-permutation signs are included when translating between them.',9)
p.append('</svg>')
proof=root/'proof.svg';proof.write_text('\n'.join(p))
subprocess.run(['rsvg-convert','-f','pdf','-o',str(root/'tetrahedron_lift.pdf'),str(svg),str(proof)],check=True)
subprocess.run(['rsvg-convert','-w','1000','-o',str(root/'tetrahedron_lift.png'),str(svg)],check=True)
