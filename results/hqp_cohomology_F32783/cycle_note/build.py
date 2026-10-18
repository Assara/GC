"""Render a two-page, independently checked cycle certificate using rsvg-convert."""
from pathlib import Path
from itertools import combinations
from math import sin, cos, atan2, hypot, pi
from html import escape
import subprocess

ROOT = Path(__file__).resolve().parent
G = [(0,0),(0,1),(0,2),(1,0),(1,1),(2,2),(2,3),(3,0),(3,3)]
flat = [x for e in G for x in e]
ins = [i for i in range(0,18,2) if flat[i]==0]
outs = [i for i in range(1,18,2) if flat[i]==0]
S=[]
for moved_in in combinations(ins,2):
    for moved_out in outs:
        a=flat.copy()
        for i in (*moved_in,moved_out): a[i]=4
        S.append(list(zip(a[::2],a[1::2]))+[(0,4)])

def witness(source,target,p):
    mapped=[(p[a],p[b]) for a,b in S[source-1]]
    h=S[target-1]
    assert len(set(h))==10 and sorted(mapped)==sorted(h)
    order=[h.index(e)+1 for e in mapped]
    inversions=sum(order[i]>order[j] for i in range(10) for j in range(i+1,10))
    assert inversions%2==1
    return order,inversions

certs=[(6,2,(4,1,2,3,0)),(5,3,(4,1,2,3,0)),(8,4,(3,1,4,2,0)),
       (1,1,(0,3,4,1,2)),(9,9,(3,2,1,0,4))]
certs=[(i,j,p,*witness(i,j,p)) for i,j,p in certs]
assert S[6][0]==S[6][9]==(0,4)

class Page:
    def __init__(self):
        self.parts=['<svg xmlns="http://www.w3.org/2000/svg" width="595pt" height="842pt" viewBox="0 0 595 842">',
                    '<rect width="595" height="842" fill="white"/>']
    def text(self,x,y,s,size=10,color='#182331',weight='normal'):
        self.parts.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans,sans-serif" font-size="{size}" fill="{color}" font-weight="{weight}">{escape(s)}</text>')
    def path(self,d,color='#455564',width=1.2):
        self.parts.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"/>')
    def graph(self,edges,cx,cy,r,n,highlight=False):
        pos=[(cx+r*cos(-pi/2+2*pi*i/n),cy+r*sin(-pi/2+2*pi*i/n)) for i in range(n)]
        for k,(a,b) in enumerate(edges):
            color='#c44f26' if highlight and k==len(edges)-1 else '#455564'
            sx,sy=pos[b]; tx,ty=pos[a]
            if a==b:
                ang=atan2(sy-cy,sx-cx); ux,uy=cos(ang),sin(ang); vx,vy=-uy,ux
                start=(sx+ux*5+vx*5,sy+uy*5+vy*5)
                end=(sx+ux*5-vx*5,sy+uy*5-vy*5)
                c1=(sx+ux*32+vx*22,sy+uy*32+vy*22)
                c2=(sx+ux*32-vx*22,sy+uy*32-vy*22)
                self.path(f'M {start[0]} {start[1]} C {c1[0]} {c1[1]}, {c2[0]} {c2[1]}, {end[0]} {end[1]}',color)
                dx,dy=end[0]-c2[0],end[1]-c2[1]
                ex,ey=end
            else:
                dx,dy=tx-sx,ty-sy; length=hypot(dx,dy); ux,uy=dx/length,dy/length
                # Separate opposite arrows and duplicate edges.
                offset=12 if (b,a) in edges else 0
                if edges.count((a,b))>1: offset=14 if k==0 else -14
                qx,qy=(sx+tx)/2-uy*offset,(sy+ty)/2+ux*offset
                sl=hypot(qx-sx,qy-sy); tl=hypot(tx-qx,ty-qy)
                start=(sx+7*(qx-sx)/sl,sy+7*(qy-sy)/sl)
                ex,ey=tx-8*(tx-qx)/tl,ty-8*(ty-qy)/tl
                self.path(f'M {start[0]} {start[1]} Q {qx} {qy}, {ex} {ey}',color)
                dx,dy=ex-qx,ey-qy
            ll=hypot(dx,dy); ux,uy=dx/ll,dy/ll
            self.path(f'M {ex-5*ux+2.5*uy} {ey-5*uy-2.5*ux} L {ex} {ey} L {ex-5*ux-2.5*uy} {ey-5*uy+2.5*ux}',color)
        for i,(x,y) in enumerate(pos):
            self.parts.append(f'<circle cx="{x}" cy="{y}" r="7" fill="white" stroke="#182331"/>')
            self.text(x-3,y+3.5,str(i),9)
    def save(self,name):
        (ROOT/name).write_text('\n'.join(self.parts+['</svg>']))

p=Page()
p.text(35,42,'A hairless hoQPois cycle',21,weight='bold')
p.text(35,64,'(c,d) = (0,1)  •  4 vertices  •  9 edges  •  loop order 6',10)
p.graph(G,145,180,64,4)
p.text(278,110,'Ordered edge representation',12,weight='bold')
for i in range(3): p.text(278,137+i*21,', '.join(f'({a},{b})' for a,b in G[3*i:3*i+3]),11)
p.text(278,215,'Convention: (a,b) denotes b → a.',10)
p.text(278,234,'Each self-loop is retained.',10)
p.text(35,296,'Splitting and orientation',13,weight='bold')
for y,line in zip(range(317,398,17),[
 'Vertex 0 has three inputs and three outputs; all other vertices have two of each.',
 'Only vertex 0 splits. Move two of its three inputs and one of its three outputs',
 'to vertex 4, then append edge (0,4), directed 4 → 0. There are 3 × 3 = 9 terms.',
 'All raw coefficients are +1. Original edges keep their order; the new edge is tenth.',
 'Vertices are even and edges are odd: an odd edge permutation reverses the sign.'
]): p.text(35,y,line,9.5)
p.text(35,421,'Explicit cancellation certificate',13,weight='bold')
p.text(35,442,'S1,…,S9 are drawn on page 2. Each row below has an odd edge permutation.',9)
p.text(35,461,'Vertex tuple lists p(0),…,p(4); edge tuple lists the images of edges 1,…,10.',9)
p.text(35,488,'Identification',9,weight='bold');p.text(140,488,'Vertex tuple',9,weight='bold');p.text(269,488,'Edge tuple',9,weight='bold');p.text(520,488,'Inv.',9,weight='bold')
for row,(i,j,v,e,inv) in enumerate(certs):
 y=511+row*27
 p.text(35,y,f'S{i} = −S{j}',10)
 p.text(140,y,'('+','.join(map(str,v))+')',9)
 p.text(269,y,'('+','.join(map(str,e))+')',9)
 p.text(520,y,str(inv),9)
p.text(35,657,'S7 = 0: edges 1 and 10 are both (0,4); exchanging them reverses the sign.',9)
p.text(35,683,'S1 = S9 = 0 by the odd automorphisms above (over characteristic ≠ 2).',9)
p.text(35,717,'dG = (S2 + S6) + (S3 + S5) + (S4 + S8) + S1 + S7 + S9 = 0',12,weight='bold')
p.text(35,754,'The cancellation is integral in the signed graph basis; no modular arithmetic is used.',9)
p.text(35,807,'1 / 2',9,color='#657383')
p.save('cycle.svg')

p=Page();p.text(27,35,'The nine raw splits',19,weight='bold')
p.text(27,56,'Every term has coefficient +1. Orange: appended edge 10 (4 → 0).',10)
labels=['0: odd automorphism','cancels S6','cancels S5','cancels S8','cancels S3','cancels S2','0: duplicate edges','cancels S4','0: odd automorphism']
for i,g in enumerate(S):
 col,row=i%3,i//3; x=27+col*184; y=82+row*237
 p.text(x,y,f'S{i+1}   {labels[i]}',10,weight='bold')
 p.graph(g,x+84,y+94,48,5,True)
 for line in range(2):
  p.text(x,y+176+line*16,', '.join(f'({a},{b})' for a,b in g[5*line:5*line+5]),8)
p.text(27,807,'Lists retain edge order: first line 1–5, second line 6–10.       2 / 2',9,color='#657383')
p.save('splits.svg')
subprocess.run(['rsvg-convert','--format=pdf','--output',str(ROOT/'cycle_L6_V4.pdf'),str(ROOT/'cycle.svg'),str(ROOT/'splits.svg')],check=True)
(ROOT/'certificate.txt').write_text('\n'.join(f'S{i} -> S{j}: vertices {v}; edge permutation {e}; inversions {inv}' for i,j,v,e,inv in certs)+'\nS7: equal edges 1 and 10.\n')
