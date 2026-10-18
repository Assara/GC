"""Independent exact certificate: exhaustive vertex permutations, splits, rational algebra.
Only Python's standard library is used; no project canonicalizer or solver is called.
"""
from pathlib import Path
from itertools import permutations, combinations
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction
from math import gcd, lcm

ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def perms(n): return tuple(permutations(range(n)))

def canonical(g,n):
    edges=tuple(zip(g[2::2],g[3::2]))
    if len(set(edges))!=len(edges): return None,0
    best=None; signs=set()
    for p in perms(n):
        mapped=[(p[a],p[b]) for a,b in edges]
        sign=(-1)**sum(mapped[i]>mapped[j] for i in range(len(mapped)) for j in range(i+1,len(mapped)))
        h=(p[g[0]],p[g[1]],*(v for edge in sorted(mapped) for v in edge))
        if best is None or h<best: best=h;signs={sign}
        elif h==best: signs.add(sign)
    return (best,next(iter(signs))) if len(signs)==1 else (None,0)

def valid(g,n):
    ins=[0]*n;outs=[0]*n
    outs[g[0]]+=1;ins[g[1]]+=1
    for a,b in zip(g[2::2],g[3::2]): ins[a]+=1;outs[b]+=1
    return all(a and b and a+b>=3 for a,b in zip(ins,outs))

def connected(g,n):
    seen={0}
    for _ in range(n):
        for a,b in zip(g[2::2],g[3::2]):
            if a in seen or b in seen: seen.update((a,b))
    return len(seen)==n

@lru_cache(None)
def split(g,n):
    result=defaultdict(int);raw=0;zero=0
    for v in range(n):
        flags=[i for i,x in enumerate(g) if x==v]
        for count in range(2,len(flags)-1):
            for moved in combinations(flags,count):
                h=list(g)+( [v,n] )
                for i in moved: h[i]=n
                if not valid(h,n+1): continue
                raw+=1
                key,sign=canonical(tuple(h),n+1)
                if sign: result[key]+=sign
                else: zero+=1
    return {g:c for g,c in result.items() if c},raw,zero

terms=[]
for line in (ROOT/'cycle.txt').read_text().splitlines():
    if line.startswith('#'):continue
    c,g=line.split(':');terms.append((int(c),tuple(map(int,g.split()))))
z=defaultdict(Fraction)
for c,g in terms:
    key,s=canonical(g,5); assert s
    z[key]+=c*s

splits=[split(g,5) for _,g in terms]
children=sorted(set().union(*(set(d) for d,_,_ in splits)))
table=['Exact splitting cancellation table. H indices use exhaustive lexicographic canonicalization.',
       'Each column gives d(G_i), without the cycle coefficient.',
       'target G1 G2 G3 G4 G5 weighted_sum']
for i,h in enumerate(children):
    row=[d.get(h,0) for d,_,_ in splits]
    total=sum(c*a for (c,_),a in zip(terms,row));assert total==0
    table.append(f'H{i+1} '+' '.join(map(str,row))+f' {total}')
for i,(_,raw,zero) in enumerate(splits):table.append(f'G{i+1}: admissible raw splits={raw}; orientation-zero splits={zero}')
for i,h in enumerate(children):table.append(f'H{i+1}: '+' '.join(map(str,h)))
(ROOT/'splitting_certificate.txt').write_text('\n'.join(table)+'\n')
print('\n'.join(table[:len(children)+3]),flush=True)

# Independent complete enumeration of connected tadpole-free parents.
# Repeated directed edges vanish since edge permutations are odd.
edges=[(a,b) for a in range(4) for b in range(4) if a!=b]
parents=set()
for es in combinations(edges,6):
    tail=tuple(v for e in es for v in e)
    for out in range(4):
        for inp in range(4):
            g=(out,inp,*tail)
            if not valid(g,4) or not connected(g,4):continue
            key,s=canonical(g,4)
            if s:parents.add(key)
print(f'Independent parent basis: {len(parents)}',flush=True)
columns=[split(g,4)[0] for g in sorted(parents)]
# Sparse exact column elimination; normalized pivots retained for a dual witness.
def subtract(v,q,c):
    for k,a in q.items():
        v[k]=v.get(k,Fraction(0))-c*a
        if not v[k]:del v[k]
pivots={};order=[]
for col in columns:
    v={k:Fraction(a) for k,a in col.items()}
    while v:
        p=min(v)
        if p in pivots: subtract(v,pivots[p],v[p])
        else:
            c=v[p];pivots[p]={k:a/c for k,a in v.items()};order.append(p);break
residual=dict(z)
for p in sorted(pivots):
    if p in residual:subtract(residual,pivots[p],residual[p])
assert residual,'The proposed cycle is a rational boundary.'
# Transpose the reduction operators, in reverse order, to produce w*d=0.
w={min(residual):Fraction(1)}
for p in reversed(sorted(pivots)):
    a=sum(w.get(k,0)*v for k,v in pivots[p].items())
    if a:
        w[p]=w.get(p,0)-a
        if not w[p]:del w[p]
den=lcm(*(a.denominator for a in w.values()))
w={k:int(a*den) for k,a in w.items()}
div=gcd(*w.values());w={k:a//div for k,a in w.items()}
pair=lambda col:sum(w.get(k,0)*a for k,a in col.items())
assert all(pair(col)==0 for col in columns)
value=pair(z);assert value
if value<0:w={k:-a for k,a in w.items()};value=-value
certificate=['# Integer functional on the exhaustive lexicographic graph basis.',
             '# Layout: output,input, then ordered (target,source) edges.',
             '# All unlisted graphs have functional value zero.',
             f'# Vanishes on all {len(columns)} parent boundaries; pairing with z = {value}.']
for g,c in sorted(w.items()):certificate.append(f'{c} : '+' '.join(map(str,g)))
(ROOT/'rational_witness.txt').write_text('\n'.join(certificate)+'\n')
summary=f'integer_cycle=1\nindependent_parent_count={len(parents)}\nrational_boundary_rank={len(pivots)}\nrational_augmented_rank={len(pivots)+1}\nwitness_support={len(w)}\nwitness_pairing={value}\n'
(ROOT/'rational_verification.txt').write_text(summary)
print(summary,flush=True)
