"""Record 12 independent check: strict prefix separation; no direction sweep."""
import csv,hashlib,itertools as it,json,math
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path

H=Path(__file__).resolve().parent; Q=H.parents[2]; R=Q/'sampling/resolution'
U=frozenset(range(13));ks=(1,2,4)
def rows(p):return list(csv.DictReader(p.read_text(encoding='utf-8-sig').splitlines()))
def save(p,data):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
def pair(S):return frozenset.intersection(*S),frozenset.union(*S)
def sets(q,k):
    I,B=q
    return tuple(sorted(tuple(sorted(I|set(s))) for s in it.combinations(B-I,k-len(I))))
def key(q):return tuple(sum(1<<j for j in p) for p in q)
def digest(fam):
    data='\n'.join(f'{i}:{b}' for i,b in sorted(key(q) for q in fam))
    return hashlib.sha256(data.encode()).hexdigest()
def separate(strict,equal=()):
    # Homogeneous linear inequalities v.d > 0 and equalities v.e = 0.
    # Normalize a nonvertical direction to (+/-1,s), solve for s exactly.
    for x in (1,-1):
        L=H=z=None;ok=True
        for a,b in strict:
            if b==0:
                if a*x<=0:ok=False;break
            elif b>0:
                w=F(-a*x,b);L=w if L is None else max(w,L)
            else:
                w=F(-a*x,b);H=w if H is None else min(w,H)
            if L is not None and H is not None and L>=H:ok=False;break
        if not ok:continue
        for a,b in equal:
            if not b:
                if a:ok=False;break
                continue
            w=F(-a*x,b)
            if z is not None and w!=z:ok=False;break
            z=w
        if not ok:continue
        if z is None:
            z=F(0) if L is None and H is None else (H-1 if L is None else L+1 if H is None else (L+H)/2)
        if (L is None or L<z) and (H is None or z<H):return x*z.denominator,z.numerator
    for y in (1,-1):
        if all(y*b>0 for a,b in strict) and all(not b for a,b in equal):return 0,y
    if not strict:return 0,0
    return None
def catalogue(P):
    def d(i,j):return P[i][0]-P[j][0],P[i][1]-P[j][1]
    def proj(v):return [v[0]*x+v[1]*y for x,y in P]
    groups=defaultdict(set)
    for i,x in enumerate(P):groups[x].add(i)
    pref={};bins=list(groups.values())
    # Test every union of coincident points, including empty and full.
    for mask in range(1<<len(bins)):
        S=frozenset().union(*(g for i,g in enumerate(bins) if mask>>i&1))
        constraints={d(i,j) for i in S for j in U-S}
        if separate(constraints) is not None:pref[S]=constraints
    exact={k:set() for k in ks};merged={k:set() for k in ks};pairs=0
    for M,B in it.product(pref,repeat=2):
        if not M<B:continue
        v=separate(pref[M]|pref[B])
        if v is None:continue
        T=B-M;O=U-B;p=proj(v);pairs+=1
        # Set the two bin boundaries strictly in gaps on either side of T.
        a=min(p[i] for i in T);b=max(p[i] for i in T)
        lo2=a+max((p[i] for i in O),default=a-1)
        hi2=b+min((p[i] for i in M),default=b+1)
        assert lo2<2*a<=2*b<hi2
        # Divide by the arbitrary lattice spacing first, so no choice of
        # decimal precision is made. Rounding uses exact rational numbers.
        z=[F(4*x-lo2-hi2,2*(hi2-lo2)) for x in p];r=[round(x) for x in z]
        assert {i for i in U if r[i]>0}==M and {i for i in U if r[i]==0}==T
        assert all(abs(x)!=F(1,2) for x in z)
        h=next(iter(T));e=separate(pref[M]|pref[B],{d(i,h) for i in T})
        if e is not None:
            w=proj(e)
            assert {i for i in U if w[i]>w[h]}==M and {i for i in U if w[i]==w[h]}==T
        for k in ks:
            if not len(M)<k<=len(B):continue
            q=(B if k==len(B) else M,B)
            merged[k].add(q)
            if e is not None or k==len(B):exact[k].add(q)
    return exact,merged,len(pref),pairs,1<<len(bins)
def build():
    features=defaultdict(list);actual=defaultdict(list)
    for r in rows(R/'features.csv'):features[int(r['width']),r['readout']].append(r)
    for r in rows(R/'actions.csv'):
        if r['precision']!='8':continue
        s=[frozenset(q) for q in json.loads(r['sets'])];a=pair(s);k=int(r['k'])
        assert sets(a,k)==tuple(sorted(tuple(sorted(q)) for q in s))
        actual[int(r['width']),r['readout'],k,r['model']].append(a)
    output=[];store={};computed={}
    for (w,mode),f in features.items():
        for name,cols,methods in [('one',('unsplit',),('B','K')),('two',('top','bottom'),('Z','ZK','upper'))]:
            P=tuple(tuple(round(F(r[c])*10**8) for c in cols)+(0,)*(2-len(cols)) for r in f)
            if P not in computed:computed[P]=catalogue(P)
            exact,merged,prefixes,pairs,unions=computed[P]
            for k in ks:
                E,L=exact[k],merged[k];store[w,mode,k,name]=E,L
                obs=[q for m in methods for q in actual[w,mode,k,m]]
                assert E<=L and set(obs)<=L and len(obs)==15*len(methods)
                if name=='two':
                    e,l=store[w,mode,k,'one'];assert e<=E and l<=L
                output.append(dict(width=w,readout=mode,k=k,family=name,unions=unions,prefixes=prefixes,
                    prefix_pairs_verified=pairs,directions=len(E),post_rounding=len(L),actual=len(obs),
                    outside_directions=sum(q not in E for q in obs),outside_merged=sum(q not in L for q in obs),
                    exact_sha=digest(E),merged_sha=digest(L)))
    return output,store
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    out,lib=build()
    for r in rows(H/'audit.csv'):
        for fam in ('one','two'):
            e,l=lib[int(r['width']),r['readout'],int(r['k']),fam]
            assert len(e)==int(r[fam]) and len(l)==int(r['merged_'+fam])
    save(H/'prefix.csv',out)
    print(len(out),'families;',sum(r['actual'] for r in out),'observed laws;',sum(r['prefix_pairs_verified'] for r in out if r['k']==1),'strict-cut pairs across supports.')
