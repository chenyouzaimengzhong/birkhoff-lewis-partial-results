"""Independent re-implementation (shares no code with code/search-normalized-slope.js).

Computes the chromatic polynomial of each graph in a graph6 file by a frontier
transfer method over set partitions, with exact integer polynomial weights in
x = q - 4, divides by (x+4)(x+3)(x+2), and checks the termwise criterion
w_j = (d-j) p_j - (j+1) p_{j+1} >= 0  (Conjecture A) and R(5) >= 1.

Usage:  python3 chrom_frontier.py ../反例搜尋資料/plantri-22.g6 [more files...]
Sanity check: python3 chrom_frontier.py --icosahedron   (expects P(4)=240)
Requires only the Python standard library.
"""
import sys
from collections import defaultdict
def g6(line):
    b=[c-63 for c in line.strip().encode()]
    n=b[0]; bits=[]
    for v in b[1:]:
        for k in range(5,-1,-1): bits.append((v>>k)&1)
    adj=[set() for _ in range(n)]; t=0
    for j in range(1,n):
        for i in range(j):
            if bits[t]: adj[i].add(j); adj[j].add(i)
            t+=1
    return n,adj
def padd(a,b):
    if len(a)<len(b): a,b=b,a
    r=a[:]
    for i,c in enumerate(b): r[i]+=c
    return r
def pmul_lin(a,c0):  # a*(x + c0)
    r=[0]*(len(a)+1)
    for i,c in enumerate(a):
        r[i]+=c*c0; r[i+1]+=c
    return r
def order(n,adj):
    # greedy: pick next vertex maximizing processed neighbours (small frontier)
    done=[]; S=set()
    cur=0
    done.append(cur); S.add(cur)
    while len(done)<n:
        best=max((v for v in range(n) if v not in S), key=lambda v:(len(adj[v]&S),-v))
        done.append(best); S.add(best)
    return done
def chrom_x(n,adj):
    ordv=order(n,adj); pos={v:i for i,v in enumerate(ordv)}
    last={v:max([pos[u] for u in adj[v]]+[pos[v]]) for v in range(n)}
    states={((),()):[1]}  # (active vertices tuple, labels tuple) -> poly in x
    for i,v in enumerate(ordv):
        new=defaultdict(lambda:[0])
        for (act,lab),w in states.items():
            k=len(set(lab))
            forb={lab[j] for j,u in enumerate(act) if u in adj[v]}
            choices=[(b,w) for b in set(lab) if b not in forb]
            choices.append((k, pmul_lin(w,4-k)))  # new block: q-k = x+4-k
            for b,ww in choices:
                act2=act+(v,); lab2=lab+(b,)
                keep=[j for j,u in enumerate(act2) if last[u]>i]
                act3=tuple(act2[j] for j in keep); l3=[lab2[j] for j in keep]
                mp={}; canon=tuple(mp.setdefault(c,len(mp)) for c in l3)
                key=(act3,canon)
                new[key]=padd(new[key],ww)
        states=new
    tot=[0]
    for w in states.values(): tot=padd(tot,w)
    return tot  # P(4+x) coefficients ascending
def divK(P):  # divide by (x+4)(x+3)(x+2)
    for c0 in (4,3,2):
        # synthetic division by (x+c0)
        deg=len(P)-1; q=[0]*deg; r=P[:]
        for i in range(deg,0,-1):
            q[i-1]=r[i]; r[i-1]-=c0*r[i]
        assert r[0]==0; P=q
    return P
def test(line):
    n,adj=g6(line); d=n-3
    p=divK(chrom_x(n,adj)); assert len(p)==d+1
    w=[(d-j)*p[j]-(j+1)*p[j+1] for j in range(d)]
    return n,min(w),p[0],sum(p)>=2**d

def icosahedron():
    n=12; adj=[set() for _ in range(n)]
    E=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,1),(1,6),(2,6),(2,7),(3,7),(3,8),(4,8),
       (4,9),(5,9),(5,10),(1,10),(6,7),(7,8),(8,9),(9,10),(10,6),(6,11),(7,11),(8,11),(9,11),(10,11)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    return n,adj

if __name__=="__main__":
    if sys.argv[1:]==["--icosahedron"]:
        n,adj=icosahedron(); P=chrom_x(n,adj)
        print("icosahedron P(4) =",P[0],"(expected 240);  P(5) =",sum(P))
        sys.exit(0 if P[0]==240 else 1)
    bad=0
    for fn in sys.argv[1:]:
        L=[l for l in open(fn) if l.strip() and not l.startswith(">>")]
        R=[test(l) for l in L]
        fails=[i for i,r in enumerate(R) if r[1]<0 or not r[3]]
        bad+=len(fails)
        print(f"{fn}: {len(R)} graphs, min w_j = {min(r[1] for r in R)}, failures = {len(fails)}",flush=True)
    sys.exit(1 if bad else 0)
