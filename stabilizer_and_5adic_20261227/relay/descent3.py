#!/usr/bin/env python3
"""Leading valuation descent in residue field F3 for arbitrary pole order.

Enumerate the orientations of the twelve pairs of shift variables. No
absolute bound is placed on a valuation. Uses local3's F3 representatives.
"""
from itertools import combinations, product
from collections import Counter, defaultdict
from pathlib import Path
import json
import argparse
from local3 import check, field_checks, representatives
from pole3 import DIRECTIONS,ACT,STEP,POINTS,idx,verify

ROOT=Path(__file__).resolve().parent
NONZERO=range(1,25)
ALL=range(25)


def sign_classes():
    # For each {u,-u}, select an allowed orientation of the lowest term.
    # If both vanish it does not matter which one was selected.
    us=[i for i in NONZERO if STEP[i][0]>i]
    gl=[tuple(idx(a*i+b*j,c*i+d*j) for i,j in POINTS)
        for a,b,c,d in product(range(5),repeat=4) if (a*d-b*c)%5]
    src={tuple(sorted(h)) for h in product(*[(i,STEP[i][0]) for i in us])}
    check(len(us)==12 and len(src)==4096 and len(gl)==480,"sign assignments")
    out=[]
    while src:
        f=min(src)
        orb={tuple(sorted(g[u] for u in f)) for g in gl}
        check(orb<=src,"orbit closure")
        src-=orb
        out.append((f,len(orb)))
    check(len(out)==10 and sum(n for f,n in out)==4096,"sign orbits")
    return out


def extensions(T):
    # Set 0 in A by translation, and |A|<=|B| by transposition.
    col={v:{i for i in ALL if STEP[i][v] in T} for v in T}
    for n in range(1,13):
        for B in combinations(T,n):
            L=set.intersection(*(col[v] for v in B))-{0}
            for m in range(min(n-1,len(L))+1):
                for z in combinations(sorted(L),m):
                    yield (0,)+z,B


def positions(p):
    return [(u,tuple(i for i,j in enumerate(ACT[u]) if p[i] and p[j])) for u in NONZERO]


def move(v,u,start):
    a,b=POINTS[u]
    c,d=POINTS[v]
    y,x=POINTS[start]
    return tuple(idx(y+a*j+c*i,x+b*j+d*i) for i,j in POINTS)


def transverse(u):
    a,b=POINTS[u]
    return [i for i,(c,d) in enumerate(POINTS) if (a*d-b*c)%5]


def diagonals():
    # Normalize the unique lifted pair to 0 -> (0,1). The first basis
    # vector may be any of the twenty transverse vectors.
    out=set()
    counts=Counter()
    for p,_ in representatives():
        single=[(u,L[0]) for u,L in positions(p) if len(L)==1]
        counts[len(single)]+=1
        for u,a in single:
            for v in transverse(u):
                out.add(tuple(p[i] for i in move(v,u,a)))
    check(max(counts)==4 and len(out)==40,"singleton diagonal count")
    check(all(p[0]*p[1]%3==2 and sum(bool(p[i]*p[ACT[1][i]]) for i in ALL)==1
              for p in out),"normalized diagonal")
    return sorted(out),sorted([m,n] for m,n in counts.items())


def terms(A,B):
    h=defaultdict(list)
    for i in A:
        for j in B:
            h[STEP[i][j]].append(i)
    return h


def normalize(A,B,h):
    u=min(i for i,L in h.items() if len(L)==1)
    g=move(transverse(u)[0],u,h[u][0])
    a=tuple(sorted(g.index(i) for i in A))
    b=tuple(sorted(g.index(i) for i in B))
    check(terms(a,b)[1]==[0],"anchor mismatch")
    return a,b


def reason(A,B,unique,p):
    # 0 denotes a surviving input. 1-3 are necessary conditions for
    # the shifted scalar products with a single lowest-order term.
    for u,i in unique:
        if p[i]*p[ACT[u][i]]%3!=2:
            return 1
        if any(j!=i and p[j] and p[ACT[u][j]] for j in ALL):
            return 1
    if any(any(p[ACT[u][j]] for j in B) for u,i in unique):
        return 2
    if any(any(p[ACT[STEP[u][0]][j]] for j in A) for u,i in unique):
        return 3
    return 0


def compute():
    field_checks()
    opts,hist=diagonals()
    records=[]
    total=[0]*6
    reject=[0]*4
    for t,n in sign_classes():
        rec=[0]*6
        inc=[]
        for A,B in extensions(t):
            rec[0]+=1
            if len(A)*len(B)<10:
                rec[1]+=1
                continue
            h=terms(A,B)
            if any(k.isdisjoint(h) for k in DIRECTIONS):
                rec[2]+=1
                continue
            small=sum(len(L)==1 for L in h.values())
            if small>2:
                rec[3]+=1
                continue
            check(small in (1,2),"no singleton anchor")
            rec[3+small]+=1
            a,b=normalize(A,B,h)
            unique=sorted((u,L[0]) for u,L in terms(a,b).items() if len(L)==1)
            codes=[reason(a,b,unique,p) for p in opts]
            check(0 not in codes,"unresolved lift")
            for q in codes:
                reject[q]+=1
            inc.append([list(a),list(b),"".join(map(str,codes))])
        check(rec[0]==sum(rec[1:]),"incomplete count")
        records.append(dict(flag=list(t),mass=n,counts=rec,normalized=inc))
        total=[a+b for a,b in zip(total,rec)]
    check(sum(reject)==len(opts)*sum(total[4:]),"anchor mass")
    return dict(singleton_hist=hist,anchored=["".join(map(str,p)) for p in opts],
                flags=records,counts=total,reject=reject)


def tamper(cert):
    raw=json.dumps(cert)
    for mode in ("flags","anchor","case","reasons","total","float","duplicate","bool","nan"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"reject": [],'+raw[1:]
        elif mode in ("float","bool","nan"):
            s=dict(float="0.0",bool="false",nan="NaN")[mode]
            bad=raw.replace('"reject": [0,','"reject": ['+s+',',1)
        else:
            if mode=="flags":
                q["flags"].pop()
            elif mode=="anchor":
                q["anchored"][0]=q["anchored"][1]
            elif mode=="case":
                next(t["normalized"] for t in q["flags"] if t["normalized"]).pop()
            elif mode=="reasons":
                next(t["normalized"] for t in q["flags"] if t["normalized"])[0][2]="0"*40
            elif mode=="total":
                q["counts"][0]+=1
            bad=json.dumps(q)
        check(bad!=raw,"bad test setup")
        try:
            verify(bad,cert)
        except ValueError as error:
            print("REJECT",mode,error)
        else:
            raise RuntimeError(mode)
    p=[1,2,0,0,0]+[0]*20
    check(reason([0],[1],[(1,0)],p)==0,"synthetic survivor")
    check(reason([0],[1,4],[(1,0)],p)==2,"forward exclusion")
    check(reason([0,2],[1],[(1,0)],p)==3,"backward exclusion")
    p[1]=1
    check(reason([0],[1],[(1,0)],p)==1,"wrong product")
    print("CONTROL matches and three distinct failure modes")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dst=ROOT/"descent3.json"
    result=compute()
    if args.generate:
        dst.write_text(json.dumps(result,indent=2)+"\n")
    verify(dst.read_text(),result)
    print("diagonals",result["singleton_hist"],"normalized",len(result["anchored"]))
    for q in result["flags"]:
        print("flag",q["flag"],q["mass"],q["counts"])
    print("counts",result["counts"],"rejections",result["reject"])
    if args.tamper:
        tamper(result)
    print("VERIFIED leading descent in residue field F3")
