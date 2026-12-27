#!/usr/bin/env python3
"""Residue characteristic 3. Two horizontal pole directions and a
nonzero constant regular row lead to 320 incompatible comparison systems.
Only integer and five-point incidence arithmetic is used.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json

ROOT=Path(__file__).resolve().parent
I=range(5)
J=range(1,5)


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def rectangle(s):
    # Rows 1 and 4 are opposite, and rows 2 and 3 are opposite.
    v=(s[2]-s[1])%5
    w=(s[3]-s[1])%5
    if (s[1]+s[4]-s[2]-s[3])%5 or (w-2*v)%5==0:
        return None
    R={((1+x+2*y)%5,(s[1]+v*x+w*y)%5):(x,y) for x,y in product(I,repeat=2)}
    check(len(R)==25,"affine coordinates")
    check({R[i,s[i]] for i in J}==set(product((0,1),repeat=2)),"corners")
    check({R[0,j] for j in I}=={(0,2),(1,4),(2,1),(3,3),(4,0)},"marked row")
    return R


def assignments():
    # s is the starting position for step 1, t for step 2.
    # In each row the two ordered entries have either a common
    # starting position (k=0) or a common ending position (k=1).
    for z in J:
        s=[0,0,0,z,z]
        R=rectangle(s)
        for h in product((0,1),repeat=4):
            k=[0,*h]
            t=[(a-b)%5 for a,b in zip(s,k)]
            Q=rectangle(t)
            if Q is not None:
                A=[set()]+[{s[i],t[i]} for i in J]
                B=[set()]+[{(s[i]+1)%5,(t[i]+2)%5} for i in J]
                check(all(A[i].isdisjoint(B[i]) and len(A[i])+len(B[i])==3 for i in J),
                      "star endpoints")
                yield z,list(h),s,t,R,Q,A,B


def reverse(R,free):
    # In K modulo pi^r O the reverse table is U(x)+V(y).
    # After dividing by a lift of the common marked-row residue,
    # U(0)=U(1)=V(0)=V(1)=0; U(2),U(4),V(2),V(4) reduce to 1.
    # U(3)+V(3) reduces to 1. Code 3 means U(3) has a pole.
    U=[0,0,1,free,1]
    V=[0,0,1,1-free,1]
    out={}
    for (i,s),(x,y) in R.items():
        if free==3 and (x==3)!=(y==3):
            out[i,s]=-1
        else:
            out[i,s]=int((U[x]+V[y])%3==0)
    check(all(out[0,s]==0 for s in I),"regular row")
    return out


def constraints(a,b,i,f,g):
    # 0..4 are nu(X_j), 5..9 are r-nu(Y_j), 10 and 11 are 0 and r.
    # A tuple (i,j,w) means height(j)>=height(i), strict if w=1.
    edges=[]
    def cmp(v,u,k):
        if k>=0:
            edges.append((u,v,int(k!=0)))
        if k<=0:
            edges.append((v,u,int(k!=0)))
    cmp(11,10,1)
    for j in I:
        cmp(j,10,int(j not in a))
        cmp(j+5,11,-int(j not in b))
        edges.append((j+5,j,0))
        for d,L in ((1,f),(2,g)):
            cmp((j+d)%5,j+5,L[i,j])
    return edges


def strict_cycle(edges):
    # A directed cycle with at least one strict inequality is impossible.
    adj=[[] for _ in range(12)]
    for a,b,w in edges:
        adj[a].append(b)
    for a,b,w in edges:
        if not w:
            continue
        seen={b}
        todo=[[b]]
        for path in todo:
            if path[-1]==a:
                return [a]+path
            for v in adj[path[-1]]:
                if v not in seen:
                    seen.add(v)
                    todo.append(path+[v])
    return None


def validate(edges,q):
    check(len(q)>=2 and q[0]==q[-1],"cycle not closed")
    check((q[0],q[1],1) in edges,"start not strict")
    check(all((a,b,0) in edges or (a,b,1) in edges for a,b in zip(q,q[1:])),"cycle step")


def trial(z,h,s,t,R,Q,A,B):
    records=[]
    for a,b in product(range(4),repeat=2):
        f=reverse(R,a)
        g=reverse(Q,b)
        for i in J:
            edges=constraints(A[i],B[i],i,f,g)
            q=strict_cycle(edges)
            if q:
                validate(edges,q)
                records.append([a,b,i,q])
                break
        else:
            raise ValueError("compatible comparison system")
    return dict(z=z,stars=h,step1=s[1:],step2=t[1:],cycles=records)


def compute():
    data=[trial(*t) for t in assignments()]
    check(len(data)==20 and all(len(v["cycles"])==16 for v in data),"coverage")
    counts=Counter(len(q)-1 for v in data for a,b,i,q in v["cycles"])
    return dict(rectangles=data,lengths=sorted([k,n] for k,n in counts.items()))


def pairs(items):
    d={}
    for key,v in items:
        check(key not in d,"duplicate")
        d[key]=v
    return d


def reject(_):
    raise ValueError("noninteger")


def verify(raw,ref):
    z=json.loads(raw,object_pairs_hook=pairs,parse_float=reject,parse_constant=reject)
    check(json.dumps(z,sort_keys=True)==json.dumps(ref,sort_keys=True),"certificate mismatch")


def tamper(result):
    raw=json.dumps(result)
    for mode in ("shape","corner","cycle","strict","omit","duplicate","float","bool","nan"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"lengths": [],'+raw[1:]
        elif mode in ("float","bool","nan"):
            s=dict(float="1.0",bool="true",nan="NaN")[mode]
            bad=raw.replace('"z": 1,','"z": '+s+',',1)
        else:
            f=q["rectangles"][0]
            if mode=="shape":
                f["stars"][0]=1-f["stars"][0]
            elif mode=="corner":
                f["step1"][0]+=1
            elif mode=="cycle":
                f["cycles"][0][3].pop()
            elif mode=="strict":
                f["cycles"][1][0]+=1
            else:
                q["rectangles"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"bad control setup")
        try:
            verify(bad,result)
        except ValueError as e:
            print("REJECT",mode,e)
        else:
            raise RuntimeError(mode)
    check(strict_cycle([(0,1,1),(1,2,0),(2,1,0)]) is None,"feasible weak cycle")
    edges=[(0,1,1),(1,2,0),(2,0,0)]
    validate(edges,strict_cycle(edges))
    print("CONTROL weak cycle allowed; strict cycle detected")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dst=ROOT/"rectangle3_check.json"
    result=compute()
    if args.generate:
        dst.write_text(json.dumps(result,indent=2)+"\n")
    verify(dst.read_text(),result)
    print("shapes",len(result["rectangles"]),"systems",sum(n for k,n in result["lengths"]))
    print("strict-cycle lengths",result["lengths"])
    if args.tamper:
        tamper(result)
    print("VERIFIED two pole directions against a constant integral block")
