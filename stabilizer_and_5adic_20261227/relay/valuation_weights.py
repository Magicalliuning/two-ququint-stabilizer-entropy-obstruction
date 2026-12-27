#!/usr/bin/env python3
"""Exact universal obstructions for seven reduced weight tables (char k != 5).

Only the template positions are read from valuation_geometry.json.
We build all 12 coefficients from scratch, check the short eliminations
A-F (including F's horizontal mirror equation ag+bd+df+eg), and provide
norm certificates for every branch of G at once.
"""
from itertools import combinations, product
from math import gcd
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parent
TEMPLATES = {
    "A": ["","0","0","0","1234"],
    "B": ["","0","0","14","023"],
    "C": ["0","0","1","23","14"],
    "D": ["0","0","1","3","124"],
    "E": ["0","0","1","13","013"],
    "F": ["0","0","14","23","14"],
    "G": ["0","0","14","023","14"],
}
USED = {
    "A": "cd ce cf cg ac ag+bd ab+bc de+ef+fg",
    "B": "ab ac ad cg df ag+bf",
    "C": "de fg ab ef cf bf ac+bg",
    "D": "ef ab cd ce ad be af+de",
    "E": "fg bc eg be bf+cg",
    "F": "ab ef ac+bh ad+bg cg+dh cd+gh cf+eh de+fg ah+bc+ce+fh",
    "G": "ab fg ac+bi ad+bh cg+fi df+gh af+bg+ci ag+bf+dh",
}


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def _no_dup_pairs(pairs_list):
    obj = {}
    for k, v in pairs_list:
        check(k not in obj, f"duplicate JSON key: {k}")
        obj[k] = v
    return obj


def _reject_float(raw):
    raise ValueError(f"float forbidden in JSON: {raw}")


def _reject_const(raw):
    raise ValueError(f"non-finite JSON constant: {raw}")


def _reject_bool(obj, path="$"):
    if isinstance(obj, bool):
        raise ValueError(f"boolean forbidden in JSON at {path}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_bool(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _reject_bool(v, f"{path}[{i}]")


def load_json_strict(text):
    data = json.loads(
        text,
        object_pairs_hook=_no_dup_pairs,
        parse_float=_reject_float,
        parse_constant=_reject_const,
    )
    _reject_bool(data)
    return data


def pairs(name):
    P = [(i,int(x)) for i,row in enumerate(TEMPLATES[name]) for x in row]
    out = {}
    for i,j in combinations(range(len(P)),2):
        r,x = P[i]
        s,y = P[j]
        key = min(((r-s)%5,(x-y)%5),((s-r)%5,(y-x)%5))
        out.setdefault(key,[]).append(chr(97+i)+chr(97+j))
    check(len(out)==12,"missing displacement")
    eq = ["+".join(out[k]) for k in sorted(out)]
    check(set(USED[name].split())<=set(eq), name+" coefficient mismatch")
    return eq


# Laurent polynomials over Z. Variables are encoded by 4-tuples of powers.
class LP(dict):
    def __init__(self,q=0):
        if isinstance(q,int):
            q = {(0,0,0,0):q}
        super().__init__({k:v for k,v in q.items() if v})

    def __add__(self,n):
        h = dict(self)
        for k,v in LP(n).items():
            h[k]=h.get(k,0)+v
        return LP(h)

    __radd__=__add__

    def __neg__(self):
        return LP({k:-v for k,v in self.items()})

    def __sub__(self,n):
        return self+-LP(n)

    def __rsub__(self,n):
        return LP(n)+-self

    def __mul__(self,n):
        h={}
        for k,v in self.items():
            for j,t in LP(n).items():
                g=tuple(a+b for a,b in zip(k,j))
                h[g]=h.get(g,0)+v*t
        return LP(h)

    __rmul__=__mul__

    def inv(self):
        check(len(self)==1 and list(self.values())[0] in (1,-1),"Laurent inverse")
        return LP({tuple(-j for j in k):v for k,v in self.items()})

    def subvar(self,i,p):
        out=LP()
        for k,v in self.items():
            u=list(k)
            a=u[i]
            u[i]=0
            term=LP({tuple(u):v})
            for _ in range(abs(a)):
                term=term*(p if a>0 else p.inv())
            out=out+term
        return out


def variable(i):
    return LP({tuple(int(i==j) for j in range(4)):1})


def residual(q,d):
    return sum((d[x]*d[y] for x,y in (w for w in q.split("+"))),LP(-1))


def short_check():
    w,b,s,t = map(variable,range(4))
    v=w.inv()
    # Single-product equations propagate both w and its inverse.
    rec={}
    for n,states in dict(A=[w,b,v,w,w,w,w],B=[w,v,v,v,None,w,w],
            C=[w,v,v,w,v,w,v],D=[w,v,w,v,v,w],E=[None,v,w,None,w,w,v]).items():
        # Derive the states by alternating through edges, allowing one
        # odd cycle in D. Check they were forced, including free letter b.
        eq = USED[n].split()
        root = "c" if n=="E" else "a"
        d={root:w}
        if n=="A":
            d["b"]=b
        for _ in range(8):
            for q in eq:
                if len(q)==2:
                    x,y=q
                    if x in d and y not in d:
                        d[y]=d[x].inv()
                    if y in d and x not in d:
                        d[x]=d[y].inv()
        expected = {chr(97+i):z for i,z in enumerate(states) if z is not None}
        if n=="D":
            # In the generated tree, all entries equal w or 1/w.
            check(set(d)==set(expected) and all(z in (w,v) for z in d.values()),n)
            sing=[residual(q,d) for q in eq if len(q)==2]
            check(w*w-1 in sing or v*v-1 in sing,"D odd cycle")
            d={key:w for key in d}
            check(residual(eq[-1],d)-2*(w*w-1)==LP(1),"D")
        else:
            check(d==expected,n+" propagation")
            check(all(not residual(q,d) for q in eq if len(q)==2),n+" units")
            if n=="A":
                f,g,h=[residual(q,d) for q in eq[-3:]]
                check(f==w*w+w*b-1 and g==b*(w+v)-1 and h==3*w*w-1,"A")
                J=f+(g-f)*(-w*w)
                check(J==w*w*w*w+w*w-1,"A elimination")
                check(9*J-(3*w*w+4)*h==LP(-5),"A char")
            else:
                check(residual(eq[-1],d)==dict(B=w*w,C=v*v,E=LP(1))[n],n+" end")
        rec[n]=eq[-1]
    # a=w, b=1/w, e=b (second independent variable), f=1/e.
    e=b
    d=dict(a=w,b=v,c=v*s,d=v*t,e=e,f=e.inv(),g=w*(1-t),h=w*(1-s))
    R=[residual(q,d) for q in USED["F"].split()]
    check(not any(R[:4]),"F substitution")
    check(R[4]==-(1-s)*(1-t)-s*t,"F cg+dh")
    check(R[5]+w*w*R[4]==(v*v-w*w)*s*t-1,"F cd+gh")
    x,y=w*e,w*e.inv()
    check(x*R[6]==(x-1)*(x*(1-s)-s),"F x")
    check(y*R[7]==(y-1)*(y*(1-t)-t),"F y")
    # If x and y are both different from 1 then s*t = x*y*(1-s)*(1-t).
    check(x*y==w*w,"F product")
    # Horizontal negation interchanges e,f. Set e=a. Then x=a^2 != 1,
    # and s=x/(1+x). The last equation has residual exactly 1.
    end=R[8].subvar(1,w)
    check(end-1==(v*v-1)*(s*(1+w*w)-w*w),"F last")
    rec["F"]="unit residual"
    return rec


# Z[zeta_5] in the power basis 1, zeta, zeta^2, zeta^3.
def reduced(a):
    return tuple(a[j]-a[4] for j in range(4))


def w(j):
    return reduced([int(i==j%5) for i in range(5)])


Z=(0,0,0,0)
O=w(0)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def neg(x):
    return tuple(-b for b in x)


def sub(x,y):
    return add(x,neg(y))


def mul(x,y):
    t=[0]*5
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            t[(i+j)%5]+=a*b
    return reduced(t)


def conj(x,t):
    z=Z
    for i,a in enumerate(x):
        z=add(z,tuple(a*j for j in w(i*t)))
    return z


def norm(x):
    q=O
    for j in range(1,5):
        q=mul(q,conj(x,j))
    check(q[1:]==Z[1:],"norm")
    return abs(q[0])


def choices(j):
    if j:
        s=neg(add(w(2*j),w(4*j)))
        check(mul(add(O,w(j)),s)==w(j),"G parameter")
        return [s]
    roots=[neg(add(w(k),w(-k))) for k in (1,2)]
    check(add(*roots)==O and mul(*roots)==neg(O),"golden polynomial")
    return roots


def records():
    for u,v in product(range(5),repeat=2):
        a=w(3*(u+v))
        b=w(-3*(u+v))
        f=mul(w(u),b)
        g=mul(w(v),b)
        check(mul(f,g)==O and mul(a,b)==O,"G units")
        for s,t in product(choices(u),choices(v)):
            yield u,v,s,t,[a,b,mul(b,s),mul(b,t),None,f,g,mul(a,sub(O,t)),mul(a,sub(O,s))]


def solve(C,eq):
    d={chr(97+i):z for i,z in enumerate(C)}
    out={}
    for line in eq:
        l,b=Z,neg(O)
        for x,y in line.split("+"):
            if d[x] is None:
                l=add(l,d[y])
            elif d[y] is None:
                l=add(l,d[x])
            else:
                b=add(b,mul(d[x],d[y]))
        out[line]=(l,b)
    check(all(out[q]==(Z,Z) for q in USED["G"].split()),"G eight input equations")
    t=neg(add(O,O))
    for z in C:
        if z is not None:
            t=add(t,mul(z,z))
    vals={}
    for k,(l,b) in out.items():
        if l==Z:
            if b!=Z:
                vals[k]=b
        else:
            vals[k+"^2"]=add(mul(b,b),mul(mul(l,l),t))
    for (a,(l,b)),(k,(g,h)) in combinations(out.items(),2):
        val=sub(mul(l,h),mul(b,g))
        if val!=Z:
            vals[a+" ; "+k]=val
    measures={k:norm(z) for k,z in vals.items() if z!=Z}
    diag=gcd(*measures.values())
    check(diag==1,"cyclotomic obstruction")
    # Retain a short reproducible set, including exact norms.
    witness=[]
    d0=0
    for k,m in sorted(measures.items(),key=lambda a:(a[1],a[0])):
        if gcd(d0,m)!=d0:
            witness.append([k,m])
            d0=gcd(d0,m)
        if d0==1:
            break
    check(d0==1,"norm proof")
    return witness


def compute(geo):
    coords=sorted([["".join(map(str,row)) for row in pts]
                   for j in ("four","five") for pts,_ in geo[j]["templates"]])
    check(coords==sorted(TEMPLATES.values()),"input geometry")
    eq={name:pairs(name) for name in sorted(TEMPLATES)}
    check("ag+bd+df+eg" in eq["F"],"F horizontal mirror equation missing")
    short=short_check()
    check(norm(sub(O,w(1)))==5 and norm(Z)==0 and norm(O)==1,"known norms")
    results=[]
    for u,v,s,t,C in records():
        results.append(dict(u=u,v=v,s=list(s),t=list(t),norm_gcd_witness=solve(C,eq["G"])))
    check(len(results)==36,"G branches")
    return dict(positions=TEMPLATES,coefficients=eq,end=short,G=results)


def verify(a,b):
    check(json.dumps(a,sort_keys=True)==json.dumps(b,sort_keys=True),"certificate mismatch")


def tamper(cert,result,geo):
    for mode in ("positions","equation","short","root","norm","omit","input"):
        q=json.loads(json.dumps(cert))
        h=json.loads(json.dumps(geo))
        if mode=="positions":
            q["positions"]["A"][1]="2"
        elif mode=="equation":
            q["coefficients"]["G"].pop()
        elif mode=="short":
            q["end"]["E"]="ab"
        elif mode=="root":
            q["G"][0]["s"][0]+=1
        elif mode=="norm":
            q["G"][0]["norm_gcd_witness"][0][1]+=2
        elif mode=="omit":
            q["G"].pop()
        else:
            h["five"]["templates"].pop()
        try:
            verify(q,result if mode!="input" else compute(h))
        except ValueError as reason:
            print("REJECT",mode,reason)
        else:
            raise RuntimeError(mode)
    # Strict JSON parser regressions (dup keys, floats, constants, booleans).
    raw_cert = json.dumps(cert)
    raw_geo = json.dumps(geo)
    strict_cases = [
        ("dup_key", raw_cert.replace('{"positions":', '{"positions": {"A": []}, "positions":', 1)),
        ("cert_float", raw_cert.replace('"u": 0', '"u": 0.0', 1)),
        ("cert_nan", raw_cert.replace('"u": 0', '"u": NaN', 1)),
        ("cert_bool", raw_cert.replace('"u": 0', '"u": false', 1)),
        ("geo_dup_key", raw_geo.replace('{', '{"four": {}, ', 1)),
        ("geo_float", raw_geo.replace('"five_point_pairs": 961', '"five_point_pairs": 961.0', 1)),
        ("geo_bool", raw_geo.replace('"five_point_pairs": 961', '"five_point_pairs": true', 1)),
    ]
    for mode, blob in strict_cases:
        check(blob != (raw_cert if mode.startswith(("dup_", "cert_")) else raw_geo), f"tamper setup failed: {mode}")
        try:
            parsed = load_json_strict(blob)
            if mode.startswith("geo_"):
                compute(parsed)
            else:
                verify(parsed, result)
        except ValueError as reason:
            print("REJECT",mode,reason)
        else:
            raise RuntimeError(mode)
    print("CONTROL norms 0, 1, 5 and exact Laurent identities")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    file=ROOT/"valuation_weights.json"
    source=load_json_strict((ROOT/"valuation_geometry.json").read_text())
    result=compute(source)
    if args.generate:
        file.write_text(json.dumps(result,indent=2)+"\n")
    cert=load_json_strict(file.read_text())
    verify(cert,result)
    for n,eq in cert["coefficients"].items():
        print(n," ".join(eq))
    print("cyclotomic branches",len(cert["G"]),"gcd 1 in every branch")
    print("max witness length",max(len(r["norm_gcd_witness"]) for r in cert["G"]))
    if args.tamper:
        tamper(cert,result,source)
    print("VERIFIED seven weight tables (char k != 5)")
