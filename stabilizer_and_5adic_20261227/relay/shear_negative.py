#!/usr/bin/env python3
"""Exact reflected shear. Portable replay is the default.
--fast uses only the two supplied local System V assembly sources.
All candidate indices, offsets, lists and lookup addresses come from
recomputed field data. No values from input JSON reach native code.
"""
from array import array
from collections import defaultdict, Counter
from ctypes import (CDLL, POINTER, c_uint64, c_void_p, c_int, c_uint16,
                    addressof, create_string_buffer)
from itertools import product
import argparse
import json
import sys
from cycle_reflection import (ROOT,Tables,ORDER,COUNT,Field,amp,D,field_checks,
                              plain_profiles,trans_profiles,verify,check,I,ADD,total)
from negation_lift import central_factors,J,CUBE,CODE,ROOTS,MUL
from transpose_lift import catalog
from shear_diag import ft,NINTH,reps,check_direct
from shear_lift import NEEDED,saved,delta_factors,full_test,controls


def tamper(c):
    raw=json.dumps(c,separators=(",",":"))
    for key in ("duplicate","decimal","nan","boolean","mode","basis","profiles","orbit",
                "diag","mass","constant","cross","total","omit","found","primitive"):
        q=json.loads(raw)
        if key=="duplicate":
            bad='{"rows":[],'+raw[1:]
        elif key in ("decimal","nan","boolean"):
            z=str(q["profiles"])
            bad=raw.replace('"profiles":'+z,'"profiles":'+dict(decimal=z+".0",nan="NaN",boolean="true")[key],1)
        else:
            if key=="mode":q["type"]="wrong"
            if key=="basis":q["coefficients"][1][3]^=1
            if key=="profiles":q["profiles"]+=1
            if key=="orbit":q["orbits"].pop()
            if key=="diag":q["rows"][0][0][2]^=1
            if key=="mass":q["rows"][1][1]^=1
            if key=="constant":q["rows"][2][2][2]-=1
            if key=="cross":q["rows"][3][2][3]+=1
            if key=="total":q["total"][2]-=1
            if key=="omit":q["rows"].pop()
            if key=="found":q["rows"][4][3].append([0,0,0,0])
            if key=="primitive":q["primitive"][0]^=1
            bad=json.dumps(q,separators=(",",":"))
        check(bad!=raw,"negative control")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",key,err)
        else:raise RuntimeError(key)


def central(trans):
    rows=defaultdict(lambda:defaultdict(list))
    if trans:
        for p,tab in catalog(-1).items():
            for code,seq in tab.items():
                for u,v,w,z in seq:
                    rows[p][code].append(saved(u,NINTH[v],w,NINTH[z]))
    else:
        for a,b,c in product(range(3),J,J):
            p=bytes((a,b,c,CUBE[c],CUBE[b]))
            for r in central_factors(p):
                x=bytes(J[t//9] for t in r)
                y=bytes(J[t%9] for t in r)
                q=[bytes(MUL[x[s]][y[(s+d)%5]] for s in I) for d in D]
                code=CODE[total(q[0])]+9*CODE[total(q[2])]
                check(all(CUBE[total(q[k])]==total(q[k+1]) for k in (0,2)),
                      "central negative shifts")
                f=saved(*(amp(t,d,1 if d>0 else -1) for d,t in zip(D,q)))
                rows[p][code].append(f)
    table={p:dict(tab) for p,tab in rows.items()}
    check(len(table)==243 and sum(len(a) for t in table.values() for a in t.values())
          ==(14763 if trans else 29283),"central catalogue")
    return table


def factors(T,i):
    # For z=x*tau^(d/i)(y) the Fourier coefficient of the i-th row
    # at frequency one is w^(d/2) times the frequency-i coefficient of q.
    # Each conjugate row contributes the second lane of each record.
    pos,neg=bytearray(),bytearray()
    r=ROOTS[3]
    t=ROOTS[1]
    a=ROOTS[2 if T.trans else 3]
    b=ROOTS[4 if T.trans else 1]
    for e,z in enumerate(T.exps):
        q=T.B.norm9(z)
        c=bytes(CUBE[x] for x in q)
        u,v,h,j=ft(q,i),ft(q,-i),ft(c,i),ft(c,-i)
        if T.trans:
            h,j=j,h
        pos.extend((r[u],a[h],t[u],b[h],T.q[e],0,0,0))
        neg.extend((r[v],a[j],t[v],b[j],T.q[e],0,0,0))
    return bytes(pos+pos),bytes(neg+neg)


def combine_rows(f,g):
    return ADD[f[0]][g[0]],ADD[f[1]][g[1]],f,g


class Test:
    def __init__(self,T,opts):
        self.T=T
        self.opts=opts
        self.c=delta_factors(T.B)
        controls(self.c)
        self.fp=[None,factors(T,1),factors(T,2)]
        # 1/2=3, -1/2=2, 2/2=1, -2/2=-1 in F5
        self.angles=[None,T.deltas,tuple((d,c,a,b) for a,b,c,d in T.deltas)]

    def values(self,i,e,j):
        if e<0:
            check(j==1,"zero case")
            z=saved(0,0,0,0)
            return 0,combine_rows(z,z)
        check(1<=j<=COUNT and e<ORDER,"row indices")
        p,m=self.fp[i]
        a,b,c,d=self.angles[i][j-1]
        a,b,c,d=(8*(e+t) for t in (a,b,c,d))
        code=p[a+4]+9*m[b+4]+81*p[c+4]+729*m[d+4]
        one=saved(p[a],m[b],p[c+2],m[d+2])
        two=(saved(p[a+1],m[b+1],p[c+3],m[d+3]) if self.T.trans
             else saved(m[b+1],p[a+1],m[d+3],p[c+3]))
        return code,combine_rows(one,two)

    def direct(self,i,e,j):
        # Independent small sample: form both physical outer factors
        # first, then convert their rank-one products to normal coordinates.
        if e<0:
            z=saved(0,0,0,0)
            return 0,combine_rows(z,z)
        T=self.T
        B=T.B
        k=pow(i,-1,5)
        x=B.product9(T.exps[e],T.exps[j-1])
        y=T.exps[(1-j)%ORDER]
        check(B.product9(x,y)==T.exps[e],"block factorization")
        q={}
        r={}
        for d in D:
            z=B.norm9(B.product9(x,B.tau(y,d*k)))
            q[d]=bytes(z[k*s%5] for s in I)
        for d in D:
            r[d]=bytes(CUBE[q[d][(-s-d)%5] if T.trans else q[-d][-s%5]] for s in I)
        code=sum(9**b*CODE[total(q[d])] for b,d in enumerate(D))
        def piece(u):
            return saved(*(amp(u[d],d,1 if d>0 else -1) for d in D))
        return code,combine_rows(piece(q),piece(r))

    def checks(self):
        n=0
        for i in (1,2):
            for e in (-1,0,101,12777,ORDER-1):
                for j in ((1,) if e<0 else range(1,COUNT+1,31)):
                    check(self.direct(i,e,j)==self.values(i,e,j),"direct paired amplitudes")
                    n+=1
        return n

    def build(self,i,e):
        g=[None]*6561
        for j in range(1,2 if e<0 else COUNT+1):
            k,v=self.values(i,e,j)
            if g[k] is None:
                g[k]=[]
            g[k].append((j,v))
        return g

    def test(self,f,g,h):
        return full_test((f,g[2],h[2],h[3],g[3]),self.c)

    def run(self,entries,e1,e2):
        one=self.build(1,e1)
        two=self.build(2,e2)
        counts=[0]*4
        found=[]
        for code,seq in entries.items():
            matches=defaultdict(list)
            for j,f in enumerate(seq):
                matches[NEEDED[f[0]],NEEDED[f[1]]].append((j,f))
            for a,b in self.opts[code]:
                if not one[a] or not two[b]:
                    continue
                counts[0]+=1
                counts[1]+=len(seq)*len(one[a])*len(two[b])
                for u,g in one[a]:
                    for v,h in two[b]:
                        key=ADD[g[0]][h[0]],ADD[g[1]][h[1]]
                        for k,f in matches.get(key,()):
                            counts[2]+=1
                            if self.test(f,g,h):
                                counts[3]+=1
                                found.append([code,k,u,v])
        return counts,sorted(found)


def pack(data):
    return create_string_buffer(bytes(data))


class Fast:
    def __init__(self,t):
        self.t=t
        check(sys.byteorder=="little" and array("H").itemsize==2,"x86-64 arrays")
        lib=CDLL(str(ROOT/"shear_tables.so"))
        self.f=lib.shear_build
        self.f.argtypes=[c_void_p]*6
        self.f.restype=None
        self.g=lib.cycle_join
        self.g.argtypes=[POINTER(c_uint64)]
        self.g.restype=c_int
        self.delta=[None]
        self.data=[None]
        for i in (1,2):
            self.delta.append(pack(array("H",(u for row in t.angles[i] for u in row)).tobytes()))
            self.data.append(tuple(pack(z) for z in t.fp[i]))
        self.arith=pack(b"".join(bytes(row)+bytes(175) for table in (MUL,ADD) for row in table))
        seq=array("H")
        for code,pairs in enumerate(t.opts):
            for a,b in pairs:
                check(0<=code<81 and 0<=a<6561 and 0<=b<6561,"selector bounds")
                seq.extend((a,b,code,0))
        self.pairs=pack(seq.tobytes())
        self.end=addressof(self.pairs)+len(seq)*2
        self.buf=(c_uint16*(65536*4))()
        self.cur=None

    def build(self,i,e):
        h=(c_uint16*6561)()
        z=create_string_buffer((COUNT+1)*8)
        if e<0:
            h[0]=1
        else:
            check(e<ORDER,"safe exponent")
            pos,neg=self.data[i]
            self.f(addressof(self.delta[i]),addressof(pos)+8*e,addressof(neg)+8*e,
                   addressof(self.arith),addressof(h),addressof(z))
        return h,z

    def compare(self):
        n=0
        for i in (1,2):
            for e in (-1,0,11,3000,ORDER-1):
                h,z=self.build(i,e)
                a=z.raw
                expected=self.t.build(i,e)
                for k in range(6561):
                    x=h[k]
                    for j,v in reversed(expected[k] or []):
                        check(j==x and a[8*x:8*x+4]==bytes(v[:2]*2),"native block")
                        x=int.from_bytes(a[8*x+4:8*x+6],"little")
                        n+=1
                    check(x==0,"end of chain")
        return n

    def setup(self,entries):
        data=bytearray(81*8192)
        sizes=bytearray(81)
        index=defaultdict(list)
        for code,seq in entries.items():
            sizes[code]=len(seq)
            for j,f in enumerate(seq):
                pos=code*8192+81*NEEDED[f[0]]+NEEDED[f[1]]
                data[pos]+=1
                index[pos].append((j,f))
        self.val=pack(data)
        self.sizes=pack(sizes)
        self.index=dict(index)
        self.cur=entries

    def run(self,entries,e1,e2,compare):
        if self.cur is not entries:
            self.setup(entries)
        a,c=self.build(1,e1)
        b,d=self.build(2,e2)
        count=(c_uint64*4)()
        args=(c_uint64*11)(addressof(a),addressof(b),addressof(c),addressof(d),
                           addressof(self.arith)+20736,addressof(self.pairs),self.end,
                           addressof(self.val),addressof(self.sizes),addressof(count),
                           addressof(self.buf))
        if self.g(args):
            return self.t.run(entries,e1,e2)
        found=[]
        n=0
        buf=self.buf
        for k in range(0,4*count[3],4):
            u,v,code=buf[k],buf[k+1],buf[k+2]
            g=self.t.values(1,e1,u)[1]
            h=self.t.values(2,e2,v)[1]
            pos=code*8192+81*ADD[g[0]][h[0]]+ADD[g[1]][h[1]]
            for j,f in self.index[pos]:
                n+=1
                if self.t.test(f,g,h):
                    found.append([code,j,u,v])
        check(n==count[2],"all emitted completions")
        result=list(count[:3])+[len(found)],sorted(found)
        if compare or found:
            check(result==self.t.run(entries,e1,e2),"portable comparison")
        return result


def compute(trans,fast,verbose,trial):
    field_checks()
    B=Field()
    T=Tables(B,trans)
    entries=central(trans)
    opts=plain_profiles() if trans else trans_profiles()
    t=Test(T,opts)
    n=t.checks()
    print("direct comparisons",n,flush=True)
    z=Fast(t) if fast else None
    if fast:
        print("native records compared",z.compare(),flush=True)
    if trial:
        for k,p in enumerate(sorted(entries)[::31]):
            e1=(-1,12,1957,441,84,0,11,12345)[k]
            e2=(-1,50,114,122,56,0,505,2)[k]
            u=z.run(entries[p],e1,e2,True) if fast else t.run(entries[p],e1,e2)
            print("trial",k,u[0],flush=True)
        return
    data=reps(B,-1,verbose)
    records=[]
    samples=0
    for j,(p,mass) in enumerate(data):
        e1,e2=(T.index[bytes(p[5*i+(i*k)%5] for k in I)] for i in (1,2))
        compare=j in (0,1,2,500,len(data)-1) or j%2500==0
        if compare:
            check_direct(B,p,-1)
            samples+=1
        mid=entries[p[:5]]
        counts,found=z.run(mid,e1,e2,compare) if fast else t.run(mid,e1,e2)
        records.append([list(p),mass,counts,found])
        if verbose and (compare or j%500==0 or found):
            print("row",j,counts,"portable" if compare else "",file=sys.stderr,flush=True)
    print("sampled diagonals",samples,flush=True)
    return dict(type="transpose" if trans else "ordinary",coefficients=t.c,
                profiles=sum(len(seq) for seq in opts),orbits=sorted([s,m] for s,m in Counter(
                    mass for p,mass in data).items()),rows=records,primitive=list(T.g),
                centers=sum(len(v) for seq in entries.values() for v in seq.values()),
                lines=COUNT,tests=n,total=[sum(a[2][k] for a in records) for k in range(4)])


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose","transpose","trial","fast"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    result=compute(args.transpose,args.fast,args.verbose,args.trial)
    if not args.trial:
        dest=ROOT/("shear_negative_transpose.json" if args.transpose else "shear_negative.json")
        if args.generate:
            dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
        verify(dest.read_text(),result)
        print("mode",result["type"],"basis factors",result["coefficients"])
        print("orbits",len(result["rows"]),result["orbits"],"profiles",result["profiles"])
        print("totals",result["total"])
        if args.tamper:
            tamper(result)
        print("VERIFIED negative shear rank-one blocks")
