#!/usr/bin/env python3
"""Optional x86-64 table loops. cycle_reflection.py checks the same JSON
from scratch without this file, assembly, a compiler or any binary inputs.
The shared library is built locally from the accompanying cycle_tables.s.
"""
from array import array
from collections import Counter
from ctypes import (CDLL,POINTER,c_void_p,c_int,c_uint64,c_uint16,
                    create_string_buffer,addressof)
import argparse
import json
import sys
from cycle_reflection import (ROOT,ORDER,COUNT,R,K,Tables,Field,catalog,field_checks,
                              plain_profiles,trans_profiles,spikes,diagonals,check,
                              center,join,tamper,verify,ADD,NEG,ROOTS,total)


def pack(raw):
    return create_string_buffer(bytes(raw))


def all_features(T,i):
    # At t=0 and t=1, each of f and g is a sum of one contribution
    # from exponent +1 and one from -1. No central summand is included.
    p=bytearray()
    m=bytearray()
    a=ROOTS[i]
    b=ROOTS[-i%5]
    c=ROOTS[3*i%5]
    d=ROOTS[-3*i%5]
    for e in range(ORDER):
        f,g,h,j,q=T.f[e],T.g2[e],T.h[e],T.j2[e],T.q[e]
        if T.trans:
            p.extend((f,g,a[f],c[g],q,0,0,0))
            m.extend((h,j,b[h],d[j],q,0,0,0))
        else:
            p.extend((ADD[f][h],0,ADD[a[f]][b[h]],0,q,0,0,0))
            m.extend((0,ADD[g][j],0,ADD[a[g]][b[j]],q,0,0,0))
    return pack(p+p),pack(m+m)


def reconstruct(T,e,j):
    if e<0:
        check(j==1,"zero exponent")
        return (0,0,0,0,0,0,-1,-1)
    check(1<=j<=COUNT,"line index")
    a,b,c,d=T.deltas[j-1]
    u,v=T.f[e+a],T.g2[e+(a if T.trans else b)]
    w,z=T.h[e+(b if T.trans else a)],T.j2[e+b]
    return (ADD[u][w],ADD[v][z],u,v,w,z,c+e,d+e)


def finish(T,entries,e1,e2,counts,buf):
    # Only t=0 and t=1 separately compatible are emitted. Test both
    # again with a common central block before incrementing the t=1 count.
    n=list(counts[:3])+[0]*5
    found=[]
    for k in range(counts[3]):
        l,r,code=buf[4*k:4*k+3]
        g=reconstruct(T,e1,l)
        h=reconstruct(T,e2,r)
        for f in entries[code]:
            x=total((f[0],g[0],h[0]))
            y=total((f[1],g[1],h[1]))
            if T.twin[x]!=y:
                continue
            for t,(a,b,c,d,u,v,w,z) in enumerate(T.factors):
                x=total((f[0],a[g[2]],b[g[4]],c[h[2]],d[h[4]]))
                y=total((f[1],u[g[3]],v[g[5]],w[h[3]],z[h[5]]))
                if T.twin[x]!=y:
                    break
                n[t+3]+=1
            else:
                if T.last(f,g,h):
                    n[7]+=1
                    found.append([list(v) for v in (f,g,h)])
    return n,sorted(found)


class Fast:
    def __init__(self,T,opts):
        check(sys.byteorder=="little" and array("H").itemsize==2,"x86-64 arrays")
        self.T=T
        self.opts=opts
        lib=CDLL(str(ROOT/"cycle_tables.so"))
        self.build0=lib.cycle_build
        self.build0.argtypes=[c_void_p]*6
        self.build0.restype=None
        self.join0=lib.cycle_join
        self.join0.argtypes=[POINTER(c_uint64)]
        self.join0.restype=c_int
        self.deltas=pack(array("H",(d for q in T.deltas for d in q)).tobytes())
        self.plusminus=[None,all_features(T,1),all_features(T,2)]
        self.add=pack(b"".join(bytes(row)+bytes(175) for row in ADD))
        check(len(ADD)==81 and all(len(row)==81 for row in ADD),"addition extent")
        seq=array("H")
        for code,pairs in enumerate(opts):
            check(code<81,"code range")
            for a,b in pairs:
                check(0<=a<6561 and 0<=b<6561,"pair range")
                seq.extend((a,b,code,0))
        self.pairs=pack(seq.tobytes())
        self.end=addressof(self.pairs)+len(seq)*2
        self.buf=(c_uint16*(65536*4))()
        self.cur=None
        self.checks=0

    def build(self,i,e):
        heads=(c_uint16*6561)()
        rows=create_string_buffer(7382*8)
        if e<0:
            heads[0]=1
        else:
            check(e<ORDER,"exponent range")
            p,m=self.plusminus[i]
            self.build0(addressof(self.deltas),addressof(p)+e*8,addressof(m)+e*8,
                        addressof(self.add),addressof(heads),addressof(rows))
        return heads,rows

    def test_build(self):
        T=self.T
        for i in (1,2):
            a,b=ROOTS[i],ROOTS[-i%5]
            s=(3*i if T.trans else i)%5
            c,d=ROOTS[s],ROOTS[-s%5]
            for e in (-1,0,243,ORDER-1):
                h,u=self.build(i,e)
                rows=u.raw
                expected=T.build(e)
                used=set()
                for code in range(6561):
                    j=h[code]
                    v=[]
                    while j:
                        check(1<=j<=COUNT and j not in used,"list integrity")
                        used.add(j)
                        r=reconstruct(T,e,j)
                        v.append(r)
                        test=bytes((r[0],r[1],ADD[a[r[2]]][b[r[4]]],ADD[c[r[3]]][d[r[5]]]))
                        check(rows[8*j:8*j+4]==test,"two frequencies")
                        j=int.from_bytes(rows[8*j+4:8*j+6],"little")
                    check(v[::-1]==(expected[code] or []),"list order and code")
                check(len(used)==(1 if e<0 else COUNT),"full count")
                self.checks+=len(used)

    def setup(self,entries):
        data=bytearray(81*8192)
        sizes=bytearray(81)
        for code,seq in entries.items():
            sizes[code]=len(seq)
            for r in seq:
                x,y=r[:2]
                for i in K:
                    t=ADD[i][x]
                    if t:
                        j=ADD[self.T.twin[t]][NEG[y]]
                        data[code*8192+81*i+j]+=1
        self.lookup=pack(data)
        self.sizes=pack(sizes)
        self.cur=entries

    def run(self,entries,e1,e2,compare):
        if entries is not self.cur:
            self.setup(entries)
        u,a=self.build(1,e1)
        v,b=self.build(2,e2)
        counts=(c_uint64*4)()
        args=(c_uint64*11)(addressof(u),addressof(v),addressof(a),addressof(b),
                           addressof(self.add),addressof(self.pairs),self.end,
                           addressof(self.lookup),addressof(self.sizes),addressof(counts),
                           addressof(self.buf))
        over=self.join0(args)
        if not over:
            n,found=finish(self.T,entries,e1,e2,counts,self.buf)
        if over or compare or found:
            z,r=join(self.T,center(entries,self.opts,self.T.twin),self.T.build(e1),self.T.build(e2))
            if over:
                return z,r
            check(n==z and found==sorted(r),"native versus portable")
            return z,r
        return n,found


def compute(trans,verbose=False,trial=False):
    field_checks()
    B=Field()
    T=Tables(B,trans)
    controls=T.controls()
    spikes(T)
    entries=catalog(B,trans)
    opts=trans_profiles() if trans else plain_profiles()
    fast=Fast(T,opts)
    fast.test_build()
    print("native table records compared",fast.checks,flush=True)
    if trial:
        # This path never writes a certificate.
        ps=sorted(entries)
        for j in range(9):
            z=fast.run(entries[ps[j*29]],[-1,0,42,800,2500,3,9,888,222][j],
                       [-1,450,22,99,1111,500,0,1,15000][j],True)
            print("trial",j,z[0],flush=True)
        return
    data=diagonals()
    records=[]
    samples=0
    for i,(p,mass) in enumerate(data):
        compare=i in (0,1,2,250,500,750,len(data)-1) or i%2000==0
        n,found=fast.run(entries[p[:5]],T.index[p[5:10]],T.index[p[10:15]],compare)
        samples+=compare
        if verbose and (i%1000==0 or found or compare):
            print("row",i,n,"portable" if compare else "",file=sys.stderr,flush=True)
        records.append([list(p),mass,n,found])
    print("full joins compared",samples,flush=True)
    totals=[sum(r[2][j] for r in records) for j in range(8)]
    return dict(type="transpose" if trans else "ordinary",poly=list(B.p),normal=list(B.e),
                primitive=list(T.g),angles=T.angles,tests=controls,profiles=sum(map(len,opts)),
                central=sum(len(r) for m in entries.values() for r in m.values()),outside=COUNT,
                orbits=sorted([s,m] for s,m in Counter(m for p,m in data).items()),
                total=totals,rows=records)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    cli.add_argument("--verbose",action="store_true")
    cli.add_argument("--transpose",action="store_true")
    cli.add_argument("--trial",action="store_true")
    args=cli.parse_args()
    dest=ROOT/("cycle_reflection_transpose.json" if args.transpose else "cycle_reflection.json")
    result=compute(args.transpose,args.verbose,args.trial)
    if args.trial:
        sys.exit(0)
    if args.generate:
        dest.write_text(json.dumps(result,separators=(",",":"))+"\n")
    verify(dest.read_text(),result)
    print("mode",result["type"],"generator",result["primitive"],"angles",result["angles"])
    print("orbits",len(result["rows"]),result["orbits"])
    print("central",result["central"],"outside",result["outside"],"profiles",result["profiles"])
    print("direct controls",result["tests"],"spikes",3)
    print("totals",result["total"])
    if args.tamper:
        tamper(result)
    print("VERIFIED reflection plus cycle, rank-one block counts")
