#!/usr/bin/env python3
"""Optional extra native filter. The output schema and entire pure-Python
verifier in shear_negative.py are unchanged. Each filter survivor is
reconstructed and checked again for both steps and all four shifts.
"""
from array import array
from ctypes import CDLL,c_void_p,c_uint64,c_uint16,c_int,POINTER,addressof,create_string_buffer
import argparse
import json
import sys
from collections import Counter
from shear_negative import (ROOT,Fast,Test,Field,Tables,ORDER,COUNT,central,field_checks,
                             check,ADD,MUL,NEEDED,total,plain_profiles,trans_profiles,
                             check_direct,reps,tamper,verify,pack)


class Screen(Fast):
    def __init__(self,t):
        super().__init__(t)
        lib=CDLL(str(ROOT/"shear_screen.so"))
        self.copy=lib.shear_pieces
        self.copy.argtypes=[c_void_p]*5+[c_int]
        self.copy.restype=None
        self.filter=lib.shear_filter
        self.filter.argtypes=[POINTER(c_uint64)]
        self.filter.restype=c_int
        check([t.c[i][(i-1)%5] for i in range(5)]==[1,1,3,9,3],"coefficient order")
        self.first=0
        self.sent=0
        self.fallback=0
        self.compared=0

    def make(self,i,e,r):
        a=create_string_buffer((COUNT+1)*8)
        if e>=0:
            p,m=self.data[i]
            self.copy(addressof(p)+8*e,addressof(m)+8*e,addressof(self.delta[i]),
                      addressof(r),addressof(a),int(self.t.T.trans))
        return a

    def verify_records(self):
        n=0
        for i in (1,2):
            for e in (-1,0,254,12340,ORDER-1):
                h,b=self.build(i,e)
                z=self.make(i,e,b).raw
                for j in range(1,2 if e<0 else COUNT+1):
                    x,y,f,g=self.t.values(i,e,j)[1]
                    check(z[j*8:j*8+6]==bytes((x,y,f[2],f[3],g[2],g[3])),"copy offsets")
                    n+=1
        return n

    def setup(self,entries):
        super().setup(entries)
        heads=(c_uint16*(81*8192))()
        a=bytearray(4)
        for pos,vals in self.index.items():
            for j,f in vals:
                old=heads[pos]
                idx=len(a)//4
                check(0<idx<65536,"central node range")
                a.extend((f[2],f[3],old%256,old//256))
                heads[pos]=idx
        self.heads=heads
        self.nodes=pack(a)

    def expectation(self,buf,e1,e2):
        out=[]
        for u,v,c in buf:
            g=self.t.values(1,e1,u)[1]
            h=self.t.values(2,e2,v)[1]
            pos=c*8192+81*ADD[g[0]][h[0]]+ADD[g[1]][h[1]]
            for j,f in self.index[pos]:
                r=(f,g[2],h[2],h[3],g[3])
                value=total(MUL[self.t.c[i][(i-1)%5]][MUL[r[i][2]][r[(i-1)%5][3]]]
                            for i in range(5))
                if not value:
                    out.append((u,v,c))
                    break
        return out

    def run(self,entries,e1,e2,compare):
        if entries is not self.cur:
            self.setup(entries)
        a,c=self.build(1,e1)
        b,d=self.build(2,e2)
        count=(c_uint64*4)()
        args=(c_uint64*11)(addressof(a),addressof(b),addressof(c),addressof(d),
                           addressof(self.arith)+20736,addressof(self.pairs),self.end,
                           addressof(self.val),addressof(self.sizes),addressof(count),
                           addressof(self.buf))
        if self.g(args):
            self.fallback+=1
            return self.t.run(entries,e1,e2)
        one=self.make(1,e1,c)
        two=self.make(2,e2,d)
        buf=self.buf
        n=count[3]
        if compare:
            expect=self.expectation([tuple(buf[4*j:4*j+3]) for j in range(n)],e1,e2)
            self.compared+=n
        extra=(c_uint64*7)(addressof(buf),n,addressof(one),addressof(two),
                            addressof(self.arith),addressof(self.heads),addressof(self.nodes))
        keep=self.filter(extra)
        check(0<=keep<=n,"filtered bound")
        self.first+=n
        self.sent+=keep
        if compare:
            check(expect==[tuple(buf[4*j:4*j+3]) for j in range(keep)],"full first-cross list")
        found=[]
        for k in range(0,4*keep,4):
            u,v,code=buf[k],buf[k+1],buf[k+2]
            g=self.t.values(1,e1,u)[1]
            h=self.t.values(2,e2,v)[1]
            pos=code*8192+81*ADD[g[0]][h[0]]+ADD[g[1]][h[1]]
            for j,f in self.index[pos]:
                if self.t.test(f,g,h):
                    found.append([code,j,u,v])
        result=list(count[:3])+[len(found)],sorted(found)
        if compare or found:
            check(result==self.t.run(entries,e1,e2),"replayed plain join")
        return result


def compute(trans,trial,verbose):
    field_checks()
    B=Field()
    T=Tables(B,trans)
    entries=central(trans)
    opts=plain_profiles() if trans else trans_profiles()
    t=Test(T,opts)
    n=t.checks()
    print("paired factor checks",n,flush=True)
    z=Screen(t)
    print("native builders",z.compare(),z.verify_records(),flush=True)
    if trial:
        for j,p in enumerate(sorted(entries)[::31]):
            e1=(-1,0,500,50,7,12345,97,111)[j]
            e2=(-1,3,11,22,0,1331,20,30000)[j]
            counts,found=z.run(entries[p],e1,e2,True)
            print("trial",j,counts,z.compared,z.sent,flush=True)
        return
    data=reps(B,-1,verbose)
    records=[]
    samples=0
    for j,(p,mass) in enumerate(data):
        e1,e2=(T.index[bytes(p[5*i+(i*k)%5] for k in range(5))] for i in (1,2))
        compare=j in (0,1,2,500,len(data)-1) or j%2500==0
        if compare:
            check_direct(B,p,-1)
            samples+=1
        counts,found=z.run(entries[p[:5]],e1,e2,compare)
        records.append([list(p),mass,counts,found])
        if verbose and (j%500==0 or compare or found):
            print("row",j,counts,"passed",z.sent,"of",z.first,"fallback",z.fallback,
                  file=sys.stderr,flush=True)
    print("samples",samples,"compared first-cross",z.compared,"filtered",z.sent,"of",z.first,
          "fallback",z.fallback,flush=True)
    return dict(type="transpose" if trans else "ordinary",coefficients=t.c,
                profiles=sum(len(seq) for seq in opts),orbits=sorted([s,m] for s,m in Counter(
                    mass for p,mass in data).items()),rows=records,primitive=list(T.g),
                centers=sum(len(v) for seq in entries.values() for v in seq.values()),
                lines=COUNT,tests=n,total=[sum(a[2][k] for a in records) for k in range(4)])


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose","transpose","trial"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    out=compute(args.transpose,args.trial,args.verbose)
    if not args.trial:
        dest=ROOT/("shear_negative_transpose.json" if args.transpose else "shear_negative.json")
        if args.generate:
            dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(dest.read_text(),out)
        print("mode",out["type"],"orbits",len(out["rows"]),out["orbits"])
        print("catalogue",out["centers"],out["lines"],out["profiles"])
        print("totals",out["total"])
        if args.tamper:tamper(out)
        print("VERIFIED negative shear with additional first-cross screen")
