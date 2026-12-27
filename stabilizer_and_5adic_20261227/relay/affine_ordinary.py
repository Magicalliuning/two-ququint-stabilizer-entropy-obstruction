#!/usr/bin/env python3
"""Ordinary affine shear, missing positions, exact finite fields.
Default path uses no compiled code. The optional join is compared to
literal rank-one products on sampled slices. No candidate input file.
"""
import argparse
import json
import sys
from ctypes import (CDLL,c_int,c_uint64,c_void_p,POINTER,create_string_buffer,addressof)
from itertools import product
from pathlib import Path
from affine_shear import U,compute as regenerate
from cycle3 import Field,I,check
from local3 import MUL,power
from shear_diag import ft,inv
from pole3 import verify

ROOT=Path(__file__).resolve().parent
F=range(1,243)
PAD=bytes(13)


def pack(x):
    return create_string_buffer(bytes(x))


def moves(p):
    # Family X4 permits an overlap at a two-zero diagonal with X3 after
    # transposition. The certificate counts parameter tuples per family.
    k=p.index(0)
    yield 4,1,bytes(p[k:]+p[:k])
    if p.count(0)==2:
        d=(k-p.index(0,k+1))%5
        q=bytes(p[(k+d*j)%5] for j in I)
        check(q[0]==q[4]==0 and all(q[1:4]),"three positions")
        yield 3,d,q


class Tables:
    def __init__(self,B):
        self.B=B
        self.a=B.add
        self.m=B.mul
        self.neg=B.neg
        self.div=[0]+[B.mul[j].index(1) for j in F]
        self.tm=[bytes(B.trace[v] for v in row) for row in B.mul]
        self.partner=bytearray([255]*256)
        for z in F:
            x=bytes(ft(B.norm[z],k) for k in I)
            if 0 in x:
                continue
            y=bytes(MUL[2][power(x[-k%5],79)] for k in I)
            r=inv(y)
            check(max(r)<3,"partner descent")
            self.partner[z]=B.index[r]
            check(all(MUL[x[k]][ft(r,-k)]==2 for k in I),"partner check")
        self.options=[(i,v) for i,v in enumerate(self.partner) if v!=255]
        check(len(self.options)==160 and all(self.partner[b]==a for a,b in self.options),
              "all shift profiles")
        self.heads=bytearray([255]*65536)
        self.links=bytearray([255]*65536)
        for m in F:
            for a,b in self.options:
                ell=self.a[b][self.neg[self.m[m][a]]]
                self.links[256*m+a]=self.heads[256*m+ell]
                self.heads[256*m+ell]=a

    def factors4(self,p,m,n,c,d):
        mul,inv=self.m,self.div
        return (0,m,n,c,1),(d,mul[p[1]][inv[m]],mul[p[2]][inv[n]],mul[p[3]][inv[c]],p[4])

    def pair(self,x,y,d):
        return (self.B.sum5(self.m[x[j]][y[(j+d)%5]] for j in I),
                self.B.sum5(self.m[y[j]][x[(j+d)%5]] for j in I))

    def local(self,x,y,d):
        z=[self.m[x[j]][y[(j+d)%5]] for j in I]
        w=[self.m[y[j]][x[(j+d)%5]] for j in I]
        for t in (1,4,2,3):
            v=self.tm[z[0]][w[t]]+self.tm[z[1]][w[(1+t)%5]]+self.tm[z[2]][w[(2+t)%5]]
            v+=self.tm[z[3]][w[(3+t)%5]]+self.tm[z[4]][w[(4+t)%5]]
            if v%3:
                return False
        return True

    def complete(self,x,y,d):
        # Physical coordinate in row i is U_i+d*j up to a common shift.
        h=pow(d,-1,5)
        B=self.B
        f=[B.orbits[x[((s-U[i])*h)%5]][i] for i in I for s in I]
        g=[B.orbits[y[((s-U[i])*h)%5]][i] for i in I for s in I]
        for k in (d,2*d%5):
            z=[self.m[f[i*5+s]][g[i*5+(s+k)%5]] for i in I for s in I]
            w=[self.m[g[i*5+s]][f[i*5+(s+k)%5]] for i in I for s in I]
            for e,t in product(I,repeat=2):
                v=B.sum5(self.m[z[i*5+s]][w[((i+e)%5)*5+(s+t)%5]] for i in I for s in I)
                if v!=(2 if e==t==0 else 0):
                    return False
        return True

    def finish(self,p,d,x,y,n,hits):
        if not self.local(x,y,1):
            return
        n[3]+=1
        if not self.local(x,y,2):
            return
        n[4]+=1
        check(all(self.m[u][v]==w for u,v,w in zip(x,y,p)),"diagonal")
        for k in (1,2):
            a,b=self.pair(x,y,k)
            check(self.partner[a]==b,"literal profile")
        if self.complete(x,y,d):
            n[5]+=1
            hits.append([list(x),list(y)])

    def three(self,p,d):
        add,mul,neg,inv=self.a,self.m,self.neg,self.div
        pairs=self.options
        n=[242**2*243**2,242**2*160,0,0,0,0]
        hits=[]
        for m in F:
            a=mul[p[1]][inv[m]]
            q=mul[m][p[3]]
            for b in F:
                g=mul[p[2]][inv[b]]
                u=add[mul[m][g]][mul[b][p[3]]]
                v=add[mul[b][a]][g]
                r=add[neg[u]]
                s=add[neg[v]]
                im=mul[inv[m]]
                mb=mul[b]
                mm=mul[m]
                partner=self.partner
                for f,h in pairs:
                    y4=r[f]
                    y0=im[s[h]]
                    x2=add[add[q][mb[y4]]][y0]
                    z2=add[add[a][mb[y0]]][mm[y4]]
                    if partner[x2]!=z2:
                        continue
                    n[2]+=1
                    self.finish(p,d,(0,m,b,1,0),(y0,a,g,p[3],y4),n,hits)
        return n,hits

    def four(self,p,lo=1,hi=243,literal=False):
        first=0
        data=bytearray()
        add,mul,neg,inv=self.a,self.m,self.neg,self.div
        for m in range(lo,hi):
            base=m*256
            p1=mul[p[1]][inv[m]]
            for n in F:
                p2=mul[p[2]][inv[n]]
                a0=mul[m][p2]
                b0=mul[n][p1]
                q0=add[p1][mul[n][p[4]]]
                r0=add[p2][mul[m][p[4]]]
                for c in F:
                    p3=mul[p[3]][inv[c]]
                    a=add[a0][add[mul[n][p3]][mul[c][p[4]]]]
                    b=add[b0][add[mul[c][p2]][p3]]
                    ell=add[b][neg[mul[m][a]]]
                    j=self.heads[base+ell]
                    while j!=255:
                        first+=1
                        d=add[j][neg[a]]
                        q=add[q0][add[mul[m][p3]][mul[c][d]]]
                        r=add[r0][add[mul[c][p1]][mul[n][d]]]
                        if literal:
                            x,y=self.factors4(p,m,n,c,d)
                            check(self.pair(x,y,1)==(j,self.partner[j]),"first direct")
                            check(self.pair(x,y,2)==(q,r),"second direct")
                        if self.partner[q]==r:
                            data.extend((m,n,c,d))
                        j=self.links[base+j]
        return first,bytes(data)

    def test4(self,p,method,lo=1,hi=243,compare=False):
        first,data=method(p,lo,hi)
        if compare:
            check((first,data)==self.four(p,lo,hi,False),"full portable slice")
        n=[(hi-lo)*242**2*243,first,len(data)//4,0,0,0]
        hits=[]
        for i in range(0,len(data),4):
            x,y=self.factors4(p,*data[i:i+4])
            self.finish(p,1,x,y,n,hits)
        return n,hits


class Native:
    def __init__(self,T):
        self.T=T
        lib=CDLL(str(ROOT/"affine_join.so"))
        self.loop=lib.affine_join
        self.loop.argtypes=[POINTER(c_uint64)]
        self.loop.restype=c_int
        self.args=[pack(b"".join(row+PAD for row in tab)) for tab in (T.a,T.m)]
        self.args.extend(pack(d) for d in (T.partner,T.heads,T.links))
        self.out=create_string_buffer(4*262144)
        self.last=None
        self.samples=0
        self.splits=0

    def planes(self,p):
        T=self.T
        add,mul,neg,inv=T.a,T.m,T.neg,T.div
        z=bytes(28)
        uv=bytearray(512)
        base=bytearray(1024)
        qr=bytearray(512)
        pa=[0]+[mul[p[1]][inv[j]] for j in F]
        pb=[0]+[mul[p[2]][inv[j]] for j in F]
        pc=[0]+[mul[p[3]][inv[j]] for j in F]
        pd=mul[p[4]]
        # For UV, the row is n and column c. For BASE: m,n. For QR: m,c.
        for i in F:
            uv.extend((0,0))
            base.extend((0,0,0,0))
            qr.extend((0,0))
            a,b=pa[i],pb[i]
            mi=mul[i]
            q=mul[a]
            v=mul[b]
            for j in F:
                u1=add[mi[pc[j]]][pd[j]]
                v1=add[v[j]][pc[j]]
                uv.extend((neg[u1],v1))
                u0=mi[pb[j]]
                v0=q[j]
                ell=add[v0][neg[mi[u0]]]
                base.extend((neg[u0],ell,add[a][pd[j]],add[pb[j]][pd[i]]))
                qr.extend((mi[pc[j]],q[j]))
            uv.extend(z[:26])
            qr.extend(z[:26])
            base.extend(bytes(52))
        check(len(uv)==len(qr)==243*512 and len(base)==243*1024,"padded arrays")
        self.layers=[pack(x) for x in (uv,base,qr)]
        self.last=p

    def run(self,p,lo=1,hi=243):
        check(1<=lo<hi<=243,"slope bounds")
        if p!=self.last:
            self.planes(p)
        count=(c_uint64*2)()
        args=(c_uint64*12)(*(addressof(z) for z in self.args+self.layers),
                          addressof(self.out),addressof(count),lo,hi)
        if self.loop(args):
            self.splits+=1
            if hi-lo==1:
                return self.T.four(p,lo,hi)
            mid=(lo+hi)//2
            n,a=self.run(p,lo,mid)
            k,b=self.run(p,mid,hi)
            return n+k,a+b
        check(count[1]<=262144,"record capacity")
        return count[0],self.out.raw[:count[1]*4]

    def sample(self,p,m,literal=False):
        a=self.run(p,m,m+1)
        b=self.T.four(p,m,m+1,literal)
        check(a==b,"portable/native slope")
        self.samples+=1
        return a[0],len(a[1])//4


def compute(fast,trial,verbose):
    T=Tables(Field())
    N=Native(T) if fast else None
    if trial:
        for j,p in enumerate((bytes((0,1,2,3,4)),bytes((0,200,0,17,49)),bytes((0,1,0,0,1)))):
            m=(1,80,242)[j]
            if N:
                print("slope",m,N.sample(p,m,True),flush=True)
            else:
                n,b=T.four(p,m,m+1,True)
                print("slope",m,n,len(b)//4,flush=True)
            if N:
                n,b=N.run(p)
                print("all slopes",j,n,len(b)//4,flush=True)
        return
    tables=regenerate()
    rows=[]
    for idx,p in enumerate([p for p in tables["rows"] if 0 in p]):
        classes=[]
        for k,d,q in moves(p):
            if k==3:
                n,h=T.three(q,d)
            else:
                if N and (idx%19==0 or p.count(0)==2):
                    N.sample(q,(101*idx)%242+1,idx==0)
                n,h=T.test4(q,N.run if N else T.four)
            classes.append([k,d,n,h])
        rows.append([p,classes])
        if verbose and (idx%5==0 or len(classes)==2 or any(c[3] for c in classes)):
            print("row",idx,[c[2] for c in classes],file=sys.stderr,flush=True)
    if N:print("matched 242^2 slices",N.samples,"splits",N.splits,flush=True)
    counts=[]
    for k in (3,4):
        f=[n for p,classes in rows for t,d,n,h in classes if t==k]
        check(len(f)==(7 if k==3 else 484),"family coverage")
        counts.append([k,len(f),[sum(r[i] for r in f) for i in range(6)]])
    return dict(normal=list(T.B.e),profiles=len(T.options),rows=rows,counts=counts)


def tamper(c):
    raw=json.dumps(c)
    for name in ("duplicate","float","nan","bool","profiles","family","record","hit","sum","omit"):
        a=json.loads(raw)
        if name=="duplicate":bad='{"rows":[],'+raw[1:]
        elif name in ("float","nan","bool"):
            bad=raw.replace('"profiles": 160','"profiles": '+{"float":"160.0","nan":"NaN","bool":"true"}[name])
        else:
            if name=="profiles":a["profiles"]+=1
            if name=="family":a["rows"][0][1][0][0]^=1
            if name=="record":a["rows"][2][1][0][2][3]+=1
            if name=="hit":a["rows"][5][1][0][3].append([0,0])
            if name=="sum":a["counts"][1][2][2]^=1
            if name=="omit":a["rows"].pop()
            bad=json.dumps(a)
        check(bad!=raw,"negative control")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",name,err)
        else:raise RuntimeError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for key in ("generate","tamper","verbose","trial","fast"):
        cli.add_argument("--"+key,action="store_true")
    args=cli.parse_args()
    out=compute(args.fast,args.trial,args.verbose)
    if not args.trial:
        dest=ROOT/"affine_ordinary.json"
        if args.generate:
            dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(dest.read_text(),out)
        print("all",len(out["rows"]),"profiles",out["profiles"],"totals",out["counts"])
        if args.tamper:tamper(out)
        print("VERIFIED ordinary affine shear with missing parabola")
