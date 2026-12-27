#!/usr/bin/env python3
"""Fixed-point-free affine shear at three, full diagonal support.

Dual parametrization by one horizontal step, not the five diagonal entries.
The portable path uses integer lanes. --fast uses the local AVX2 loop
built from affine_full.s. Input certificates are never used as tables.
"""
from array import array
from collections import Counter
from ctypes import CDLL,POINTER,c_int,c_uint64,addressof,create_string_buffer
from itertools import product
from pathlib import Path
from struct import unpack_from
import argparse
import json
import sys
from affine_missing import Ext,ZERO,ONE
from affine_ordinary import Tables as Ordinary
from affine_shear import U,compute as diagonals
from cycle3 import Field,check,I
from cycle_reflection import primitive
from cycle_finalists import add,emit,times,power20,TWO
from local3 import MUL,ADD,NEG,ROOTS,ETA,power
from shear_diag import BETA,ft,field_columns,inv
from pole3 import verify

ROOT=Path(__file__).resolve().parent
N=59048
HALF=N//2
HCONST=0x9e3779b97f4a7c15
RADIX=1<<21
S=range(243)
D=range(1,243)


def pack(a):
    return create_string_buffer(bytes(a))


def theta_orbits(B):
    # r ranges over the norm-one group. eta*r has norm 2 and
    # its L-basis coordinates come from the independently checked conic.
    cols=set(field_columns(B))
    seen=set()
    out=[]
    for q in sorted(cols):
        if q in seen:
            continue
        orbit={bytes(ROOTS[(b+i*a)%5][x] for i,x in enumerate(q)) for a,b in product(I,repeat=2)}
        check(orbit<=cols and not (orbit&seen),"projective line orbit")
        seen.update(orbit)
        out.append((q,len(orbit)))
    check(len(seen)==sum(n for q,n in out)==59050,"projective mass")
    return out


def build_keys(B,rows):
    bykey={}
    for raw in rows:
        if 0 in raw:
            continue
        for i in I:
            v=bytes(B.orbits[x][i] for x in raw)
            for l in I:
                p=v[l:]+v[:l]
                key=int.from_bytes(bytes(B.mul[x][p[(j+1)%5]] for j,x in enumerate(p)),"big")
                check(key and key not in bykey,"diagonal product code")
                bykey[key]=p
    check(len(bykey)==23136*25,"all nonzero diagonals")
    return bykey


def physcorr(T,x,y,step):
    # In physical coordinates, check all 25 Fourier pairings by
    # inverse Fourier transform. Both factors may take values in E10.
    B=T.B
    v=[[a*5+b for a,b in product(I,repeat=2)]][0]
    shifts=[[((a+i)%5)*5+(b+j)%5 for a,b in product(I,repeat=2)] for i,j in product(I,repeat=2)]
    f=[T.prod(x[l],y[shifts[step][l]]) for l in v]
    g=[T.prod(y[l],x[shifts[step][l]]) for l in v]
    for t,shift in enumerate(shifts):
        c=T.sum(T.prod(f[l],g[shift[l]]) for l in v)
        if c!=((2,0) if not t else ZERO):
            return False
    return True


class Data:
    def __init__(self,trans):
        B=self.B=Field()
        T=self.T=Ext(B)
        self.trans=trans
        g=self.g=primitive(B)
        v=ONE
        self.exps=[]
        for _ in range(N):
            self.exps.append(v)
            v=T.prod(v,g)
        self.log={v:i for i,v in enumerate(self.exps)}
        check(v==ONE and len(self.log)==N and self.exps[HALF]==(2,0),"primitive")
        check(set(self.exps[::244])=={(x,0) for x in D},"D exponents")
        self.logd={x:self.log[x,0]//244 for x in D}
        self.sep={ADD[a][MUL[BETA][b]]:(a,b) for a,b in product(B.ext_inv,repeat=2)}
        check(len(self.sep)==81,"E20 splitting")
        self.q=[]
        for u in range(81):
            a=inv((0,u,power(u,27),power(u,3),power(u,9)))
            check(max(a)<3 and ft(a,1)==u and ft(a,0)==0,"zero-mean expansion")
            self.q.append(a)
        if trans:
            self.options=tuple(sorted(T.options))
        else:
            self.options=tuple(Ordinary(B).options)
        self.width=len(self.options)
        check(self.width==(320 if trans else 160),"profiles")
        self.pr=61 if trans else 121
        self.pow2=4 if trans else 2
        self.divisor=self.pr*self.pow2
        self.hi=4 if trans else 9
        self.oddinv=pow(self.pr,-1,65536)
        # Integer-lane divisibility works even for the log sentinel 0.
        for x in range(1216 if trans else 2411):
            y=x*self.oddinv%65536
            check((y<=(self.hi*self.pow2) and y%self.pow2==0)==(x%self.divisor==0),
                  "lane equivalence")
        self.orbits=theta_orbits(B)
        self.eta=(0,1)
        self.basis=(2,1)

    def theta(self,col):
        B,T=self.B,self.T
        # r=(eta*r)/eta, lifted to X+beta Y over E10.
        u=bytes(MUL[NEG[ETA]][a] for a in col)
        rows=[self.sep[ft(u,-i)] for i in I]
        x,y=[B.to9(bytes(v[j] for v in rows)) for j in (0,1)]
        check(T.plus(T.prod(x,x),T.scale(2,T.prod(self.basis,T.prod(y,y))))==ONE,"norm one")
        t=(T.plus(ONE,x),y) if (x,y)!=((2,0),ZERO) else (ZERO,ONE)
        a,b=t
        n=T.plus(T.prod(a,a),T.scale(2,T.prod(self.basis,T.prod(b,b))))
        coeff=T.scale(2,T.inverse(n))
        # Verify theta/bar(theta)=r and inverse coefficient.
        check(T.plus(T.prod(x,a),T.scale(2,T.prod(self.basis,T.prod(y,b))))==a
              and T.plus(T.prod(y,a),T.scale(2,T.prod(x,b)))==b,"theta lift")
        return t,self.log[coeff]

    def project(self,theta,t):
        # Unique zero-sum D-row with transverse parabola coefficient theta*t.
        B=self.B
        x=B.norm9(B.product9(theta[0],t))
        y=B.norm9(B.product9(theta[1],t))
        v=bytes(ADD[a][MUL[BETA][b]] for a,b in zip(x,y))
        z=[]
        for j in I:
            m=0
            for l in I:
                m=ADD[m][ROOTS[-U[(j-l)%5]%5][v[l]]]
            z.append(self.q[MUL[2][m]])
        return bytes(B.index[bytes(u[j] for u in z)] for j in I)

    def linear(self,theta):
        add=self.B.add
        out=[]
        for mode in (0,1):
            v=[bytes(5)]
            for j in I:
                h=self.project(theta,(0,3**j) if mode else (3**j,0))
                y=[bytes(add[a][b] for a,b in zip(x,h)) for x in v]
                z=[bytes(add[a][b] for a,b in zip(x,h)) for x in y]
                v+=y+z
            check(len(v)==243,"basis expansion")
            out.append(v)
        return out

    def offsets(self,tab,k,e):
        T=self.T
        a,b=self.exps[e],self.exps[(k-e)%N]
        if self.trans:
            a,b=T.scale(2,T.plus(a,b)),T.prod(self.eta,T.plus(a,T.scale(2,b)))
        def at(t):
            return bytes(self.B.add[x][y] for x,y in zip(tab[0][t[0]],tab[1][t[1]]))
        return at(a),at(b)

    def rows(self,offsets,index):
        T=self.T
        A,B=self.options[index]
        a,b=self.B.neg[A],self.B.neg[B]  # 1/5 = -1 in characteristic three.
        x,y=offsets
        if self.trans:
            z=[T.plus((r,s),(a,b)) for r,s in zip(x,y)]
            return z,[T.star(v) for v in z]
        return ([(self.B.add[v][a],0) for v in x],[(self.B.add[v][b],0) for v in y])

    def direct(self,z):
        # Literal 25-point sum. No theta columns or inverse DFT.
        s=bytes(5)
        for j,a in enumerate(self.T.grid(z)):
            s=add(s,bytes(ROOTS[j%5][v] for v in emit(a)))
        return s

    def control(self,theta,tab,k,e,j):
        T=self.T
        off=self.offsets(tab,k,e)
        z,w=self.rows(off,j)
        h,l=self.direct(z),self.direct(w)
        x=self.exps[e]
        a=emit(T.prod(theta[0],x))
        b=emit(T.prod(theta[1],x))
        want=add(a,bytes(MUL[BETA][v] for v in b))
        check(h==want and times(h,power20(l,3**10))==TWO,"physical horizontal step")
        if self.trans:
            check(T.sum(z)==self.options[j] and T.sum(w)==T.star(self.options[j]),"sum t")
        else:
            check((T.sum(z)[0],T.sum(w)[0])==self.options[j],"sum o")
        for t in I:
            a,b=bytes(5),bytes(5)
            for s in I:
                a=add(a,bytes(ROOTS[s*t%5][v] for v in emit(self.B.tau(T.sum(z),s))))
                b=add(b,bytes(ROOTS[-s*t%5][v] for v in emit(self.B.tau(T.sum(w),s))))
            check(times(a,b)==TWO,"literal k=0 profile")

    def literal(self,tab,k,n,keys=None):
        T=self.T
        valid=0
        found=[]
        for e in range(n):
            off=self.offsets(tab,k,e)
            for j in range(self.width):
                z,w=self.rows(off,j)
                if ZERO in z or ZERO in w:
                    continue
                a=b=ONE
                for x,y in zip(z,w):
                    a=T.prod(a,x)
                    b=T.prod(b,y)
                if a!=b:
                    continue
                valid+=1
                key=int.from_bytes(bytes(T.prod(x,y)[0] for x,y in zip(z,w)),"big")
                if keys is None or key in keys:
                    found.append((e,j,key))
        return valid,found

    def finish(self,tab,k,found,keys):
        T=self.T
        passed=[0,0,0]
        out=[]
        for e,j,key in found:
            p=keys[key]
            z,w=self.rows(self.offsets(tab,k,e),j)
            check([T.prod(u,v) for u,v in zip(z,w)]==[
                (self.B.mul[p[i]][p[(i+1)%5]],0) for i in I],"product vector")
            q=r=ONE
            for i in I:
                q=T.prod(q,z[i])
                r=T.prod(r,w[i])
            check(q==r and q!=ZERO,"cycle condition")
            target=ONE
            for t in p:
                target=T.prod(target,(t,0))
            sign=1
            if q!=target:
                check(T.scale(2,q)==target,"sign")
                sign=2
                z=[T.scale(2,v) for v in z]
                w=[T.scale(2,v) for v in w]
            x=[T.circles[p[0]][0] if self.trans else ONE]
            for i in I:
                x.append(T.scale(p[(i+1)%5],T.prod(x[-1],T.inverse(z[i]))))
            check(x.pop()==x[0],"closed factor cycle")
            y=[T.scale(p[i],T.inverse(x[i])) for i in I]
            check(all(T.prod(x[i],y[(i+1)%5])==z[i] and
                      T.prod(y[i],x[(i+1)%5])==w[i] for i in I),"rank one")
            if self.trans:
                check(y==[T.star(v) for v in x],"transposed lift")
            f,g=T.grid(x),T.grid(y)
            check(physcorr(T,f,g,1),"first step all correlations")
            passed[0]+=1
            second=physcorr(T,f,g,2)
            if second:passed[1]+=1
            final=second and all(physcorr(T,f,g,d) for d in range(5,25))
            if final:passed[2]+=1
            out.append([e,j,key,sign,list(p),[list(v) for v in x],[list(v) for v in y],
                        int(second),int(final)])
        return passed,out


def row_tables(data):
    # Each data row consists of a vector of residue logs and a vector
    # of the corresponding field values. A zero has log sentinel 0,
    # and is independently rejected by the value test after filtering.
    B,T=data.B,data.T
    size=data.width
    logs=bytearray((65536 if data.trans else 512)*size)
    vals=bytearray(len(logs))
    if data.trans:
        ltab=[bytes((data.log.get((x,y),0)%244) for y in S) for x in S]
        ntab=[bytes(T.norm((x,y)) for y in S) for x in S]
        args=tuple(zip(*data.options))
        ua=[bytes(B.add[i][B.neg[x]] for x in args[0]) for i in S]
        va=[bytes(B.add[i][B.neg[x]] for x in args[1]) for i in S]
        for i,u in enumerate(ua):
            for j,v in enumerate(va):
                h=(256*i+j)*size
                logs[h:h+size]=bytes(ltab[a][b] for a,b in zip(u,v))
                vals[h:h+size]=bytes(ntab[a][b] for a,b in zip(u,v))
    else:
        for j,args in enumerate(zip(*data.options)):
            for i in S:
                h=(256*j+i)*size
                v=bytes(B.add[i][B.neg[z]] for z in args)
                vals[h:h+size]=v
                logs[h:h+size]=bytes(((-1 if j else 1)*data.logd.get(z,0))%242 for z in v)
    return logs,vals


class Packed:
    # Portable verifier: no shared library. 32-bit integer lanes keep
    # products by the modular inverse separate even before masking.
    def __init__(self,data):
        self.data=data
        logs,self.vals=row_tables(data)
        n=data.width
        self.logs=[]
        for i in range(0,len(logs),n):
            v=bytearray(4*n)
            v[::4]=logs[i:i+n]
            self.logs.append(int.from_bytes(v,"little"))
        self.one=((1<<(32*n))-1)//((1<<32)-1)
        self.top=self.one<<16
        self.mask=self.one*65535
        self.bound=self.one*(data.pow2*data.hi+1)
        check(2410*data.oddinv<1<<32,"no carry")

    def run(self,tab,k,n,keys):
        data=self.data
        width=data.width
        hits=[]
        total=0
        for e in range(n):
            x,y=data.offsets(tab,k,e)
            if data.trans:
                inds=[256*u+v for u,v in zip(x,y)]
            else:
                inds=list(x)+[256*v0+v for v0,v in zip((1,)*5,y)]
            s=sum(self.logs[v] for v in inds)
            z=(s*data.oddinv)&self.mask
            low=z&self.one
            if data.trans:
                low|=(z>>1)&self.one
            passed=self.top&~(((z|self.top)-self.bound)|(low<<16))
            while passed:
                b=passed&-passed
                j=(b.bit_length()-1)//32
                passed-=b
                v=[self.vals[t*width+j] for t in inds]
                if 0 in v:
                    continue
                total+=1
                if not data.trans:
                    v=[data.B.mul[a][b] for a,b in zip(v[:5],v[5:])]
                key=int.from_bytes(bytes(v),"big")
                if key in keys:
                    hits.append((e,j,key))
        return total,hits


class Fast:
    def __init__(self,data):
        check(sys.byteorder=="little" and array("Q").itemsize==8,"x86-64 host")
        self.data=data
        lib=CDLL(str(ROOT/"affine_full.so"))
        self.f=lib.transpose_full if data.trans else lib.ordinary_full
        self.f.argtypes=[POINTER(c_uint64)]
        self.f.restype=c_int
        self.add,self.mul=[pack(b"".join(r+bytes(13) for r in table))
                           for table in (data.B.add,data.B.mul)]
        self.neg=pack(data.B.neg)
        self.exps=pack(bytes(a for z in data.exps for a in z)*2)
        logs,vals=row_tables(data)
        self.log=pack(logs)
        self.vals=pack(vals)
        self.out=create_string_buffer(65536*16)
        self.keys=None

    def setup(self,keys):
        check(len(keys)<RADIX//2,"dictionary occupancy")
        rows=array("Q",[0])*RADIX
        for k in keys:
            check(0<k<(1<<40),"key")
            pos=(k*HCONST%(1<<64))>>43
            while rows[pos]:
                pos=(pos+1)%RADIX
            rows[pos]=k
        self.ht=pack(rows.tobytes())
        self.keys=keys

    def run(self,tab,k,n,keys):
        if keys is not self.keys:
            self.setup(keys)
        check(0<n<=HALF and 0<=k<N,"native bounds")
        factors=pack(b"".join(b"".join(x+bytes(3) for x in v)+bytes(13*8) for v in tab))
        counts=(c_uint64*2)()
        v=(self.add,self.exps,factors,self.log,self.vals,self.mul,self.ht,self.out,counts)
        args=(c_uint64*14)(*(addressof(x) for x in v),k,n,addressof(self.neg),
                           self.data.oddinv,self.data.hi)
        if self.f(args):
            return self.data.literal(tab,k,n,keys)
        check(counts[1]<=65536,"record bound")
        return counts[0],[unpack_from("<IIQ",self.out,j*16) for j in range(counts[1])]


def compute(trans,fast,trial,verbose):
    d=Data(trans)
    print("projective orbits",len(d.orbits),sorted(Counter(n for q,n in d.orbits).items()),flush=True)
    search=(Fast if fast else Packed)(d)
    print("mode",("transpose" if trans else "ordinary"),"width",d.width,"generator",d.g,flush=True)
    for j in (0,7,345,len(d.orbits)-1):
        q,m=d.orbits[j]
        theta,k=d.theta(q)
        tab=d.linear(theta)
        for e in (0,1,150,HALF-1):
            d.control(theta,tab,k,e,(e+j)%d.width)
        v,hits=d.literal(tab,k,31)
        keys={key for e,i,key in hits}
        check(search.run(tab,k,31,keys)==(v,hits),"literal positive control")
        check(search.run(tab,k,31,set())==(v,[]),"empty dictionary")
        print("control",j,v,len(keys),flush=True)
    if trial:
        for j in (1,2,10,20):
            theta,k=d.theta(d.orbits[j][0])
            print("sample",j,search.run(d.linear(theta),k,HALF,set())[0],flush=True)
        return
    keys=build_keys(d.B,diagonals()["rows"])
    out=[]
    for j,(q,mass) in enumerate(d.orbits):
        theta,k=d.theta(q)
        tab=d.linear(theta)
        if j%73==0:
            d.control(theta,tab,k,HALF-1,j%d.width)
        n,hits=search.run(tab,k,HALF,keys)
        passed,found=d.finish(tab,k,hits,keys)
        check(passed[0]==len(hits),"all matches")
        obs=[HALF*d.width,n]+passed
        out.append([list(q),mass,k,obs,found])
        if verbose and (j%50==0 or found):
            print("orbit",j,obs,file=sys.stderr,flush=True)
    return dict(type="transpose" if trans else "ordinary",generator=list(d.g),width=d.width,
                diagonal=len(keys),normal=list(d.B.e),rows=out,
                counts=[sum(n[i] for q,m,k,n,h in out) for i in I],
                weighted=[sum(2*m*n[i] for q,m,k,n,h in out) for i in I])


def tamper(c):
    raw=json.dumps(c)
    for name in ("duplicate","nan","decimal","boolean","type","orbit","weight","theta","count","hit","drop"):
        q=json.loads(raw)
        if name=="duplicate":bad='{"rows":[],'+raw[1:]
        elif name in ("nan","decimal","boolean"):
            v=str(c["width"])
            bad=raw.replace('"width": '+v,'"width": '+{"nan":"NaN","decimal":v+".0","boolean":"true"}[name],1)
        else:
            if name=="type":q["type"]="wrong"
            if name=="orbit":q["rows"][0][0][0]^=1
            if name=="weight":q["rows"][0][1]+=1
            if name=="theta":q["rows"][7][2]+=1
            if name=="count":q["counts"][2]+=1
            if name=="hit":q["rows"][10][4].append([1,2])
            if name=="drop":q["rows"].pop()
            bad=json.dumps(q)
        check(raw!=bad,"mutation")
        try:verify(bad,c)
        except ValueError as err:print("REJECT",name,err)
        else:raise RuntimeError(name)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    for arg in ("fast","generate","transpose","tamper","trial","verbose"):
        cli.add_argument("--"+arg,action="store_true")
    args=cli.parse_args()
    out=compute(args.transpose,args.fast,args.trial,args.verbose)
    if not args.trial:
        dest=ROOT/("affine_full_transpose.json" if args.transpose else "affine_full.json")
        if args.generate:
            dest.write_text(json.dumps(out,separators=(",",":"))+"\n")
        verify(dest.read_text(),out)
        print("tested",out["counts"],"with multiplicities",out["weighted"])
        if args.tamper:tamper(out)
        print("VERIFIED full-support affine shear")
