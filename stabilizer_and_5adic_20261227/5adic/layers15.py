from math import comb
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,Counter
from flint import nmod_mpoly_ctx
import sys
def cases(e):
    return sorted({F(k,d-1) for d in range(2,9) for k in range(d,(e*(d-1)+1)//2)},reverse=True)
def setup(e,r,N=None,lead='odd',lower=(0,1,1,1,1)):
    S,D=r.numerator,r.denominator
    if N==None:N=2*S
    triples=[];vals={};layers=defaultdict(list)
    for h,a,b in product(range(N+1),range(5),range(5)):
        u=h-(a+b-1)*S
        if u%D:continue
        w=u//D
        if lead=='odd':
            if (a,b)==(1,0):
                if h==0:
                    vals[(h,a,b)]=1;layers[h].append((a,b,-1))
                continue
            if 2*w+(a+b-1)*e<=0:continue
        if lead=='const':
            if (a,b)==(0,0):
                if h==0:
                    vals[(h,a,b)]=1;layers[h].append((a,b,-1))
                continue
        triples.append((h,a,b));layers[h].append((a,b,(-1)**((w+a+b)%2)))
    names=tuple('w%d_%d%d'%key for key in triples)
    ctx=nmod_mpoly_ctx.get(names,5)
    gens=ctx.gens();roots=[]
    vals.update(zip(triples,gens))
    def scal(v):return ctx.constant(v) if isinstance(v,int) else v
    vals={key:scal(v) for key,v in vals.items()}
    for (h,a,b),v in vals.items():
        if h==0 and not v.is_constant():roots.append(v)
    def shift(i,j,s):return sum((-1)**(s-q)*comb(i,q)*comb(j,s-q) for q in range(s+1))%5
    def build(h):
        forms=defaultdict(lambda:ctx.constant(0))
        for g in range(h+1):
            for i,j,si in layers[g]:
                v=vals[g,i,j]
                if not v:continue
                for a,b,sj in layers[h-g]:
                    w=vals[h-g,a,b]
                    if not w:continue
                    mult=(-sj)*v*w
                    for p in range(max(0,a+i-4),min(4,a+i)+1):
                        t=shift(i,a,p)
                        if not t:continue
                        for q in range(max(0,b+j-4),min(4-p,b+j)+1):
                            f=t*shift(j,b,q)%5
                            if not f:continue
                            forms[p,q,i+a-p,j+b-q]+=mult*f
        return forms
    def equations(h,forms,lo=lower):
        rel=[]
        for (i,j,a,b),val in forms.items():
            if not val:continue
            m=i+j;l=a+b
            L=(2-l)*S+(e*D-S)*m+h
            if L<lo[m]*D or (m==0 and L==0 and l<2):
                rel.append((val,(h,i,j,a,b)))
        return rel
    return ctx,vals,build,equations,roots,N
class Reduce:
    def __init__(self,ctx,vals):
        self.ctx=ctx;self.vals=vals
        self.gens=list(ctx.gens())
        self.tags=list(ctx.names())
        self.left=[];self.hist=[];self.rad=[];self.units=[]
    def pivot(self,expr):
        genmax=self.ctx.nvars()
        possible=[]
        for tup,p in expr.terms():
            if sum(tup)==1:
                i=tup.index(1)
                if expr.derivative(i).is_constant() and expr.degrees()[i]==1:
                    possible.append((i,int(p)))
        return max(possible,default=None)
    def use(self,f):
        return f.compose(*self.gens)
    def eliminate(self,i,v):
        x=self.gens[i]
        assert v.degrees()[i]<=0 and x==self.ctx.gen(i)
        self.hist.append((self.tags[i],v))
        self.gens[i]=v
        for k,g in enumerate(self.gens):
            if g.degrees()[i]>0:self.gens[k]=self.use(g)
        for key,f in self.vals.items():
            if f.degrees()[i]>0:self.vals[key]=self.use(f)
    def run(self,eq):
        left=self.left+eq;self.left=[]
        while 1:
            rows=[];cands=[]
            for f,key in left:
                if f:
                    f=self.use(f)
                    if not f:continue
                    for i in self.units:
                        while f and min(m[i] for m in f.monoms())>0:f=f//self.ctx.gen(i)
                    if f.is_constant():raise ValueError(('infeasible',key))
                    pivot=self.pivot(f)
                    if pivot:cands.append((pivot[0],-len(f),len(rows),pivot[1]))
                    rows.append((f,key))
            if not cands:
                ps=[]
                for f,key in rows:
                    if len(f)==1:
                        t=f.monoms()[0]
                        if sum(v>0 for v in t)==1:ps.append((next(i for i,v in enumerate(t) if v),key))
                if ps:
                    i,key=max(ps);self.rad.append((self.tags[i],key))
                    self.eliminate(i,self.ctx.constant(0))
                    left=rows;continue
                break
            i,_,m,k=max(cands)
            f,key=rows.pop(m)
            self.eliminate(i,self.gens[i]-pow(k,-1,5)*f)
            left=rows
        self.left=rows
def compute(e,r,pr=True,lo=(0,1,1,1,1),N=None,lead='odd',units=(),zeros=()):
    ctx,vals,build,equations,roots,N=setup(e,r,N,lead,lo)
    B=Reduce(ctx,vals)
    B.units=[B.tags.index(x) for x in units]
    for z in zeros:B.eliminate(B.tags.index(z),ctx.constant(0))
    for h in range(N+1):
        forms=build(h)
        B.run(equations(h,forms))
        if pr and (B.hist or B.left):
            print('layer',h,'vars',len(B.tags),'piv',len(B.hist),'left',len(B.left),'max',max((len(x) for x,u in B.left),default=0),flush=True)
    top=build(2*r.numerator).get((0,0,0,4),ctx.constant(0))
    left={str(f):key for f,key in B.left}
    if pr:
        print('rad',B.rad)
        print('normal',[(k,str(f)) for k,f in vals.items() if k[0]==0 and f])
        print('y4',top)
        for t,key in list(left.items())[:18]:print(key,t[:220])
    print('final',e,r,'remaining',len(left),'y4 terms',len(top),'head',[(k[1:],str(f)[:20]) for k,f in vals.items() if k[0]==0 and f and not f.is_constant() and len(f)==1 and f.total_degree()==1],flush=True)
    return B,top,roots,build
if __name__=='__main__':
    e=int(sys.argv[1])
    for r in sys.argv[2:] or map(str,cases(e)):compute(e,F(r),bool(sys.argv[2:]))
