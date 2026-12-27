if not __debug__: raise RuntimeError('run without -O')
"""Exact pole tests, char 5, over arbitrary residue extensions (ODD5.md).
Only <worker-node>. Saturating a variable below always means assuming it nonzero.
"""
from math import comb
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from flint import nmod_mpoly_ctx
import argparse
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
        if lead=='odd' or lead.startswith('late'):
            if (a,b)==(1,0):
                if h==0:
                    vals[(h,a,b)]=1;layers[h].append((a,b,-1))
                continue
            if (a,b)==(0,0) and lead.startswith('late'):
                if w<int(lead[4:]):continue
            elif 2*w+(a+b-1)*e<=0:continue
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
                        assert self.gens[i]==self.ctx.gen(i)
                        while f and min(m[i] for m in f.monoms())>0:
                            g=f//self.ctx.gen(i)
                            assert g*self.ctx.gen(i)==f
                            f=g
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
                    assert any(len(p)==1 and p.monoms()[0][i]>0 and sum(v>0 for v in p.monoms()[0])==1 for p,_ in rows)
                    self.eliminate(i,self.ctx.constant(0))
                    left=rows;continue
                break
            i,_,m,k=max(cands)
            f,key=rows.pop(m)
            x=self.gens[i]
            assert f.derivative(i)==self.ctx.constant(k) and f.degrees()[i]==1
            self.eliminate(i,x-pow(k,-1,5)*f)
            assert not self.use(f)
            left=rows
        self.left=rows

def run(e,r,lo,N=None,units=(),zeros=(),lead='odd'):
    ctx,vals,build,equations,roots,N=setup(e,r,N,lead=lead,lower=lo)
    B=Reduce(ctx,vals)
    B.units=[B.tags.index(x) for x in units]
    for z in zeros:B.eliminate(B.tags.index(z),ctx.constant(0))
    count=0
    for h in range(N+1):
        rows=equations(h,build(h))
        B.run(rows)
        count+=len(rows)
    assert all(B.gens[j]==ctx.gen(j) for j in B.units)
    B.count=count
    return B,build
def top(B):
    return {k[1:]:v for k,v in B.vals.items() if not k[0] and v}

def first(e,r,lo,expect):
    B,build=run(e,r,lo,0)
    C=B.ctx
    goal={(1,0):C.constant(1)}
    for ij in expect:
        goal[ij]=C.gen(B.tags.index('w0_%d%d'%ij))
    if (2,0) in goal:
        a=goal[2,0]
        goal[3,0]=3*a**2
        goal[4,0]=a**3
    assert top(B)==goal and not B.left,(r,top(B),goal,B.left[:2])
    return B,build
def endcase(e,r,lo,unit,zeros=(),tamper=False):
    B,build=run(e,r,lo,units=['w0_'+unit],zeros=['w0_'+z for z in zeros])
    forms=build(2*r.numerator)
    T=forms.get((0,0,0,4),B.ctx.constant(0))
    assert not T,(e,r,T)
    print('PASS forced [Y^4] = 0',e,r,'unit',unit,'equations',B.count,
          'pivots',len(B.hist),'radicals',B.rad,'unused',len(B.left),flush=True)
    if tamper:
        # The vanishing is not an automatic consequence of the weight and symmetry.
        ctx,v,b,eq,roots,N=setup(e,r,lower=lo)
        assert b(N)[0,0,0,4]
        assert forms[0,0,4,0]
        print('REJECT omitting the equations or replacing the transverse moment by X^4')
def sign15(tamper):
    import check_flow as flow
    for b,d in [((1,-1,-1),59),((1,1,-1),47)]:
        neg=tuple(i for i,(x,y) in enumerate(flow.V) if (1-x**4+x*x*b[min(y,5-y)])%5==4)
        assert len(neg)==5
        print('rank-15 sign type',b,neg)
        flow.derive(neg,d,tamper)
    print('PASS degree-seven sign test, both rank-15 tables')
def cancel(tamper):
    C=nmod_mpoly_ctx.get(('f','d','E','M','U'),5)
    f,d,E,M,U=C.gens()
    # B1=(f E-M^2/2)/d, B0=(f U-B1*M)/d.
    B=f*E-3*M**2
    A=d*f*U-B*M
    lhs=2*A*M+B**2+d**4
    rhs=2*d*f*U*M+f**2*E**2-3*f*E*M**2+d**4
    assert lhs==rhs
    # Subtract the degree-six parts after division by f and M^2 = 2fE mod degree 4.
    assert E**2-3*E*(2*E)+d**4==d**4
    print('PASS odd layer and quadratic real layer cancellation in characteristic 5')
    if tamper:
        assert (2*A*M+B**2-d**4)!=rhs
        print('REJECT dropping the positive m^6 fold')
def odd5(tamper):
    weak=(0,1,1,1,1)
    strong=(0,3,3,3,4)
    rows=cases(5)
    assert len(rows)==26
    assert set(rows)=={F(j,d) for d in range(1,8) for j in range(1,18) if 2*d<2*j<5*d}
    survivors={F('7/3'):[(4,0)],F(2):[(2,0),(4,1)],F('5/3'):[(4,0)],
               F('3/2'):[(4,1)],F('7/5'):[(4,2)]}
    for r in rows:
        lo=weak if r>=2 else strong
        B,build=first(5,r,lo,survivors.get(r,[]))
        if r==2:
            H=build(0)
            # At R=2, H3 has no position degree six. The transverse H2,H4
            # have zero position degrees 4,6 respectively. Mixed H2 detects b.
            assert all(not v for (i,j,x,y),v in H.items()
                if (i+j==3 and x+y==6) or ((i,j,x+y) in [(0,2,4),(0,4,6)]))
            assert H[1,1,4,0]==top(B)[4,1]
            if tamper:assert H[2,0,3,1] and H[4,0,4,2]
            B1,b1=run(5,r,weak,N=1)
            assert all(not v for (i,j,x,y),v in b1(1).items() if i==0 and j==4 and x+y==7)
            assert F(17,9)>max(rr for rr in rows if rr<2)
            print('PASS no cubic valuation transverse fourth coefficient')
        if r not in survivors:continue
        print('PASS first layer',r,top(B))
        lead='20' if r==2 else '%d%d'%survivors[r][0]
        endcase(5,r,lo,lead,zeros=['41'] if r==2 else [],tamper=tamper)
    print('PASS',len(rows),'rational slopes,',len(survivors),'nontrivial initial forms')
    if tamper:
        # k=7,d=6 leaves an unreduced transverse remainder under the weaker rules.
        B,b=run(5,F('7/5'),(0,3,1,1,1),units=['w0_42'])
        assert b(14)[0,0,0,4]
        print('REJECT reusing the zero remainder without strengthened modulation bounds')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--tamper',action='store_true')
    parser.add_argument('--skip-flow',action='store_true')
    args=parser.parse_args()
    cancel(args.tamper)
    odd5(args.tamper)
    if not args.skip_flow:sign15(args.tamper)
    print('ODD5 finite algebra PASS')
