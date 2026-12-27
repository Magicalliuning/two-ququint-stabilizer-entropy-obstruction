"""Odd rank 15 at e=7. Symbolic coefficient and saturation checks, see ODD7.md."""
from check_layers import run,top,F,cases,first
from check_adic5 import ring
import argparse
if not __debug__:raise RuntimeError('assertions required')
WEAK=(0,1,1,1,1)
MID=(0,3,3,3,4)
NEXT=(0,3,5,5,8)
LOW=(0,5,7,9,13)
def r3(tamper):
    r=F(3)
    B,b=run(7,r,WEAK,N=2)
    assert set(top(B))=={(1,0),(4,0),(4,1)}
    for h in range(3):
        for (i,j,x,y),v in b(h).items():
            if not v:continue
            m=i+j;l=x+y
            if (m,h,l) in [(3,1,6),(4,0,7),(2,0,4),(4,0,6),(4,2,7)]:
                assert i and (m!=3 or i==3)
    assert b(0)[1,1,4,0]==top(B)[4,1]
    W,g=run(7,r,WEAK,N=2,units=['w0_40'],zeros=['w0_41'])
    assert all(not v for h in range(3) for (i,j,x,y),v in g(h).items()
       if (i+j,h,x+y) in [(3,1,6),(4,0,7),(2,0,4),(4,0,6),(4,2,7)])
    print('PASS R=3 weak layers, Y direction, mixed detection, all directions after b=0')
    x,y,a,b0,c,m,n,H=ring(2,6)
    D=a*x**3+b0*x**2*y+c*x*y**2
    assert (D**2).coeff(2,4)==c**2
    assert (D**2).coeff(4,2)==b0**2+2*a*c
    assert ((m*x**2+n*x*y)**2+2*H*x*D).coeff(2,2)==n**2+2*H*c
    if tamper:
        assert (D**2).coeff(4,2)!=b0**2
        print('REJECT omitting the cross term before the first coefficient is killed')
def combo(B,b,r,unit,spec,tamper):
    T=b(2*r.numerator)[0,0,0,4]
    U=B.vals[(0,*map(int,unit))]
    if not spec:
        assert not T,(r,unit,str(T)[:150])
        print('PASS',r,'unit',unit,'zero transverse remainder',len(B.hist),'pivots')
        return
    rows={k:f for f,k in B.left}
    terms=[v*B.vals[t]*rows[k] for v,t,k in spec]
    assert T and sum(terms)==T*U,(r,unit,str(T)[:140],str(T*U-sum(terms))[:140])
    if tamper:assert all(sum(terms)-f!=T*U for f in terms)
    print('PASS',r,'unit',unit,len(spec),'terms weighted identity','tamper omissions' if tamper else '')
def odd7(tamper=False):
    r3(tamper)
    shapes={F(3):['40','41'],F('5/2'):['41'],F('7/3'):['40'],F('11/5'):['42'],
            F(2):['20','41'],F('9/5'):['42'],F('5/3'):['40'],F('3/2'):['41'],F('7/5'):['42']}
    syz={
    F('5/2'):[(2,(5,0,2),(5,0,1,4,2)),(4,(4,0,3),(6,1,0,3,2))],
    F('7/3'):[(2,(7,0,2),(7,0,1,4,1)),(1,(5,0,0),(9,1,0,3,4))],
    F(2):[(1,(2,0,2),(2,0,1,4,2)),(3,(2,0,0),(2,0,1,4,4)),(4,(1,0,3),(3,1,0,3,2))],
    F('9/5'):[(2,(9,0,2),(9,1,0,3,4)),(3,(7,0,4),(11,1,0,3,2))],
    F('5/3'):[(3,(5,0,2),(5,1,0,3,2)),(1,(3,0,1),(7,1,0,3,3))]}
    allr=cases(7)
    assert set(allr)=={F(k,d) for d in range(1,8) for k in range(1,25) if 2*d<2*k<7*d}
    for r in allr:
        if r>F('13/5') and r!=3:
            first(7,r,WEAK,[])
            continue
        lo=MID if r>2 else NEXT if r>F('3/2') else LOW
        if r!=3:first(7,r,lo,[tuple(map(int,x)) for x in shapes.get(r,[])])
        if r not in shapes:continue
        tests=[(shapes[r],[])] if r not in [2,3] else (
           [(['20','41'],[]),(['20'],['41']),(['41'],['20'])] if r==2 else [(['40'],['41'])])
        for units,zeros in tests:
            B,b=run(7,r,lo,units=['w0_'+i for i in units],zeros=['w0_'+i for i in zeros])
            spec=syz.get(r,[]) if (r!=2 or units==['41']) else []
            combo(B,b,r,units[0],spec,tamper)
    print('ODD7 PASS',len(allr),'slopes and',len(shapes),'exceptional initial layers')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--tamper',action='store_true')
    odd7(p.parse_args().tamper)
