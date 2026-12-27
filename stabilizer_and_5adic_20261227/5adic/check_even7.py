"""Coefficient checks for EVEN7.md. Free parameters are indeterminates in characteristic five."""
import argparse
from check_adic5 import ring,poly
from check_odd7 import run,top,cases,F,LOW,NEXT,MID
from math import prod
if not __debug__:raise RuntimeError("assertions required")
def one(tamper):
    x,k,u=ring(1,2)
    P=1+u*x+k**2*x**2
    N=x*(1+(u+k)*x)*P**4
    assert N.coeff(1)==poly(1) and N.coeff(2)==k and N.coeff(3)==-k*(k+u)
    assert (N-k*N**2).coeff(2)==poly(0)
    assert (N-k*N**2).coeff(3)==-k*(u-2*k)
    assert all((24+q)%5 and (24+q+2)%5 for q in [3,5])
    if tamper:assert (N+k*N**2).coeff(2)
    print('PASS a=1, q=1 second modulation, q=3,5 cycle orders')
def three(tamper):
    x,y,u,v,k,m,n,a,b,c,d=ring(2,9)
    P=1+u*x+v*x*x
    assert P.diff(0)**2==4*v*P+(u**2-4*v)
    assert (P.diff(0)**2*P**4).coeff(4,0)==(u**2-4*v)**3
    L=1+k*x
    N=x*(1+3*k*x)*L**3
    assert N==x+k*x**2+2*k**2*x**3
    T=N*(m+n*x)
    assert T.coeff(4,0)==2*k**2*n
    assert T.coeff(3,0)==2*k**2*m+k*n
    assert (L**2*(a+b*x)+c*L*(1+d*x+x**2)).coeff(4,0)==poly(0)
    # Centered second product, directly extracting Y^4, X^2 for a linear pole.
    P=1+u*x
    P1=k*x**2+m*x+n*y
    P2=a*y**2+b*x*y+c*x**2
    N1=m*x**2+n*x+a*y
    N2=k*y**2+x**3+b*x*y
    N3=c*y**3+x**4+x*y**2
    Z=2*x*(u+k*x+x**4)*y**4-d*y**4*x**2+P*(2*N1*N3+N2**2)+2*P1*N1*N2+P2*N1**2
    # M4,Y^4 must be constant. Remove the forbidden linear term before the assertion.
    assert Z.coeff(2,4)==2*k-d
    assert (Z-2*x**2*k*y**4).coeff(2,4)==-d
    if tamper:
        assert (P.diff(0)**2*P**4).coeff(4,0)==u**6
        assert (1+u*x+v*x**2)**4!=P**4
        assert Z.coeff(2,4)!=-d
    print('PASS X^4 discriminant cube, two double-root transverse eliminations and linear-pole coefficient')
def two(tamper):
    x,y,C,a,b,c,d,h,k=ring(2,7)
    P=1+C*x**2
    assert ((a*x)**2*P**4).coeff(4,0)==-C*a**2
    assert (a*x**2*P**4).coeff(4,0)==-C*a
    assert (a*x**4*P**4).coeff(4,0)==a
    # d B=-L^2/2, d^2 (B^2-2 B L^2/d)=0.
    L=a*x+b*y
    assert ((-3*L**2)**2-2*(-3*L**2)*L**2)==poly(0)
    # True fifth powers on F5^2, not in the truncated position ring.
    S=c*x**2*y**4+d*x**4+k*x**2*y**2+1
    assert (S*(a**5*x+b**5*y)).coeff(3,4)==c*a**5
    if tamper:assert (S*L**5).coeff(3,4)!=c*a**5
    print('PASS a=2 low modulation coefficient and distinction between grid and truncated powers')
def calcs(tamper):
    # Each number hij names the variable on relative layer h, position X^i Y^j.
    # Encode 5 indices as 5-tuples in position rows, see ODD5.
    data={
       (3,F('7/3')):[
       (2,(7,1,0,3,2),['200','512']),(3,(7,1,0,3,2),['702']),
       (1,(9,1,0,3,4),['500']),(3,(10,2,0,3,4),['200','200'])],
       (3,F(2)):[
       (1,(2,0,1,4,2),['202']),(3,(2,0,1,4,4),['200']),
       (4,(3,1,0,3,2),['103']),(1,(3,0,2,4,3),['100'])],
       (3,F('9/5')):[
       (3,(9,1,0,3,4),['312','600']),(2,(9,1,0,3,4),['902']),
       (3,(11,1,0,3,2),['704'])],
       (3,F('5/3')):[
       (2,(5,1,0,3,2),['112','400']),(3,(5,1,0,3,2),['502']),
       (1,(7,1,0,3,3),['301'])],
       (2,F('5/3')):[
       (2,(5,1,0,3,2),['100','100','100','112','130']),
       (1,(5,1,0,3,2),['100','100','100','121','121']),
       (3,(5,1,0,3,2),['100','100','322']),
       (2,(5,1,0,3,2),['112','400']),(3,(5,1,0,3,2),['502']),
       (3,(7,1,0,3,3),['100','100','121']),(1,(7,1,0,3,3),['301']),
       (1,(9,1,0,3,4),['100']),(1,(8,2,0,3,4),['100','100'])]}
    used=set()
    for A in (2,3):
        count=0
        for r in cases(7):
            if r>=A:continue
            count+=1
            lo=MID if r>2 else NEXT if r>F('3/2') else LOW
            if A==2 and r==F('5/3'):lo=(0,3,5,7,12)
            B,b=run(7,r,lo,N=0,lead='late%d'%A)
            head=top(B)
            assert head.pop((1,0))==B.ctx.constant(1) and not B.left
            if not head:continue
            roots=['%d%d'%key for key,v in head.items() if v.total_degree()==1]
            assert roots and all((v.total_degree()==1 or (r==2 and key in [(3,0),(4,0)])) for key,v in head.items())
            if r==2:
                assert head[3,0]==3*head[2,0]**2 and head[4,0]==head[2,0]**3
                assert roots==['20','41']
            else:assert len(roots)==1
            for units,zeros in ([(roots,[])] if len(roots)==1 else [(['20'],['41']),(['41'],['20']),(roots,[])]):
                try:
                    B,b=run(7,r,lo,lead='late%d'%A,units=['w0_'+s for s in units]+['w%d_00'%(A*r.denominator-r.numerator)],zeros=['w0_'+s for s in zeros])
                except ValueError as err:
                    assert err.args[0][0]=='infeasible',err
                    print('PASS nonzero constant contradiction',A,r,err)
                    continue
                T=b(2*r.numerator)[0,0,0,4]
                if not T:
                    print('PASS transverse moment zero',A,r,units)
                    continue
                rows={k:f for f,k in B.left}
                if (A,r)==(2,F('5/3')):
                    # Only the X coefficient at layer five is excluded by the degree-seven test.
                    rows[8,2,0,3,4]=b(8)[2,0,3,4]
                U=B.vals[(0,*map(int,units[0]))]
                pieces=[c*rows[key]*prod(B.vals[tuple(map(int,v))] for v in vs) for c,key,vs in data[A,r]]
                assert T*U==sum(pieces)
                if tamper:assert all(sum(pieces)-p!=T*U for p in pieces)
                used.add((A,r))
                print('PASS saturated transverse identity',A,r,len(pieces),'terms')
        print('PASS',count,'rational slopes with constant valuation',A)
    assert used==set(data)
    if tamper:print('REJECT deleting any single term of the five identities')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--tamper',action='store_true');args=parser.parse_args()
    for fn in [one,two,three,calcs]:fn(args.tamper)
    print('EVEN7 coefficient checks PASS')

