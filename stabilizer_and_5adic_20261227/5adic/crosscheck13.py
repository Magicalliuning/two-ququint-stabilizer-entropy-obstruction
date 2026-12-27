#!/usr/bin/env python3
"""Independent checks by the original Weyl sum and a second prime."""
from purity13 import *
from order13 import produce,shift,add
def direct(z):
    w=root(5)
    phases=[w**j for j in range(5)]
    p=arb(0)
    for u in G:
        a=[z[idx[add(x,u)]].conjugate()*z[idx[x]] for x in G]
        for v in G:
            h=sum(xi*phases[dot(v,add(x,u,3))] for x,xi in zip(G,a))
            p+=abs(h)**4
    return p/25
def candidate(k,t):
    d,E,a,b=coeffs(k)
    H=H4(k);x=ball(t);A,B=rows(k)
    ca=-a/(4*b);sa=(1-ca**2).sqrt()
    eta=acb(ca,sa)*H[1][3].conjugate()/a
    phase=eta.sqrt()
    assert abs(phase).contains(1)
    z=[(1-x).sqrt()*q+phase*x.sqrt()*r for q,r in zip(A,B)]
    assert sum(abs(z0)**2 for z0 in z).contains(1)
    return z
def main():
    with open('purity13_certificate.json') as f:cert=json.load(f)
    k=cert['k'];t=Fraction(cert['t'])
    p=direct(candidate(k,t));den=cert['den'];a=cert['num']
    print('Weyl purity of the explicit ray',p.str(75))
    assert p>ball(Fraction(a,den)) and p<ball(Fraction(a+1,den))
    h=direct(rows(0)[0])
    assert (h-H4(0)).contains(0)
    print('Weyl check for k=0',h.str(70))
    counts=produce(521)
    print('second prime',counts['p'],'determinants',[b['det'] for b in counts['blocks']])
    p=direct(candidate(k,Fraction(1,2)))
    assert p>ball(Fraction(a+1,den))
    print('REJECTED displaced witness, PASS')
if __name__=='__main__':main()

