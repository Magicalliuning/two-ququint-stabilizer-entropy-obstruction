from check_layers import *
from math import floor,ceil
def basic(e,r):
    b=e-r
    p=max(1,floor(b-2*r)+1)
    if p%2==0:p+=1
    g=max(1,ceil(3*b-6*r))
    if g%2==0:g+=1
    w=max(1,ceil(4*b-6*r))
    s=ceil(min(p+g,w)/2)
    if s%2==0 and s<min(2*p,2*g):s+=1
    return (0,p,s,g,w)
def check(e,r,lo,unit=None,lead='odd',extra=None,zeros=(),nmax=None):
    B,b=run(e,r,lo,N=0,lead=lead)
    head=top(B);head.pop((1,0))
    roots=['%d%d'%k for k,v in head.items() if v.total_degree()==1]
    if not roots:return
    if len(roots)>3 and not unit:
        print(e,r,lo,'many',roots,flush=True)
        return
    for a in ([unit] if unit else roots):
        units=['w0_'+a]
        if lead.startswith('late'):units+=['w%d_00'%(int(lead[4:])*r.denominator-r.numerator)]
        try:
            B,b=run(e,r,lo,units=units,zeros=zeros,lead=lead,N=nmax)
        except ValueError as err:
            print(e,r,lo,a,'infeas',str(err)[:50],flush=True);continue
        T=b(2*r.numerator)[0,0,0,4]
        print(e,r,lo,a,len(B.left),'T',len(T),str(T)[:100],flush=True)
if __name__=='__main__':
    for r in cases(9):
        lo=basic(9,r)
        check(9,r,lo)
