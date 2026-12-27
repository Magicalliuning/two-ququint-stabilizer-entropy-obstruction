from flint import nmod_mpoly_ctx
from itertools import product
from collections import Counter
terms='z w a b c d e f g h i j k r s l'.split()
ctx=nmod_mpoly_ctx.get(tuple(terms),5)
z,w,a,b,c,d,e,f,g,h,i,j,k,r,s,l=ctx.gens()
# a=x30,b=y30,c=x12,d=y12,e=x40,f=y40,g=x22,h=x13,i=y13; j k r affine in X, s l extra Y.
def add(*args):
    v={}
    for M in args:
        for k,t in M.items():v[k]=v.get(k,0)+t
    return {k:t for k,t in v.items() if t}
def mul(*args):
    t={(0,0):1}
    for S in args:
        m={}
        for (x,y),p in t.items():
            for (a,b),q in S.items():
                if y+b>=5: continue
                key=((x+a)%5,y+b)
                m[key]=m.get(key,0)+p*q
        t=m
    return {k:u for k,u in t.items() if u}
def top(*args):return mul(*args).get((4,4),0)
P={(1,0):1,(1,1):z,(0,1):w}
X={(0,0):1,(0,1):z}
Y={(1,0):z,(0,0):w}
lx={(0,0):j,(1,0):k,(0,1):r}
ly={(0,0):s,(1,0):r,(0,1):l}
def form(a,b,c,d,e,f,g,h,i):
    u=w*a+2*b # x21
    m=w*e+z*a-2*f # x31
    t=2*c+2*w*b # y21
    n=g-z*b+3*w*f # y31
    o=3*w*c-w*t # x03
    p=w*g+2*w*n+z*c-2*h-z*t # y22
    q=-2*w*o+w*d-z**4*e # y03
    v=2*w*h-2*w*p+2*z*o # x04
    K=2*w*v+w*i-z*q # y04
    xx={(3,0):a,(2,1):u,(1,2):c,(0,3):o,(4,0):e,(3,1):m,(2,2):g,(1,3):h,(0,4):v}
    yy={(0,0):z*e,(0,1):-z*z*e,(0,2):z**3*e,(3,0):b,(2,1):t,(1,2):d,(0,3):q,
        (4,0):f,(3,1):n,(2,2):p,(1,3):i,(0,4):K}
    return xx,yy
def out(t,ss,cut=30):
    e=Counter()
    for exp,cf in t.terms():
        z,w,a,b,c,d,h,g,i,j,l,*r=exp
        v=a+b+c+min(w,d)+(h+g+i+j+l)
        y=z+(h+g+i+j+l)
        if (v<3 and y<2) or v==0 or (v+y<4):
            e[v,y]+=1
    print(ss,len(t),len(e),sorted(e.items())[:22])
    if e:
        def small(exp):
            z,w,a,b,c,d,h,g,i,j,l,*r=exp
            v=a+b+c+min(w,d)+(h+g+i+j+l)
            y=z+(h+g+i+j+l)
            return (v<3 and y<2) or v==0 or (v+y<4)
        print(str(ctx.from_dict({p:v for p,v in t.terms() if small(p)}))[:cut])
def show(a,b,c,d,e,f,g,h,i):
    for axis,M,der,L in zip('XY',form(a,b,c,d,e,f,g,h,i),(X,Y),(lx,ly)):
        for n,U in zip('1234',[top(M,M,M,P,P,P),top(M,M,der,P,P,P),top(M,der,der,P,P,P),top(der,der,der,P,P,P)]):
            if U:out(U,axis+n,400)
        for n,U in zip('abc',[top(L,M,M,P,P,P,P),top(L,M,der,P,P,P,P),top(L,der,der,P,P,P,P)]):
            if U:out(U,axis+n,250)
if __name__=='__main__':show(a,b,c,d,e,f,g,h,i)
