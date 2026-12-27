from mixed_diag import *
from collections import Counter,defaultdict
def zvec(v,k):
    return total(MUL[q][W[(k*i)%5]] for i,q in enumerate(v))
def seq(h,k):
    return bytes(MUL[2][ADD[MUL[h][W[(-k*i)%5]]][MUL[power(h,9)][W[(k*i)%5]]]] for i in I)
def all_single():
    D=defaultdict(list)
    for k in (1,2):
        F=set()
        for h in range(1,81):
            a=seq(h,k)
            m=power(next(x for x in a if x),79)
            a=bytes(MUL[m][x] for x in a)
            F.add(a)
        check(len(F)==10,'ratio')
        L=defaultdict(list)
        for row in product(J,repeat=5):
            L[zvec(row,-k)].append(row)
        for f in F:
            b=MUL[2][power(zvec(f,k),79)]
            for row in L[b]:
                u=bytes(MUL[a][b] for a,b in zip(f,row))
                D[u].append((k,f,row))
    print(len(D),Counter(map(len,D.values())),flush=True)
    return D
def lookup(p,i,j):
    return bytes(MUL[p[5*k+i%5]][p[5*k+j%5]] for k in I)
def test_cases(data,D):
    sumcnt=Counter()
    details=Counter()
    for p,n in data:
        a,b,c,d=[lookup(p,i,j) for i,j in [(0,1),(0,2),(1,2),(2,-1)]]
        fa,fb,fc,fd=[D.get(x,[]) for x in (a,b,c,d)]
        for h,z in enumerate((a,b,c,d)):
            if total(z)==2:
                sumcnt[('abcd'[h],0)]+=1
                if z in D:sumcnt[('abcd'[h],1)]+=1
        if fa or fb:
            sumcnt['single',1]+=1
        if fa and fb:sumcnt['dbl0',1]+=1
        if fc and fd:sumcnt['dbl12',1]+=1
        if (fa and fc) or (fb and fd):sumcnt['samestep',1]+=1
        for ia,u in ((1,fa),(2,fb)):
            for k,f,g in u:
                R=tuple(not x for x in f)
                details[('single',sum(R))]+=1
        if fa and fb:
            details['both0',0]+=len(fa)*len(fb)
        if fc and fd:
            details['both12',0]+=len(fc)*len(fd)
    print(sumcnt,details)
if __name__=='__main__':
    D=all_single()
    data=read()
    test_cases(data,D)
