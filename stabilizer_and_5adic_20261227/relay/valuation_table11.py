from increments11 import *
def shapes(t,x,y,l,r):
    for s in product(range(1,5),repeat=5):
        if any(s[i]+s[(i+d)%5]>v[z[i]]+1 for d,z,v in [(1,x,l),(2,y,r)] for i in range(5)):continue
        yield s
if __name__=='__main__':
    S=reachable(6)
    for t in traces():
        if 0 in t:continue
        l,r=levels(t,1),levels(t,2)
        for (x,y),v in S.items():
            if x not in l or y not in r:continue
            sh=list(shapes(t,x,y,l[x],r[y]))
            print(t,x,y,l[x],r[y],len(sh),max(map(sum,sh),default=0),[e for e in sh if sum(e)>6][:15])
