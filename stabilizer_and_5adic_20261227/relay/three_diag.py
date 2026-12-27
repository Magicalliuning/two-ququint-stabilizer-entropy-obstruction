import itertools as it,json
from collections import Counter,defaultdict
R=range(5)
P=list(it.product(R,repeat=2))
def ind(a,b):return 5*(a%5)+b%5
def arr():
 return [(tuple(map(int,u)),n) for u,n,_ in json.load(open('local3.json'))['rows']]
def disp(a,b):
 return [ind(i+a,j+b) for i,j in P]
DIR=[disp(i,j) for i,j in P]
def counts(p):
 return tuple(sum(1 for i,j in enumerate(d) if p[i]*p[j]) for d in DIR)
def gl():
 return [tuple(ind(a*i+b*j,c*i+d*j) for i,j in P) for a,b,c,d in it.product(R,repeat=4) if (a*d-b*c)%5]
def collapse():
 opts=gl()
 q=defaultdict(list)
 for p,size in arr():
  c=counts(p)
  k=min(tuple(c[i] for i in o) for o in opts)
  q[k].append(p)
 return q
if __name__=='__main__':
 d=collapse()
 print('diag',len(d),Counter(x[0] for x in d))
 print('stats',Counter((x[0],min(x[1:])) for x in d))
 for k,v in sorted(d.items()):
  if min(k[1:])<=2 or k[0]<=12:
   print(k[0],''.join(map(str,v[0])),sorted(k[1:])[::2])
 print('max zeros on a line',Counter(max(sum(p[ind(i+u*t,j+v*t)]==0 for t in R) for i,j in P for u,v in P[1:]) for p,n in arr()))
