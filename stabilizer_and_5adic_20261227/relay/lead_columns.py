from itertools import product
I=range(5)
types=[('0','0'),('c','0'),('b','0'),('x','0'),('0','c'),('0','b'),('0','y')]+list(product(('b','x'),('b','y')))
def pairs(T,d):
 return [(T[i][0],T[(i+d)%5][1]) for i in I if T[i][0]!='0' and T[(i+d)%5][1]!='0']
def small(A):return A and all(q==('c','c') for q in A)
def big(A):return A and all(q in [('c','b'),('b','c')] for q in A)
def possible():
 for a,b,c in product(types,repeat=3):
  T=(('0','c'),a,b,c,('c','0'))
  if not (small(pairs(T,1)) and big(pairs(T,-1))):continue
  e,f=pairs(T,2),pairs(T,-2)
  if e and f and any('c' in t for t in e+f) and not ((small(e) and big(f)) or (big(e) and small(f))):continue
  yield T,e,f
if __name__=='__main__':
 d=list(possible())
 print(len(d))
 for T,e,f in d:print(' '.join(x+y for x,y in T),e,f)
