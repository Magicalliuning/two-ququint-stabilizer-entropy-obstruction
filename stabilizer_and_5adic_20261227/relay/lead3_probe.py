from local3 import *
from itertools import combinations
Z=bytes(5)
def in_line(f):return total(MUL[q][W[s]] for s,q in enumerate(f))
def pattern_table():
 tab=defaultdict(set)
 for r in product(range(5),repeat=5):
  x=[0 if a>2 else a for a in r]
  y=[0 if a<3 else a-2 for a in r]
  f=bytes(x[i]*y[(i+1)%5]%3 for i in I)
  g=bytes(y[i]*x[(i+1)%5]%3 for i in I)
  tab[f].add(g)
 return tab
def low(tab):
 m={in_line(f):f for f in tab}
 check(len(m)==len(tab),'injection')
 for u,v in combinations(I,2):
  for a in range(1,81):
   A=[ROOTS[u*i%5][a] for i in I]
   for b in range(1,81):
    q=tuple(ADD[x][ROOTS[v*i%5][b]] for i,x in enumerate(A))
    if all(h in m for h in q):
     yield tuple(m[h] for h in q)
 for u,a in product(I,range(1,81)):
  q=tuple(ROOTS[u*i%5][a] for i in I)
  if all(h in m for h in q):yield tuple(m[h] for h in q)
def shift(row,i):
 return row[i:]+row[:i]
def orbs(tab):
 s=set(low(tab))
 print('lows',len(s))
 while s:
  h=s.pop()
  r={h}
  todo=[h]
  while todo:
   f=todo.pop()
   for g in (f[1:]+f[:1],tuple(f[i*2%5] for i in I),tuple(shift(w,1) for w in f),tuple(shift(w,i) for i,w in enumerate(f)),tuple(w.translate(bytes([0,2,1])+bytes(253)) for w in f)):
    if g not in r:
     r.add(g);todo.append(g)
  s-=r
  yield min(r),len(r)
def freq(f):
 m=[in_line(line) for line in f]
 return [t for t in I if total(ROOTS[t*i%5][u] for i,u in enumerate(m))]
def pure(f):
 m=[sum(L)%3 for L in f]
 return sum(m)%3!=0,len(set(m))>1
def feq(g,t):
 return total(ROOTS[t*i%5][in_line(L)] for i,L in enumerate(g))
def count(f):
 return sum(5-r.count(0) for r in f)
def text(f):
 return ' '.join(''.join(map(str,r)) for r in f)
def compat(f,tab):
 fr=freq(f)
 p,q=pure(f)
 for g in product(*(tab[L] for L in f)):
  if g==(Z,)*5:continue
  a,b=pure(g)
  if (a and p) or (q and b):continue
  if not any(feq(g,t) for t in fr):yield g
if __name__=='__main__':
 tab=pattern_table()
 print('line',len(tab),Counter(len(q) for q in tab.values()))
 d=list(orbs(tab))
 print('orbits',len(d))
 z=Counter()
 for f,m in sorted(d):
  g=list(compat(f,tab))
  if g:
   z[(count(f),len(freq(f)))]+=len(g)
   print(text(f),m, ''.join(map(str,freq(f))),pure(f),len(g),dict(Counter(count(x) for x in g)),flush=True)
 print(z)
