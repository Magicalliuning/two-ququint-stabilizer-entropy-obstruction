from itertools import product
import sympy as s
z,w=s.symbols('z w')
N=4
exps=[(i,k-i) for k in range(N,-1,-1) for i in range(k+1)]
keys=[(v,i,j) for i,j in exps for v in ['x','y']]
names=[s.Symbol(v+str(i)+str(j)) for v,i,j in keys]
eq={(i,j):{} for j in range(5) for i in range(5)}
def add(o,i,j,x):
    if j>=0 and i>=0 and j<5: eq[i%5,j][o]=eq[i%5,j].get(o,0)+x
for o,(v,i,j) in enumerate(keys):
    if v=='x':
        add(o,i+1,j-1,-j)
        add(o,i+1,j,(1-j)*z);add(o,i,j,(1-j)*w)
    else:
        add(o,i,j,i-1);add(o,i,j+1,(i-1)*z)
        add(o,i-1,j+1,i*w)
simp=lambda f:s.Poly(f,z,w,modulus=5).as_expr()
def clean(E):return {k:q for k,v in E.items() if (q:=simp(v))!=0}
def combine(E):return sum(v*names[o] for o,v in E.items())
eq={k:clean(E) for k,E in eq.items()}
if __name__=='__main__':
    for k,E in eq.items():
        if E:print(k,combine(E))

