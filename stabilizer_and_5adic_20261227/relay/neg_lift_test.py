from negation_lift import *
import time,sys
start=time.perf_counter()
q=profiles()
data=sorted((bytes(p),m) for p,m in json.load(open('negp.json')))
step=int(sys.argv[1]) if len(sys.argv)>1 else 53
count=int(sys.argv[2]) if len(sys.argv)>2 else 100
print('opts',time.perf_counter()-start,flush=True)
fft_tables()
print('table',time.perf_counter()-start,flush=True)
ix=sorted(range(len(data)),key=lambda i:data[i][0][5:15].count(0),reverse=True)
test=[data[i] for i in ix[::step][:count]]
print('sample',len(test),flush=True)
res=process(sorted(test),q,True)
print('time',time.perf_counter()-start,[sum(r[2][i] for r in res) for i in range(8)])
