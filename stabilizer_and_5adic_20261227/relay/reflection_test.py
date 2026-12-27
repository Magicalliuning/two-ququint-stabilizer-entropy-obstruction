from reflection_lift import *
from mixed_diag import read
import time
start=time.perf_counter()
q=profiles()
data=rearrange(read())
print("prepared",time.perf_counter()-start,flush=True)
test=sorted(data[::225])
print(len(test),flush=True)
res=process(test,q,True)
print('time',time.perf_counter()-start,[sum(r[2][i] for r in res) for i in range(8)])
