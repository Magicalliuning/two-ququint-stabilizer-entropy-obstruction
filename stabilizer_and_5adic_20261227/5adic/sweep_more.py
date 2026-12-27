"""Complementary multistarts on higher-dimensional symmetric sectors."""
from sweep import *
def main():
    start=time.time()
    rng=np.random.default_rng(5122026)
    with open('sweep_more.tsv','w') as f:
        print('class','sign','order','shift','sector','real_parameters','starts','best_direct','flat_error','charterr','status','fixed_error',sep='\t',file=f)
        results={}
        for p,V,C in sectors(True):
            k,s,m,b,h,e,n,r,ne=p
            if r<=12 or h==1:continue
            ns=80 if k in (59,60,32,4,26,61,64) else 20
            best=(np.inf,)
            for j in range(ns):
                w=run_one(V,s<0,rng,steps=90,audit=(j==0))
                if w[0]<best[0]:best=w
            raw=best[1]
            for j in range(3):
                best=run_one(V,s<0,rng,best[1],steps=200)
            val,z,stat,ret,it=best
            direct,err=original(z)
            fixed=la.norm(C@(z if s>0 else z.conj())-z*np.vdot(z,C@(z if s>0 else z.conj())))
            assert abs(direct-val)<2e-12 and fixed<1e-10
            print(k,s,h,b,e,r,ns,'%.17g'%direct,'%.17g'%err,'%.4g'%stat,ret,'%.4g'%fixed,sep='\t',file=f,flush=True)
            print('sector',k,s,h,b,e,'parameters',r,'best',direct,'err',err,'t',time.time()-start,flush=True)
            results['k%db%de%d'%(k,b,e)]=z
        np.savez('sweep_more_best.npz',**results)
if __name__=='__main__':main()
