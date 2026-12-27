"""CG on the real-symmetry constrained Gram face, numerical exploration."""
from r5search import *
from real_refine import refine
if __name__=='__main__':
    refine.__globals__['prepare']=lambda sign,t:prepare5()
    refine(0,5,*map(int,sys.argv[1:4]),*sys.argv[4:])
