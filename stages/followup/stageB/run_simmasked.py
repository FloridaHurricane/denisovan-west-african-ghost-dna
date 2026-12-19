import sys,os,time,hashlib,numpy as np
from multiprocessing import Pool
import sim_masked as S
R=int(sys.argv[1])
def job(a):
    m,r=a; out=os.path.join(os.path.dirname(os.path.abspath(S.__file__)),"simreps",m); os.makedirs(out,exist_ok=True)
    f=os.path.join(out,"rep%04d.npz"%r)
    if os.path.exists(f): return m,r,0.0
    t=time.time(); seed=int(hashlib.md5(m.encode()).hexdigest()[:7],16)*10000+r
    o=S.one_rep(S.MODELS[m],seed,16,5e6); np.savez(f+".tmp.npz",**o); os.replace(f+".tmp.npz",f); return m,r,time.time()-t
if __name__=="__main__":
    KEEP=["N_base","Y_T625_f0.0025","Y_T625_f0.01","A_T830_f0.005","A_T830_f0.01","A_T625_f0.01","B_Y625f0.005_A830f0.005"]
    jobs=[(m,r) for r in range(R) for m in KEEP]; t0=time.time(); n=0
    with Pool(int(os.environ.get("NPROC",4))) as p:
        for m,r,el in p.imap_unordered(job,jobs):
            n+=1
            if n%50==0 or n==len(jobs): print("%d/%d %.0fs"%(n,len(jobs),time.time()-t0),flush=True)
    print("FINISHED",flush=True)
