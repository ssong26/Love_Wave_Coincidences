# usage: sweep.py BIN OUTDIR NPROC [seconds] ; resumable. Splits the region into chunks, one log per chunk; prints progress.
import sys,os,subprocess,time,gzip,shutil,random
from concurrent.futures import ThreadPoolExecutor
A=[.05,.056,.0625,.07,.078,.0875,.098,.11,.123,.137,.153,.17,.185,.2]
Bb=[.25,.275,.3,.325,.35,.375,.4,.425,.45,.475,.5]
L=[.2,.23,.265,.305,.35,.4,.46,.53,.6]
BIN,OUT,N=sys.argv[1],sys.argv[2],int(sys.argv[3]);T=float(sys.argv[4]) if len(sys.argv)>4 else 1e9
os.makedirs(OUT,exist_ok=True);t0=time.time()
jobs=[(i,j,k) for i in range(len(A)-1) for j in range(len(Bb)-1) for k in range(len(L)-1)]
random.seed(1);random.shuffle(jobs)
def run(J):
    i,j,k=J;n='%02d_%02d_%02d'%J;f=f'{OUT}/{n}'
    if os.path.exists(f+'.ok'):return 1
    if time.time()-t0>T:return 0
    q=subprocess.run([BIN]+[repr(x) for x in (A[i],A[i+1],Bb[j],Bb[j+1],L[k],L[k+1])]+['1',f'/tmp/{n}.log','30','600'],capture_output=True,text=True);r=(q.stdout.strip().split('\n') or [''])[-1]
    with open(f'/tmp/{n}.log','rb') as s,gzip.open(f+'.log.gz','wb') as d:shutil.copyfileobj(s,d)
    os.remove(f'/tmp/{n}.log')
    ok=q.returncode==0 and r.startswith('VERIFIED');open(f+('.ok' if ok else '.bad'),'w').write(r+'\n');return 1 if ok else -1
with ThreadPoolExecutor(N) as p:R=list(p.map(run,jobs))
print('chunks',len(jobs),'verified',R.count(1),'failed',R.count(-1),'not run',R.count(0),'time %.0f'%(time.time()-t0))
