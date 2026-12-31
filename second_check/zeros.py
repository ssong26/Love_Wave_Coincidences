# zero pattern of W2,W3a,W4 at random profiles from logged OK boxes, computed only from u(k;P)
import gzip,glob,random,sys
from truth import *
from multiprocessing import Pool
mp.dps=40
def job(a):
    s,line=a;x=line.split();R=random.Random(s);P=[mpf(R.uniform(float(x[1]),float(x[2]))),mpf(R.uniform(float(x[3]),float(x[4]))),mpf(1),mpf(R.uniform(float(x[5]),float(x[6])))]
    ks=[.05*1.2**i for i in range(32)];S=[]
    for k in ks:
        w=wr(ratios(lambda c:c,mpf(k),P,mpf(k)*mpf('.12'),20,4+1)[0]);S.append([1 if t>0 else -1 for t in w[:4]])
    z=[(round(ks[i],3),round(ks[i+1],3),S[i+1][3]) for i in range(31) if S[i][3]!=S[i+1][3]]
    g=lambda n:(float(x[x.index(n)+1]),float(x[x.index(n)+2]));ok=len({(t[0],t[1]) for t in S})==1 and len(z)<=2
    if x[x.index('curv')+1]=='0':
        for lo,hi,d in z:
            r=g('up' if d>0 else 'down');ok=ok and r[1]>=lo*.999 and r[0]<=hi*1.001
    return ok,[mp.nstr(p,5) for p in P],z,x[x.index('curv')+1],len({t[2] for t in S})
if __name__=='__main__':
    R=random.Random(77);L=[]
    for f in R.sample(sorted(glob.glob(sys.argv[1]+'/*.log.gz')),20):L.append(R.choice([q for q in gzip.open(f,'rt') if q.startswith('OK')]))
    with Pool(4) as p:o=p.map(job,list(enumerate(L)),chunksize=1)
    print('profiles',len(o),'bad',sum(not x[0] for x in o),'zero counts',{n:sum(len(x[2])==n for x in o) for n in range(4)});[print(x) for x in o[:8]]
