from truth import *
from numpy.polynomial.legendre import leggauss
import sys
from multiprocessing import Pool
def one(k):
    P0=[mpf('.107'),mpf('.325'),mpf(1),mpf('.307')];D=[mpf('.004'),mpf('-.006'),mpf('.005'),mpf('.012')]
    mp.dps=int(1.6*(2*.307*.9*k/2.3+60));k=mpf(k);N=12
    xs=[(mpf(1),mpf(1)/2)] if False else None
    n=14;x,w=mp.matrix(n,1),None
    # Gauss nodes to working precision not needed (1e-15 quadrature is enough, but nodes must be identical for all k on the circle)
    xx,ww=leggauss(n);nodes=[(mpf(float(a))/2+mpf(1)/2,mpf(float(b))/2) for a,b in zip(xx,ww)]
    out=[]
    for avg in(0,1):
        rad=mpf(2);S=[[mpf(0)]*4 for _ in range(4)] # functions l,h,a,b ; derivs 0..3
        for s,wt in (nodes if avg else [(mpf(1)/2,mpf(1))]):
            P=[p+(s-mpf(1)/2)*2*d for p,d in zip(P0,D)];u=newton(real_root(k,*P),k,*P);V=[]
            for j in range(N):
                kk=k+rad*mp.expjpi(mpf(2)*j/N);uu=newton(u,kk,*P);a,b,h,l=sens(uu,kk,P);V.append((l,h,a,b))
            for f in range(4):
                for d in range(4):
                    S[f][d]+=wt*sum(V[j][f]*mp.expjpi(-mpf(2)*j*d/N) for j in range(N)).real/N/rad**d*mp.factorial(d)
        def W(*fs): return mp.det(matrix([[S[f][d] for f in fs] for d in range(len(fs))]))/S[0][0]
        a,b,h,l=P0;th=l*sqrt(b*(b-a))/b;r0=sqrt(b*(b-a));ch=-a*pi**2/2;cb=pi**2*a**2/(2*r0**2)*(2*b-a)/(2*r0);z=1/k
        L=[2*th*ch*z**2,8*th**2*ch*z**3,-4*th**2*ch*cb*z**6,8*th**3*(-1)*(6*ch*cb*z**8)*-1]
        out.append([mp.nstr(q/t,6) for q,t in zip([W(0,1),W(0,1,2),W(0,1,3),W(0,1,2,3)],L)])
    return float(k),out
if __name__=='__main__':
    with Pool(3) as p:
        for r in p.imap(one,[100,300,900]):print(r,flush=True)
