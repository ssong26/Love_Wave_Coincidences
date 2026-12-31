# Local sharpness: a tangent direction at P0 whose first variation has five sign changes. Ball arithmetic (Arb via python-flint).
from flint import arb,ctx,arb_mat,fmpq
import random,sys
ctx.dps=60
q=lambda x:arb(fmpq(*x)) if isinstance(x,tuple) else arb(x)
P0=((107,1000),(325,1000),(1,1),(307,1000))
a,b,h,l=map(q,P0)
def mode(u,k): # returns G and the pieces
    p=(( u-a)/a).sqrt()*k*h; d=(1-u).sqrt(); B2=b*(u-b); m=k*l/b
    if B2>0: B=B2.sqrt();t=m*B;C=t.cos();S=t.sin()/B
    else: B=(-B2).sqrt();t=m*B;C=t.cosh();S=t.sinh()/B
    w=C+d*S;qq=d*C-B2*S
    return p,d,B2,m,C,S,w,qq,(a*(u-a)).sqrt()*p.sin()*w-p.cos()*qq
def solve(k):
    lo=a+arb(2)**-150;hi=min(arb(1),a*(1+(arb.pi()/(2*k*h))**2)).mid();
    for _ in range(170):
        mi=((lo+hi)/2).mid();r=mode(mi,k);p,w,qq,G=r[0],r[6],r[7],r[8]
        up=(G>0) or not(qq>0) or not (w>0) or (r[2]>0 and not ((r[3]*r[2].sqrt())<arb.pi()/2))
        if up: hi=mi
        else: lo=mi
    lo-=arb(2)**-140;hi+=arb(2)**-140
    A=mode(lo.mid(),k);Bb=mode(hi.mid(),k)
    for r in(A,Bb):
        assert r[6]>0 and r[7]>0 and r[0]>0 and r[0]<arb.pi()/2
        if r[2]>0: assert r[3]*r[2].sqrt()<arb.pi()/2
    assert A[8]<0 and Bb[8]>0      # opposite signs inside the fundamental window => unique fundamental root between
    return lo.union(hi)
# positive multiples of the four sensitivities du/da, du/db, du/dh, du/dl (common factor 1/int w^2 dropped)
def phi(k):
    u=solve(k);p,d,B2,m,C,S,w,qq,_=mode(u,k)
    # layer 2, coordinate from its bottom: w(t)=C+dS, q=dC-B2 S ; integrals over thickness l
    # int C^2, int S^2, int CS over y in [0,l], with C=cos(kBy/b)...
    CC=(l+ b/k*C*S)/2; CS=b/k*S*S/2; SS=((l-b/k*C*S)/2)/B2
    I=CC+2*d*CS+d*d*SS; J=d*d*CC-2*d*B2*CS+B2*B2*SS
    fb=I+J/(b*b)
    # layer 1: W=w cos(p z/h)/cos p from the surface, q=sqrt(a(u-a)) W tan
    A=w/p.cos();ii=h*(1+(2*p).sin()/(2*p))/2;jj=h*(1-(2*p).sin()/(2*p))/2
    fa=A*A*(ii+(u-a)/a*jj)
    X=(u-a)*w*w+qq*qq/a       # -du/dh
    L=(1-b)*(1+d*d/b)         # -du/dl
    return u,(fa/X,fb/X,arb(-1),-L/X)
def rng(lo,hi,n):return [arb((lo*(hi/lo)**(i/(n-1)))).mid() for i in range(n)]
if __name__=='__main__':
    ks=rng(.15,30,160);F=[phi(k)[1] for k in ks];best=None;random.seed(3)
    from itertools import combinations
    def comb(t):# coefficients vanishing at three grid nodes: 3x3 cofactors
        M=[F[i] for i in t];c=[]
        for j in range(4):
            idx=[x for x in range(4) if x!=j];m=[[M[r][x] for x in idx] for r in range(3)]
            c.append((-1)**j*(m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])))
        return [x.mid() for x in c]
    for _ in range(int(sys.argv[1]) if len(sys.argv)>1 else 4000):
        t=sorted(random.sample(range(len(ks)),3));c=comb(t);v=[sum((c[j]*f[j] for j in range(4)),arb(0)) for f in F]
        seq=[];last=0;
        for i,x in enumerate(v):
            s=1 if x>0 else -1 if x<0 else 0
            if s and i not in t:
                if s!=last:seq.append([i]);last=s
                else:seq[-1].append(i)
        n=len(seq)-1
        if n>=5:
            sc=min(max(abs(v[i]).mid() for i in g) for g in seq)/max(abs(x) for x in c).mid()
            if n>5:print('SIX?',n,t)
            if best is None or sc>best[0]:best=(sc,t,c,[max(g,key=lambda i:float(abs(v[i]))) for g in seq])
    print(best[0],best[1]);m=max(abs(x) for x in best[2]);print([ (x/m).str(25,radius=False) for x in best[2]]);print([float(ks[i]) for i in best[3]])
