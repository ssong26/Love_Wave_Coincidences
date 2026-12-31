
from mpmath import mp, mpf, sqrt, atan, tan, sinh, cosh, sin, cos, tanh, pi
import itertools, random, sys
mp.dps=140
def solve(P,k):
    a,b,h,l=P; H=pi/2
    def G(x):
        u=a+x; d=sqrt(1-u); s=sqrt(a*x); p=k*h*sqrt(x/a)
        if p>=H: return mpf(5)
        if u>b:
            B=sqrt(b*(u-b)); an=atan(d/B)-k*l*B/b
            if an<=0: return mpf(5)
            r=B*tan(an)
        else:
            B=sqrt(b*(b-u)); T=tanh(k*l*B/b); r=(d+B*T)/(1+d/B*T)
        return p-atan(r/s)
    lo=mpf(0); hi=min(1-a, a*H**2/(k*h)**2); fl=-H; fh=G(hi); side=0; eps=mpf(10)**(-mp.dps+8)
    for i in range(1500):
        m=(lo+hi)/2 if (fh>4 or i%5==4) else (lo*fh-hi*fl)/(fh-fl)
        if not(lo<m<hi): m=(lo+hi)/2
        f=G(m)
        if f==0: return m
        if f<0:
            if side==-1 and fh<4: fh/=2
            lo=m;fl=f;side=-1
        else:
            if side==1: fl/=2
            hi=m;fh=f;side=1
        if hi-lo<eps*hi: return (lo+hi)/2
    raise RuntimeError
def phi(P,k,x=None):
    a,b,h,l=P; x=solve(P,k) if x is None else x; u=a+x; d=sqrt(1-u); hf=mpf(1)/2
    if u>b:
        B=sqrt(b*(u-b));t=k*l*B/b;p0=atan(d/B);A2=1+d*d/B**2;an=p0-t
        w=sqrt(A2)*cos(an);q=B*sqrt(A2)*sin(an);sc=(sin(2*p0)-sin(2*an))/(4*t);J=A2*((hf+sc)+B*B/b**2*(hf-sc))
    else:
        B=sqrt(b*(b-u));T=k*l*B/b;D=d/B;c,s=cosh(T),sinh(T);w=c+D*s;q=d*c+B*s;S=sinh(2*T)/(2*T);C=s*s/T
        J=(1+D*D)/2*S+(1-D*D)/2+D*C+B*B/b**2*((1+D*D)/2*S+(D*D-1)/2+D*C)
    W2=w*w+q*q/(a*x);p=k*h*sqrt(x/a);sc=sin(2*p)/(4*p)
    v=[h*W2*((hf+sc)+x/a*(hf-sc)),x*w*w+q*q/a,l*J,(1-b)*(1+d*d/b)]
    n=v[1]; return [z/n for z in v]
def det(M):
    n=len(M);M=[r[:] for r in M];s=mpf(1)
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(M[r][i]))
        if M[p][i]==0:return mpf(0)
        if p!=i:M[i],M[p]=M[p],M[i];s=-s
        s*=M[i][i]
        for r in range(i+1,n):
            f=M[r][i]/M[i][i]
            for c in range(i,n):M[r][c]-=f*M[i][c]
    return s
subs=[c for r in (2,3,4) for c in itertools.combinations(range(4),r)]
def krange(P):
    a,b,h,l=P
    lo=mpf('0.003')/max((1-a)*h+(1-b)*l,h,l); hi=max(100*sqrt(a/(b-a))/h,20*sqrt(b/(b-a))/l)
    return lo,hi
def signs(P,N=48,dl=mpf(10)**-8):
    lo,hi=krange(P);out={c:'' for c in subs}
    for i in range(N):
        k=lo*(hi/lo)**(mpf(i)/(N-1));f=[phi(P,k*(1+j*dl)) for j in range(4)]
        for c in subs:
            v=det([[f[j][z] for z in c] for j in range(len(c))]);s='+' if v>0 else '-'
            if not out[c] or out[c][-1]!=s: out[c]+=s
    return out
def rnd(g,mode):
    if mode==0:
        e=[mpf(10)**g.uniform(-3,0) for _ in range(3)];l=mpf(10)**g.uniform(-3,3)
    else:
        a=10**g.uniform(-3,-.6);b=a+(1-a)*g.uniform(0.005,.98);e=[mpf(a),mpf(b-a),mpf(1-b)];l=mpf(10)**g.uniform(0,2.7)
    s=sum(e);return (e[0]/s,(e[0]+e[1])/s,mpf(1),l)
def job(t):
    g=random.Random(repr(t));P=rnd(g,t[0]);return t[0],[float(z) for z in P],signs(P)
