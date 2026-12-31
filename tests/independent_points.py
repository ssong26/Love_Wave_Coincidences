# Independent check at random points: Wronskians from Arb power series in k (not the C++ formulas), compared with the logged boxes.
import sys,os,gzip,glob,random
sys.path.insert(0,os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'code'))
from flint import arb,ctx,arb_series,arb_mat
import five_local as M
ctx.dps=50;N=8
def ser(k,u0):  # series in t, k=k+t ; Newton for u(t)
    ctx.cap=N
    K=arb_series([k,1]);u=arb_series([u0])
    def pieces(u):
        x=u-M.a;d=(1-u).sqrt();p=(x/M.a).sqrt()*K*M.h;B2=M.b*(u-M.b)
        m=K*M.l/M.b
        if u0>M.b: B=B2.sqrt();t=m*B;s,c=t.sin(),t.cos();S=s/B
        else:
            B=(-B2).sqrt();t=m*B;e=t.exp();S=(e-1/e)/2/B;c=(e+1/e)/2
        w=c+d*S;q=d*c-B2*S
        return x,d,p,B2,S,c,w,q,(M.a*x).sqrt()*p.sin()*w-p.cos()*q
    G0=pieces(arb_series([u0]))[8]
    h=arb(10)**-20;Gu=((pieces(arb_series([u0+h]))[8]-pieces(arb_series([u0-h]))[8])[0]/(2*h)).mid()
    for _ in range(3*N): 
        G=pieces(u)[8];u=u-G/Gu;u=arb_series([c.mid() for c in u.coeffs()])
    x,d,p,B2,S,c,w,q,G=pieces(u)
    CC=(M.l+M.b*c*S/K)/2;CS=M.b*S*S/K/2;SS=(M.l-M.b*c*S/K)/2/B2
    I=CC+2*d*CS+d*d*SS;J=d*d*CC-2*d*B2*CS+B2*B2*SS
    fb=I+J/(M.b*M.b);A=w/p.cos();s2=2*p.sin()*p.cos()/(2*p)
    fa=A*A*M.h*((1+s2)+(1-s2)*x/M.a)/2;X=x*w*w+q*q/M.a;L=(1-M.b)*(1+d*d/M.b)
    return [L/X,fa/X,fb/X]
def wr(k):
    u0=M.solve(k).mid();f=ser(k,u0)
    D=[[g[j]*[1,1,2,6][j] for j in range(4)] for g in f]
    W3a=D[0][1]*D[1][2]-D[0][2]*D[1][1];W3b=D[0][1]*D[2][2]-D[0][2]*D[2][1]
    W4=arb_mat([[D[i][j] for j in(1,2,3)] for i in range(3)]).det();return D[0][1],W3a,W3b,W4
if __name__=='__main__':
    fs=sorted(glob.glob(sys.argv[1]+'/*.log.gz'));random.seed(int(sys.argv[3]));bad=0
    for _ in range(int(sys.argv[2])):
        r=random.choice([x.split() for x in gzip.open(random.choice(fs),'rt') if x.startswith('OK')])
        P=[random.uniform(float(r[i]),float(r[i+1])) for i in(1,3,5)];M.a,M.b,M.l=map(arb,P);M.h=arb(1)
        flag=int(r[r.index('flag')+1]);i=r.index('down');dn=(float(r[i+1]),float(r[i+2]));j=r.index('up');up=(float(r[j+1]),float(r[j+2]));cv=r[r.index('curv')+1]
        ks=[.04*1.09**n for n in range(76)];s=[];z=[]
        for k in ks:
            w=wr(arb(k));assert not w[0].contains(0) and not w[1+flag].contains(0) and not w[3].contains(0),(P,k)
            s.append((w[0]>0,w[1+flag]>0));z.append(1 if w[3]>0 else -1)
        ok=len(set(s))==1;ch=[(ks[n],ks[n+1],z[n+1]) for n in range(len(z)-1) if z[n]!=z[n+1]];ok&=len(ch)<=2
        if cv=='0':
            for lo,hi,d in ch:
                R=up if d>0 else dn;ok&=(R[1]>=lo*(1-1e-6) and R[0]<=hi*(1+1e-6))
        bad+=not ok;print('ok ' if ok else 'BAD',['%.5f'%x for x in P],'flag',flag,'curv',cv,'zeros',[('%.3f-%.3f %+d'%c) for c in ch],'log up',up,'down',dn)
    print('points bad:',bad)
