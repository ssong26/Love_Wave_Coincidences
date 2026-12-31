import sys,random,subprocess
from truth import *
from multiprocessing import Pool
mp.dps=60
def job(a):
    seed,binp=a;R=random.Random(seed);low=R.random()<.35
    a=R.uniform(.05,.2);b=R.uniform(.25,.5);l=R.uniform(.2,.6)
    c=R.choice([R.uniform(.03,.2),R.uniform(0.0005,.03)]) if low else 10**R.uniform(-1.9,.34)
    r=10**R.choice([R.uniform(-2.2,-1),R.uniform(-9,-3),-30]);
    w=[a*r*R.random(),(b-a)*r*R.random(),l*r*R.random(),(.2 if low else c)*r*.5*R.random()]
    if low and w[3]>=c: w[3]=c*.9
    if r<1e-20: w=[1e-15]*4
    y=[R.choice([-1.,1.,R.uniform(-1,1)]) for _ in range(4)]
    s=' '.join(repr(x) for x in [int(low),a,b,l,c]+w+y)
    out=subprocess.run([binp],input=s,capture_output=True,text=True).stdout.split()
    if out[0]=='fail': return (seed,'fail',r,low)
    big=int(out[0]);v=[mpf(x) for x in out[2:]];W=mpf(w[3])
    P=[mpf(a)+mpf(w[0])*mpf(y[0]),mpf(b)+mpf(w[1])*mpf(y[1]),mpf(1),mpf(l)+mpf(w[2])*mpf(y[2])];C=mpf(c)+W*mpf(y[3])
    kof=(lambda c:sqrt(c)) if low else (lambda c:1/c)
    D,u=ratios(kof,C,P,min(mpf('.03'),C/2) if low else C*mpf('.12'),110 if low and C<.06 else 36);W2,W3a,W3b,W4,d,dd=wr(D)
    if low: T=[W2*W,W3a*W**3,W3b*W**3,W4*W**6,d*W**7,dd*W**8]
    else:
        F2=C**8*dd+16*C**7*d+56*C**6*W4;T=[W2*W,W3a*W**3,W3b*W**3,W4*W**6,d*W**7,F2*W**8]
        if big:
            h=C*mpf(10)**-20;Lf=lambda c,uu:-2*P[3]*sqrt(P[1]*(P[1]-uu))/(P[1]*c)
            E=exp(Lf(C,u));up=newton(u,1/(C+h),*P);um=newton(u,1/(C-h),*P);th=(Lf(C+h,up)-Lf(C-h,um))/(2*h)
            T=[T[0]/(4*E),T[1]/(4*E),T[2]/(4*E),T[3]/(4*E),(d-th*W4)*W**7/(4*E),T[5]/4]
    res=[]
    for i in range(6):
        val=v[4*i]+v[4*i+1];res.append((float(abs(val-T[i])/v[4*i+2]),float(v[4*i+3]/abs(T[i])),float(abs(val-T[i])/abs(T[i]))))
    return (seed,'ok',r,low,big,res)
if __name__=='__main__':
    n0,n1=int(sys.argv[2]),int(sys.argv[3])
    with Pool(4) as p:o=p.map(job,[(s,sys.argv[1]) for s in range(n0,n1)],chunksize=4)
    ok=[x for x in o if x[1]=='ok'];print('evaluated',len(ok),'fail',len(o)-len(ok),'big',sum(x[4] for x in ok),'low',sum(x[3] for x in ok))
    for nm,lo,hi in(('wide',-2.3,0),('narrow',-9.1,-2.9),('rounding only',-40,-20)):
        g=[x for x in ok if lo<mp.log10(x[2])<hi]
        if g: print(nm,len(g),'max |err|/radius for W2,W3a,W3b,W4,dW4,ddW4:',['%.2g'%max(x[5][i][0] for x in g) for i in range(6)])
    bad=[x for x in ok if any(z[0]>1 for z in x[5])];print('violations',len(bad));[print(x) for x in bad[:4]]
