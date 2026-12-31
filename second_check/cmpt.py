import random,subprocess,sys
from truth import *
from multiprocessing import Pool
def job(seed):
    R=random.Random(seed);a=R.uniform(.05,.2);b=R.uniform(.25,.5);l=R.uniform(.2,.6);r=R.choice([.02,.01,1e-4,1e-9]);w=[a*r,(b-a)*r,l*r];
    for z1 in (.06,.04,.025,.015,.01,.006):
        o=subprocess.run([sys.argv[2]],input=' '.join(map(repr,[a,b,l]+w+[z1])),capture_output=True,text=True).stdout.split()
        if o[0]=='ok' and float(o[3])*float(o[4])>0 and float(o[7])*float(o[8])>0 and float(o[1])*float(o[2])>0: break
    else: return (seed,'none',r)
    y=[R.choice([-1,1,R.uniform(-1,1)]) for _ in range(3)];bad=[];pos=[]
    for f in (1,R.uniform(.35,1)):
        th=l*(b*(b-a))**.5/b*1.1;D10=2*th/(z1*f)/2.3;mp.dps=int(1.6*(D10+45))
        P=[mpf(a)+mpf(w[0])*y[0],mpf(b)+mpf(w[1])*y[1],mpf(1),mpf(l)+mpf(w[2])*y[2]]
        k=1/(mpf(z1)*f);D,u=ratios(lambda c:c,k,P,k*mpf('.02') if k*mpf('.02')*th*2<6 else mpf(3)/th,36);f3=D[0][0];W2,W3a,W3b,W4,_,_=wr(D);z=1/k
        T=[W2/f3,z*W3a/f3,W3b/f3/z**2,W4/f3/z**2]
        for i in range(4):
            lo,hi=mpf(o[1+2*i]),mpf(o[2+2*i])
            if not lo<=T[i]<=hi: bad.append((i,f,float(T[i]),float(lo),float(hi)))
            if f==1: pos.append((float((T[i]-lo)/(hi-lo)),float((hi-lo)/abs(T[i]))))
    return (seed,'ok',r,z1,bad,pos)
if __name__=='__main__':
    with Pool(4) as p:o=p.map(job,range(int(sys.argv[1])),chunksize=1)
    ok=[x for x in o if x[1]=='ok'];print('n',len(ok),'unverified',len(o)-len(ok),'violations',sum(bool(x[4]) for x in ok));[print(x) for x in ok if x[4]][:3]
    for x in ok[:6]:print(x)
