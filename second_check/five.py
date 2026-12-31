from truth import *
mp.dps=50
P0=[mpf('.107'),mpf('.325'),mpf(1),mpf('.307')];c=[mpf('.001999646'),mpf(1),mpf('.3656568741'),mpf('.0404183164')]
for t in ('1e-3','1e-5'):
    t=mpf(t);f=lambda k:newton(real_root(k,*[p+t*x for p,x in zip(P0,c)]),k,*[p+t*x for p,x in zip(P0,c)])-newton(real_root(k,*[p-t*x for p,x in zip(P0,c)]),k,*[p-t*x for p,x in zip(P0,c)])
    ks=[mpf('.05')*mpf('1.03')**i for i in range(220)];s=[f(k).real>0 for k in ks];print('t',mp.nstr(t),'sign changes on',len(ks),'pts k in .05..32:',sum(a!=b for a,b in zip(s,s[1:])),[mp.nstr(ks[i],4) for i in range(219) if s[i]!=s[i+1]])
