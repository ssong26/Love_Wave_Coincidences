# Certificate: at P0=(0.107,0.325,1,0.307) the first variation in direction c changes sign five times.
from five_local import *
c=[(1999646,10**9),(1,1),(3656568741,10**10),(404183164,10**10)]
K=[(15,100),(79,100),(111,100),(160,100),(223,100),(30,1)]
sg=[]
for k in K:
    u,f=phi(q(k));v=sum((q(x)*y for x,y in zip(c,f)),arb(0));print(k,'u',u.str(12),'F',v.str(40));assert v>0 or v<0;sg.append(1 if v>0 else -1)
assert all(sg[i]==-sg[i+1] for i in range(5));print('signs',sg,'FIVE SIGN CHANGES VERIFIED')
# finite pair check: P0 +- t c
import five_local as M
def U(P,k):M.a,M.b,M.h,M.l=P;return M.solve(k)
B=[M.a,M.b,M.h,M.l];C=[q(x) for x in c]
for t in ((1,10**3),(1,10**2)):
    P=[x+q(t)*y for x,y in zip(B,C)];Q=[x-q(t)*y for x,y in zip(B,C)];s=[]
    for k in K:
        d=U(P,q(k))-U(Q,q(k));s.append('+' if d>0 else '-' if d<0 else '?');
        if t[1]==1000:print('  diff/2t',(d/(2*q(t))).str(8),end='')
    print('\npair t=',t,''.join(s))
    if t==(1,10**3):assert ''.join(s)=='-+-+-+'
