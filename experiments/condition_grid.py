# Signs of the Wronskians on a grid of 48 wavenumbers at N random profiles (140 digits). Usage: condition_grid.py N
# The functions are ordered 0:a 1:h 2:b 3:l.
import sys,collections
import condition_grid_lib as g
from multiprocessing import Pool
if __name__=='__main__':
    N=int(sys.argv[1]);C=[collections.Counter(),collections.Counter()];bad={'l,h':0,'l,b':0};v1=[];v2=[]
    with Pool(4) as p:
        for m,P,o in p.imap(g.job,((i%2,i) for i in range(N))):
            z={c:len(s)-1 for c,s in o.items()};z4=z[(0,1,2,3)];A,B,D=z[(0,1,3)],z[(1,2,3)],z[(0,2,3)]
            C[m][(A,B,D,z4)]+=1;bad['l,h']+=z[(1,3)]>0;bad['l,b']+=z[(2,3)]>0
            if min(A,B)>0 or z4>2: v1.append((P,A,B,D,z4))
            if min(A,D)>0 or z4>2: v2.append((P,A,B,D,z4))
    print('sign changes on the grid of W(l,h,a), W(l,h,b), W(l,b,a), W(l,h,a,b) : number of profiles')
    for m in (0,1):
        print('sampling',m,'profiles',sum(C[m].values()))
        for k,n in sorted(C[m].items()):print('  ',k,':',n)
    print('second-order Wronskians that change sign',bad)
    print('profiles without the pattern, third order from {W(l,h,a), W(l,h,b)}:',len(v1),v1[:3])
    print('profiles without the pattern, third order from {W(l,h,a), W(l,b,a)}:',len(v2),v2[:3])
