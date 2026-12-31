# Re-reads all logs. Checks that every part of the region is tiled exactly by boxes marked OK (bisection tree), that there are no repeated
# lines, that the recorded fields have admissible values, that the recorded k-ranges fulfil the conditions of case (i) or (ii),
# and that the totals agree with the summary of each part. It does not repeat the computation in the boxes. Usage: check_logs.py OUTDIR
import sys,gzip,os,glob
def need(c,*m):
  if not c:raise SystemExit(('BAD',)+m)
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sweep.py')).read().split('BIN,OUT')[0];ns={};exec(src,ns);A,Bb,L=ns['A'],ns['Bb'],ns['L']
need((A[0],A[-1],Bb[0],Bb[-1],L[0],L[-1])==(.05,.2,.25,.5,.2,.6),'region');need(all(x<y for g in(A,Bb,L) for x,y in zip(g,g[1:])),'grid')
D=sys.argv[1];need(not glob.glob(D+'/*.bad'),'bad part');tot=cells=tries=0;curv={};gr={};fl={};miss=[];sec=0;mn=[9]*3
for i in range(len(A)-1):
  for j in range(len(Bb)-1):
    for k in range(len(L)-1):
      f=f'{D}/{i:02d}_{j:02d}_{k:02d}.log.gz'
      if not os.path.exists(f):miss.append(f);continue
      d={};c0=t0=0
      for x in gzip.open(f,'rt'):
        x=x.split();b=tuple(map(float,x[1:7]));need(b not in d and x[0] in('OK','SPLIT'),f,b);d[b]=x
        c0+=int(x[x.index('cells')+1]);t0+=int(x[x.index('tries')+1])
      R=open(f.replace('.log.gz','.ok')).read().split();v=lambda n:R[R.index(n)+1]
      st=[(A[i],A[i+1],Bb[j],Bb[j+1],L[k],L[k+1])];used=n=0
      while st:
        b=st.pop();need(b in d,'hole',f,b);x=d[b];used+=1
        if x[0]=='OK':
          n+=1;F=lambda s,o=1:x[x.index(s)+o];g,c,q=F('groups'),F('curv'),F('flag')
          need(F('s3') in('1','-1') and q in('0','1') and c in('0','-2') and 0<float(F('z1'))<=.06,f,b)
          dn=(float(F('down')),float(F('down',2)));up=(float(F('up')),float(F('up',2)));I=(float(F('I')),float(F('I',2)));M=(float(F('marked')),float(F('marked',2)))
          need(int(g)==(dn[1]>0)+(up[1]>0) and dn[0]<=dn[1] and up[0]<=up[1],f,b)
          if c=='0':need(M==(0,0) and (g!='2' or dn[1]<up[0] or up[1]<dn[0]),f,b)
          else:need(0<=I[0]<I[1] and (dn[1]==0 or dn[0]>=I[0]) and up[1]<=I[1] and (M[1]==0 or I[0]<=M[0]<=M[1]<=I[1]) and F('chart') in('1','2'),f,b)
          for m,Z in((g,gr),(c,curv),(q,fl)):Z[m]=Z.get(m,0)+1
          for z in range(3):mn[z]=min(mn[z],b[2*z+1]-b[2*z])
          continue
        for z in range(3):
          m=(b[2*z]+b[2*z+1])/2;p=list(b);r=list(b);p[2*z+1]=m;r[2*z]=m
          if tuple(p) in d and tuple(r) in d:st+=[tuple(p),tuple(r)];break
        else:raise SystemExit(('hole',f,b))
      need(used==len(d),f);need(R[0]=='VERIFIED' and (int(v('ok')),int(v('bad')),int(v('cells')),int(v('tries')))==(n,0,c0,t0),'summary',f)
      tot+=n;cells+=c0;tries+=t0;sec+=float(R[-1].split('=')[1])
print('missing parts',len(miss));print('boxes',tot,'cells',cells,'evaluated',tries,'cpu seconds',round(sec));print('groups',gr,'curvature',curv,'flag',fl,'smallest widths',mn)
if miss:raise SystemExit('INCOMPLETE')
print('ALL PARTS TILED BY VERIFIED BOXES')
