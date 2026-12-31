# reviewer's independent truth: only the secular equation is used. Sensitivities = finite differences of the root u(k;P) (60+ digits),
# derivatives in the chart variable = Cauchy integrals on a circle. No Rayleigh formulas, no recursion.
from mpmath import mp, mpf, mpc, sqrt, cos, sin, cosh, sinh, tan, pi, exp, matrix, det, findroot
def G(u,k,a,b,h,l):
    x=u-a;p=sqrt(x/a)*k*h;d=sqrt(1-u);g=sqrt((b-u)/b);t=k*l*g
    # w''=k^2 (m-u)/m w ; flux/k = m w'/k
    if t==0: C=mpf(1);Sg=k*l
    else: C=cosh(t);Sg=sinh(t)/g
    w=C+d/b*Sg; q=d*C+b*g*g*Sg
    return a*sqrt(x/a)*sin(p)*w-cos(p)*q
def real_root(k,a,b,h,l):
    lo=a;hi=min(mpf(1),a+a*(pi/(2*k*h))**2)
    def bad(u):  # beyond fundamental: w or q not positive or angle>pi/2 in lower layer
        if u<=b: return False
        g=sqrt((u-b)/b);t=k*l*g;d=sqrt(1-u)
        return t>=pi/2 or d*cos(t)-b*g*sin(t)<=0
    for _ in range(60):
        m=(lo+hi)/2
        if bad(m) or G(m,k,a,b,h,l).real>0: hi=m
        else: lo=m
    return (lo+hi)/2
def newton(u,k,a,b,h,l):
    e=mpf(10)**(-mp.dps//3)
    for _ in range(12):
        f=G(u,k,a,b,h,l);df=(G(u+e,k,a,b,h,l)-G(u-e,k,a,b,h,l))/(2*e);s=f/df;u=u-s
        if abs(s)<mpf(10)**(-mp.dps*0.9): break
    return u
def sens(u,k,P):
    # implicit differentiation with numeric partials of G
    e=mpf(10)**(-mp.dps//3);P=list(P);Gu=(G(u+e,k,*P)-G(u-e,k,*P))/(2*e);o=[]
    for i in range(4):
        Q=P[:];R=P[:];Q[i]+=e;R[i]-=e;o.append(-(G(u,k,*Q)-G(u,k,*R))/(2*e)/Gu)
    return o # du/da,du/db,du/dh,du/dl
def ratios(kof,c0,P,rad,N=24,nd=5):
    """f3=-ul/-uh.. : phi_l/phi_h, phi_a/phi_h, phi_b/phi_h ; returns derivatives 0..nd in the chart variable at c0 """
    k0=kof(c0);u0=newton(real_root(k0,*P),k0,*P);vals=[];us=[u0]
    u=u0
    pts=[c0+rad*mp.expjpi(mpf(2)*j/N) for j in range(N)]
    # walk out then around
    for s in (mpf(1)/2,1): u=newton(u,kof(c0+rad*s),*P)
    for c in pts:
        u=newton(u,kof(c),*P);ua,ub,uh,ul=sens(u,kof(c),P);vals.append((ul/uh,-ua/uh,-ub/uh))
    D=[]
    for f in range(3):
        D.append([sum(vals[j][f]*mp.expjpi(-mpf(2)*j*n/N) for j in range(N)).real/N/rad**n*mp.factorial(n) for n in range(nd+1)])
    return D,u0
def wr(D):
    f3,f0,f2=D
    W2=f3[1];W3a=f3[1]*f0[2]-f3[2]*f0[1];W3b=f3[1]*f2[2]-f3[2]*f2[1]
    def d3(i,j,k): return f3[i]*(f0[j]*f2[k]-f0[k]*f2[j])-f0[i]*(f3[j]*f2[k]-f3[k]*f2[j])+f2[i]*(f3[j]*f0[k]-f3[k]*f0[j])
    return W2,W3a,W3b,d3(1,2,3),d3(1,2,4),d3(1,2,5)+d3(1,3,4)
