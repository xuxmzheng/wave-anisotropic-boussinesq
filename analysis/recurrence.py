# Relative periodic case.  usage: python3 recurrence.py run_folder [P_guess]      (P_guess: default 3.9)
# For each saved window (files measure??????) and for theta it finds
#   P0    : the period of W2, and how well W2 repeats
#   (P,s) : the time P and the shift s that minimize the mismatch  theta(t+P, x1+s, x2) - theta(t, x1, x2)
# and prints the largest relative L2 mismatch over the window,   with the shift   and   without any shift (s=0, best P).
# How to read it:
#   with shift -> 0, without shift stays large : theta repeats after P up to a translation by s in x1 ("periodic up to a shift").
#        In a fixed frame it then has two frequencies, 2pi/P and s/P. It is periodic if s/(2 pi) is a fraction p/q (period q P),
#        and in general not periodic if s/(2 pi) is irrational. Numerically one can only exclude small q.
#   both -> 0       : periodic with period P.
#   neither goes to 0, no trend with t : not periodic, also not up to a shift.
#   P, s or the mismatch still change from window to window : the solution is still settling.
import sys,os,numpy as np
from states import *
d=sys.argv[1]; guess=float(sys.argv[2]) if len(sys.argv)>2 else 3.9
def lag(ts,t,m=8):                                        # 8-point Lagrange weights for the value and the t-derivative
    h=ts[1]-ts[0]; i=int(np.clip(np.floor((t-ts[0])/h+1e-9)-m//2+1,0,len(ts)-m)); x=(t-ts[i])/h; w=np.empty(m); dw=np.zeros(m)
    for j in range(m):
        o=[l for l in range(m) if l!=j]; den=np.prod([j-l for l in o]); w[j]=np.prod([x-l for l in o])/den
        dw[j]=sum(np.prod([x-l for l in o if l!=q]) for q in o)/den/h
    return i,w,dw
def at(ts,A,t):
    i,w,dw=lag(ts,t); B=A[i:i+len(w)]; return np.tensordot(w,B,1),np.tensordot(dw,B,1)
def fitPs(ts,A,k1,wt,P,s,shift=True,nb=16):
    """Gauss-Newton for (P,s) over nb start times; returns P, s, largest relative mismatch"""
    T0=ts[np.unique(np.linspace(0,np.searchsorted(ts,ts[-1]-P-.5)-1,nb).astype(int))]; sw=np.sqrt(wt); vec=lambda a:np.r_[(sw*a).real.ravel(),(sw*a).imag.ravel()]
    B=[A[np.argmin(abs(ts-t))] for t in T0]
    def res(P,s): 
        r=[];J=[];e=np.exp(1j*k1*s)
        for t,b in zip(T0,B): v,dv=at(ts,A,t+P); r.append(vec(v*e-b)); J.append(np.c_[vec(dv*e),vec(1j*k1*v*e)] if shift else vec(dv*e)[:,None])
        return r,J
    r,J=res(P,s); f=sum(x@x for x in r)
    for _ in range(40):
        H=sum(j.T@j for j in J); g=sum(j.T@x for j,x in zip(J,r)); q=-np.linalg.solve(H,g); a=1.; ok=False
        while a>1e-3:
            P1=P+a*q[0]; s1=s+(a*q[1] if shift else 0)
            if P1<ts[-1]-T0[-1]: 
                r1,J1=res(P1,s1); f1=sum(x@x for x in r1)
                if f1<f*(1+1e-12): ok=True; break
            a/=2
        if not ok: break
        small=abs(a*q).max()<1e-9; P,s,r,J,f=P1,s1,r1,J1,f1
        if small: break
    n=[np.linalg.norm(vec(b)) for b in B]; return P,s,max(np.linalg.norm(x)/m for x,m in zip(r,n))
def bestshift(a,b,k1,wt):                                 # shift s that best brings a(x1+s) onto b
    C=np.sum(wt*a*np.conj(b),1); s=np.linspace(0,2*np.pi,1441)[:-1]; return s[np.argmax((np.exp(1j*np.outer(s,k1[:,0]))@C).real)]
D=read_text(os.path.join(d,'norms'),18); tn,W=D[:,0],D[:,1]; h=tn[1]-tn[0]
def w2period(a,b,P):                                      # best P with W2(t+P)=W2(t) on [a,b]
    m=(tn>=a-1e-6)&(tn<=b+1e-6); x,y=tn[m],W[m]; g=np.arange(x[0],x[-1]-1.15*P,h)
    def mis(q):
        e=[]
        for t in g: i,w,_=lag(x,t+q); e.append((np.dot(w,y[i:i+8])-y[int(round((t-x[0])/h))])**2)
        return np.sqrt(np.mean(e))
    q=np.linspace(.85*P,1.15*P,121); e=[mis(v) for v in q]; i=int(np.argmin(e)); q0=golden(mis,q[max(i-1,0)],q[min(i+1,120)],40); return q0,mis(q0)/np.std(y),y.min(),y.max()
print('      a   W2: P0      mismatch   min      max     |  with shift: P       s/(2pi)     mismatch  | no shift: P  mismatch')
out=[]
for f in measure_files(d):
    ts,w,th,N=read_states(f); a=ts[0]
    if ts[-1]-a<2.2*guess: print('%7g  incomplete (ends at t=%g)'%(a,ts[-1])); continue
    k1,k2,qi,wt=modes(w.shape[2]-1); P0,mw,lo,hi=w2period(a,ts[-1],guess)
    s0=bestshift(at(ts,th,a+P0)[0],th[0],k1,wt); P,s,e=fitPs(ts,th,k1,wt,P0,s0)
    # without shift: scan P first
    q=np.arange(.8*guess,min(1.6*guess,ts[-1]-a-1),2*(ts[1]-ts[0])); m=[max(l2(th[np.argmin(abs(ts-(t0+x)))]-th[np.argmin(abs(ts-t0))],wt) for t0 in np.linspace(a,ts[-1]-x-.6,5)) for x in q]
    i=int(np.argmin(m)); t0s=ts[np.linspace(0,np.searchsorted(ts,ts[-1]-q[i]-.5)-1,16).astype(int)]
    noshift=lambda P: max(l2(at(ts,th,t0+P)[0]-th[np.argmin(abs(ts-t0))],wt)/l2(th[np.argmin(abs(ts-t0))],wt) for t0 in t0s)
    Pn=golden(noshift,q[max(i-1,0)],q[min(i+1,len(q)-1)],25); en=noshift(Pn)
    sp=((s/(2*np.pi)+.5)%1)-.5; r=(a,P0,mw,lo,hi,P,sp,e,Pn,en); out.append(r)
    print('%7g   %10.5f  %.2e  %.4f  %.4f | %10.6f  %+.7f  %.2e  | %8.4f  %.2e'%r); sys.stdout.flush()
if out:
    np.savetxt(os.path.join(d,'recurrence.txt'),out,fmt='%.8g',header='a  P0(W2)  mismatch  min  max  P  s/(2pi)  mismatch_with_shift  P_noshift  mismatch_noshift')
    r=out[-1]; print('\nlast window: closest fractions p/q to s/(2pi) (theta would be periodic with period q*P if equal):')
    best=1.
    for q in range(1,401):
        p=round(r[6]*q); e=abs(r[6]-p/q)
        if e<best: best=e; print('  %d/%d   off by %.1e   q*P = %.1f'%(p,q,e,q*r[5]))
    print('A fraction p/q is only credible if it stays the same for all windows, and "off by" is far below 1/q^2.')
