# Traveling-wave case.  usage: python3 traveling.py run_folder [t1 t2]
# 1. period 2 pi/|c| against time, from the phase of the (1,1) mode of theta (file norms)  -> run_folder/period.txt
# 2. fit c(t) = c_inf + A exp(-r t) on [t1,t2] and on other windows
# 3. relative measure over one period from each start time (files measure??????)      -> run_folder/measure.txt
import sys,os,numpy as np
from states import *
d=sys.argv[1]; D=read_text(os.path.join(d,'norms'),18); t=D[:,0]; z=D[:,10]+1j*D[:,11]
def speed(t,z,c0=.125):                                   # leftward speed; c0 only helps to count the turns
    p=np.unwrap(np.angle(z*np.exp(-1j*c0*t)))+c0*t; return p
p=speed(t,z); s=max(1,int(round(50/(t[1]-t[0])))); n=len(t)
tm=(t[s:]+t[:-s])/2; c=(p[s:]-p[:-s])/(t[s:]-t[:-s])      # mean speed over 50 time units
tm,c=tm[::s],c[::s]
np.savetxt(os.path.join(d,'period.txt'),np.c_[tm,2*np.pi/c,c,np.interp(tm,t,D[:,1]),np.interp(tm,t,D[:,7])],fmt='%.4f %.8f %.10f %.8f %.8f',header='t  period  speed(leftward)  W2  max|u|')
print('period 2pi/|c|:')
for x in [600,1000,2000,3000,5000,7500]+list(range(10000,100001,10000)):
    if tm[0]<=x<=tm[-1]+50: print('  t=%7g  %.5f'%(x,2*np.pi/np.interp(x,tm,c)))
print('  last: t=%g  %.5f'%(tm[-1],2*np.pi/c[-1]))
def fit(a,b):                                             # least squares; for a given rate r the problem is linear
    m=(tm>=a)&(tm<=b); x,y=tm[m]-a,c[m]
    if m.sum()<8: return None
    def sol(lr): e=np.exp(-np.exp(lr)*x); M=np.c_[np.ones_like(e),e]; q=np.linalg.lstsq(M,y,rcond=None)[0]; return q,np.sqrt(np.mean((M@q-y)**2))
    g=np.linspace(np.log(1e-6),np.log(1e-2),150); i=int(np.argmin([sol(v)[1] for v in g])); lr=golden(lambda v:sol(v)[1],g[max(i-1,0)],g[min(i+1,149)]); q,e=sol(lr)
    return q[0],q[1],np.exp(lr),e,i in(0,149)
end=tm[-1]; W=[(float(sys.argv[2]),float(sys.argv[3]))] if len(sys.argv)>3 else []
W+=[(a,end) for a in (3000,5000,9000,15000,20000,30000,40000,60000) if a>=tm[0]-50 and end-a>2000]
print('fit c = c_inf + A exp(-r t):   window, limit period, rate r, rms error of c')
for a,b in W:
    r=fit(a,b)
    if r: print('  [%6g,%6g]  %.5f  %.4e  %.1e%s'%(a,b,2*np.pi/r[0],r[2],r[3],'   (rate not determined)' if r[4] else ''))
F=measure_files(d); out=[]
if F: print('relative measure over one period:\n   a   length  fitted T   theta       u          shape of theta only')
for f in F:
    ts,w,th,N=read_states(f); a=ts[0]; k1,k2,qi,wt=modes(w.shape[2]-1); K=w.shape[2]-1
    ph=speed(ts,th[:,K+1,1]); c0=np.polyfit(ts-a,ph,1)[0]; L=np.ceil(2*np.pi/c0-1e-9)
    if ts[-1]<a+L-1e-6: print('%6g  incomplete (ends at t=%g)'%(a,ts[-1])); continue
    m=ts<=a+L+1e-6; ts,w,th=ts[m],w[m],th[m]; v=np.sqrt(qi)*w; nt,nu_=l2(th[0],wt),l2(v[0],wt)
    S=lambda c,A,i:l2(A[i]*np.exp(-1j*k1*c*(ts[i]-a))-A[0],wt)
    cb=golden(lambda c:max(S(c,th,i) for i in range(1,len(ts))),c0-3e-4,c0+3e-4)
    sh=0
    for i in range(1,len(ts)): b=(ph[i]-ph[0])/(ts[i]-a); h=3e-4*L/(ts[i]-a); sh=max(sh,S(golden(lambda c:S(c,th,i),b-h,b+h),th,i))
    r=(a,L,2*np.pi/cb,max(S(cb,th,i) for i in range(1,len(ts)))/nt,max(S(cb,v,i) for i in range(1,len(ts)))/nu_,sh/nt); out.append(r)
    print('%6g  %3g  %9.4f   %.3e  %.3e  %.3e'%r); sys.stdout.flush()
if out: np.savetxt(os.path.join(d,'measure.txt'),out,fmt='%g %g %.6f %.4e %.4e %.4e',header='a  length  fitted_T  theta  u  shape_of_theta')
