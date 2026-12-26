# Reading the output of the solver. Needs Python 3 and numpy only.
import numpy as np, os, glob
def read_states(fn, first=0, count=None):
    """times, w^, theta^ (complex [n, 2K+1, K+1], k1=-K..K, k2=0..K), and N"""
    size=os.path.getsize(fn)
    with open(fn,'rb') as f:
        if f.read(4)!=b'TWL1': raise SystemExit(fn+' is not a data file of the solver')
        N,K=[int(x) for x in np.frombuffer(f.read(8),'i4')]; m=(2*K+1)*(K+1); rec=8+32*m; n=(size-12)//rec
        n=n-first if count is None else min(count,n-first); f.seek(12+first*rec); raw=np.frombuffer(f.read(n*rec),np.uint8).reshape(n,rec)
    t=raw[:,:8].copy().view('f8')[:,0]; A=raw[:,8:].copy().view('c16').reshape(n,2,2*K+1,K+1)
    return t,A[:,0],A[:,1],N
def modes(K):
    k1=np.arange(-K,K+1)[:,None]*np.ones(K+1); k2=np.ones((2*K+1,1))*np.arange(K+1); q=k1**2+k2**2
    return k1,k2,np.where(q>0,1/np.where(q>0,q,1),0),np.where(k2>0,2.,1.)
def l2(a,wt): return 2*np.pi*np.sqrt(np.sum(wt*np.abs(a)**2))       # L2 norm on [0,2pi]^2
def read_text(fn,ncol):
    """norms or tracking; an incomplete last line (run still going) is skipped"""
    with open(fn) as f: L=[l.split() for l in f if l[0]!='#' and l.endswith('\n')]
    return np.array([x for x in L if len(x)==ncol],float)
def golden(f,a,b,n=90):
    g=(np.sqrt(5)-1)/2; c=b-g*(b-a); d=a+g*(b-a); fc,fd=f(c),f(d)
    for _ in range(n):
        if b-a<1e-13*(1+abs(a)): break
        if fc<fd: b,d,fd=d,c,fc; c=b-g*(b-a); fc=f(c)
        else: a,c,fc=c,d,fd; d=a+g*(b-a); fd=f(d)
    return (a+b)/2
def measure_files(d): return sorted(glob.glob(os.path.join(d,'measure[0-9]*')))
