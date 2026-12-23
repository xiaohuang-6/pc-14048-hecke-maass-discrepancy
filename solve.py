import numpy as np
import scipy.linalg as la
import scipy.special as sp
import scipy.sparse as sparse
import scipy.sparse.linalg as sla
import os,json,sys,time,multiprocessing as mp
pc=14048
id=int(sys.argv[1]);sm=len(sys.argv)>3
def sample(j):
 rng=np.random.default_rng([pc,id,j])
 return j,work(j,rng)
def finish(n):
 fn=sys.argv[2]
 def dump():
  with open(fn+'.part','w') as f:json.dump(dict(pc=pc,task=id,target=n,samples=rows),f,allow_nan=False,default=lambda x:x.tolist())
  os.replace(fn+'.part',fn)
 rows={};last=time.time()
 if sm:
  j,y=sample(0); rows[j]=y
 else:
  with mp.get_context('fork').Pool(min(n,{4355:8,5460:32,4490:48,1965:16,2612:16}.get(pc,128))) as pool:
   for j,y in pool.imap_unordered(sample,range(n),chunksize=1):
    rows[j]=y
    if len(rows)==1 or time.time()-last>600:dump();last=time.time()
 dump()
import scipy.optimize as opt
def work(j,rng):
 # Odd solutions vanish on |z|=1 by inversion and reflection.
 t0=[9.5337,12.173,14.359,16.139][id%4]
 # K_it(X) up to an overall constant via the shifted contour u -> u+iα.
 cap=10+2*(id//4)
 m=90 if sm else 128
 u,w=np.polynomial.legendre.leggauss(m);u=(u+1)*3;w*=3
 a=0.55
 def kernel(x,t):
  return np.exp(-np.outer(x,np.cosh(u+1j*a)))@(w*np.exp(1j*t*u))
 def design(x,y,t):
  n=np.arange(1,cap+1)
  return np.sin(2*np.pi*x[:,None]*n)*kernel(2*np.pi*y[:,None]*n,t).real.reshape(len(x),cap)*np.sqrt(y[:,None])
 x=np.linspace(.003,.499,3*cap)
 def mat(t):
  A=design(x,np.sqrt(1-x*x),t);sc=la.norm(A,axis=0)
  return A/sc,sc
 z=opt.minimize_scalar(lambda t:la.svdvals(mat(t)[0])[-1],bounds=(t0-.006,t0+.006),method='bounded',options={'xatol':1e-12})
 A,sc=mat(z.x);C=la.svd(A,full_matrices=False)[2][-1]/sc
 # Injective disks chosen inside standard domain.
 M=100 if sm else 1500
 x=rng.uniform(-.5,.5,M);y=np.sqrt(1-x*x)/rng.uniform(.001,1,M)
 wt=(design(x,y,z.x)@C)**2*.999/np.sqrt(1-x*x)
 r=rng.uniform(.02,.15);b=rng.uniform(1.2,2.0)
 r=min(r,np.arcsinh(.39/b),np.log(b)*.9)
 k=rng.uniform(-.5+b*np.sinh(r),.5-b*np.sinh(r))
 th=rng.uniform(0,2*np.pi,M);rr=np.sqrt(rng.random(M))*b*np.sinh(r)
 v=b*np.cosh(r)+rr*np.sin(th);y=k+rr*np.cos(th)
 mass=np.pi*(b*np.sinh(r))**2*np.mean(((design(y,v,z.x)@C)/v)**2)/np.mean(wt)
 return dict(t=z.x,resid=z.fun,r=r,base=[k,b],mass=mass,uniform=6*(np.cosh(r)-1),coeff=C)
finish(128)
