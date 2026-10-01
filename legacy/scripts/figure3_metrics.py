"""Sliced W2 with exact normal quantile integrals and whole-ensemble bootstraps."""
from statistics import NormalDist
import numpy as np

def directions(k=32):
 t=np.pi*np.arange(k)/k
 return np.c_[np.cos(t),np.sin(t)]

def normal_reference(n,k=32):
 z=np.array([NormalDist().inv_cdf(i/n) for i in range(1,n)])
 # Integral_0^p Phi^-1(q) dq = -phi(Phi^-1(p)).
 primitive=np.r_[0.,-np.exp(-z*z/2)/np.sqrt(2*np.pi),0.]
 return np.broadcast_to(primitive,(k,n+1)),np.ones(k)

def empirical_reference(points,n,dirs):
 assert len(points)%n==0
 q=np.sort(points@dirs.T,axis=0).T
 primitive=np.c_[np.zeros(len(dirs)),np.cumsum(q,axis=1)/len(points)]
 return primitive[:,::len(points)//n],np.mean(q*q,axis=1)

def sliced_w2(cloud,reference,dirs,counts=None):
 """cloud: independent replicas x walkers x coordinates; bootstrap counts: replicas x B."""
 r,L,_=cloud.shape;n=r*L;points=cloud.reshape(n,2);P,m2=reference
 projections=points@dirs.T;cost=0.;btotal=np.zeros(counts.shape[1]) if counts is not None else None
 for j in range(len(dirs)):
  idx=np.argsort(projections[:,j]);s=projections[idx,j]
  cost+=np.mean(s*s)-2*np.dot(s,np.diff(P[j]))+m2[j]
  if counts is not None:
   w=counts[idx//L,:]
   c=np.cumsum(w,axis=0,dtype=np.int32)
   increments=np.diff(np.vstack((np.zeros((1,c.shape[1])),P[j,c])),axis=0)
   btotal+=np.sum(s[:,None]**2*w,axis=0)/n-2*np.sum(s[:,None]*increments,axis=0)+m2[j]
 return float(np.sqrt(max(0.,cost/len(dirs)))),None if btotal is None else np.sqrt(np.maximum(0.,btotal/len(dirs)))

def per_ensemble_sw2(cloud,dirs):
 r,L,_=cloud.shape;P,_=normal_reference(L,len(dirs));cost=np.zeros(r)
 for j,direction in enumerate(dirs):
  s=np.sort(cloud@direction,axis=1)
  cost+=np.mean(s*s,axis=1)-2*np.sum(s*np.diff(P[j]),axis=1)+1
 return np.sqrt(np.maximum(0,cost/len(dirs)))

def ridge_coordinates(points,sigma):
 return np.stack((points[...,0]-1,(points[...,1]-points[...,0]**2)/sigma),axis=-1)

def physical_coordinates(z,sigma):
 x=1+z[...,0]
 return np.stack((x,x*x+sigma*z[...,1]),axis=-1)
