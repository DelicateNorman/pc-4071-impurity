from fractions import Fraction as F
import numpy as np
from numpy.polynomial.legendre import leggauss
from enclose import bound
from math import pi,sqrt
def integral(alpha,q,tau,K=96):
    # Original unscaled shift and spherical coordinates about k, separate absolute-value kink.
    v,w=leggauss(K); v=v[None,:];w=w[None,:]
    e=1-(2+1/alpha)*q*q
    h=(1+2*alpha)/(1+alpha)
    def band(t0,t1):
        if t0==t1:return 0.0
        s=(t0+t1)/2+(t1-t0)*v.T/2
        r=s/(1-s)
        m=np.maximum(-1.,-q/r)
        def angular(a,b):
            y=(a+b)/2+(b-a)*v/2
            z=q+r*y
            perp=r*r*(1-y*y)
            H=h*(perp+z*z)+1
            def inv(sign):
                return 1/((1+alpha)*perp+z*z+tau*tau+1+alpha*(z+sign*tau)**2)
            return (b-a)/2*np.sum(w*abs(inv(1)-inv(-1))*(r*r+e)/H/2,axis=1,keepdims=True)
        return (t1-t0)/2*np.sum(w.T*(angular(-1,m)+angular(m,1))/(1-s)**2)
    c=q/(1+q)
    return (1+alpha)**1.5/pi*sqrt(1+h*tau*tau)*(band(0,c)+band(c,1))
def compact(alpha,q,tau,K=120):
    u=alpha/(1+alpha);d=1-u*u
    c=1/sqrt(1+(1+alpha)*tau*tau)
    p=sqrt(1+alpha)*tau*c
    Q=sqrt(1+alpha)*q*c
    h=1-p*p
    C=h/(1-u)-(1+u)/u*Q*Q
    v,w=leggauss(K)
    r=((1+v)/(1-v))[:,None]
    y=v[None,:]
    z=r*y+Q
    x=r*r+Q*Q+2*r*y*Q
    I=abs(z)*(r*r+C)/(h+d*x)/((1+x)**2-4*u*u*p*p*z*z)
    J=2*u*p*sqrt(1-u*u*p*p)/pi*((2*w/(1-v)**2)@I@w)
    return J,int(p*48),int(Q*48)
for alpha in [.5,2,3.6,4.5]:
    for tau,frac in [(0.,0),(.25,.9),(.6,.4),(1.5,.99),(8.,.05),(50.,.65)]:
        q=sqrt(alpha/(1+2*alpha))*frac
        s=integral(alpha,q,tau)
        j,i,k=compact(alpha,q,tau)
        t=sqrt(float(bound(48,i,k,2,2)))
        print(alpha,tau,frac,s,j,t)
        assert abs(s-j)<0.0002 and s<=t
from scipy.optimize import minimize
for a in [3.6,4.5,5.5]:
    m=minimize(lambda x:-integral(a,*x,K=72),[0.25,0.55],method='Nelder-Mead',tol=1e-9)
    print('local max',a,m.x,-m.fun,integral(a,*m.x,K=192),flush=True)
    assert abs(m.fun+integral(a,*m.x,K=192))<1e-8
    assert (-m.fun>1)==(a==5.5)
