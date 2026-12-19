import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigh
def osc(m=1.,k=1.):
    w=np.sqrt(k/m); return dict(t0=0.,t1=10.,x0=np.array([1.,0.]),f=lambda t,x: np.array([x[1],-k/m*x[0]]),
        exact=lambda t: np.array([np.cos(w*t),-w*np.sin(w*t)]))
def nonlin():
    return dict(t0=0.,t1=5.,x0=np.array([1.]),f=lambda t,x: -t*x**2,exact=lambda t: np.array([1/(1+t*t/2)]))
def kepler(e=0.5):
    def ex(t):
        E=brentq(lambda E: E-e*np.sin(E)-t, t-1-e, t+1+e); d=1-e*np.cos(E)
        return np.array([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E),-np.sin(E)/d,np.sqrt(1-e*e)*np.cos(E)/d])
    def f(t,x):
        r3=np.hypot(x[0],x[1])**3; return np.array([x[2],x[3],-x[0]/r3,-x[1]/r3])
    return dict(t0=0.,t1=6*np.pi,x0=ex(0.),f=f,exact=ex)
def arenstorf():
    mu=0.012277471; mu1=1-mu; x0=np.array([0.994,0,0,-2.00158510637908252240537862224]); T=17.0652165601579625588917206249
    def f(t,x):
        D1=((x[0]+mu)**2+x[1]**2)**1.5; D2=((x[0]-mu1)**2+x[1]**2)**1.5
        return np.array([x[2],x[3],x[0]+2*x[3]-mu1*(x[0]+mu)/D1-mu*(x[0]-mu1)/D2, x[1]-2*x[2]-mu1*x[1]/D1-mu*x[1]/D2])
    return dict(t0=0.,t1=T,x0=x0,f=f,exact=lambda t: x0 if abs(t-T)<1e-12 else None)
def vdp(mu=1.):
    f=lambda t,x: np.array([x[1],mu*(1-x[0]**2)*x[1]-x[0]])
    ref=solve_ivp(f,(0,20),[2,0],method='DOP853',rtol=1e-13,atol=1e-13).y[:,-1]
    return dict(t0=0.,t1=20.,x0=np.array([2.,0.]),f=f,exact=lambda t: ref)
def pr(lam):
    return dict(t0=0.,t1=10.,x0=np.array([0.]),f=lambda t,x: lam*(x-np.sin(t))+np.cos(t),exact=lambda t: np.array([np.sin(t)]))
def ghp(eta=0.5):
    ex=lambda t: np.array([np.cos(t)-2*eta*t*np.sin(t),2*np.sin(t)])
    return dict(t0=0.,t1=10.,x0=ex(0.),M=lambda t,x: np.array([[1.,eta*t],[0.,1.]]),
        f=lambda t,x: np.array([-(1+eta)*x[1]+np.sin(t),2*np.cos(t)]),exact=ex)
def bar(Ne=40,T=2.):
    n=Ne-1; l=1/Ne
    M=l/6*(4*np.eye(n)+np.eye(n,k=1)+np.eye(n,k=-1)); K=1/l*(2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1))
    s=np.arange(1,n+1)*l; q0=0.01*np.where(s<0.3,s/0.3,(1-s)/0.7)
    w2,Phi=eigh(K,M); w=np.sqrt(w2); m0=Phi.T@M@q0
    ex=lambda t: np.concatenate([Phi@(np.cos(w*t)*m0), Phi@(-w*np.sin(w*t)*m0)])
    Minv=np.linalg.inv(M)
    def f(t,x): return np.concatenate([x[n:], np.linalg.solve(M,-K@x[:n])])
    return dict(t0=0.,t1=T,x0=np.concatenate([q0,np.zeros(n)]),f=f,exact=ex,wmin=w.min(),wmax=w.max())
def dpend():
    m1=m2=l1=l2=1.; g=9.81
    def Mq(q):
        c=m2*l1*l2*np.cos(q[0]-q[1]); return np.array([[(m1+m2)*l1**2,c],[c,m2*l2**2]])
    def f(t,x):
        q,u=x[:2],x[2:]; s=m2*l1*l2*np.sin(q[0]-q[1])
        hh=np.array([-s*u[1]**2-(m1+m2)*g*l1*np.sin(q[0]), s*u[0]**2-m2*g*l2*np.sin(q[1])])
        return np.concatenate([u,np.linalg.solve(Mq(q),hh)])
    E=lambda x: 0.5*x[2:]@Mq(x[:2])@x[2:]-(m1+m2)*g*l1*np.cos(x[0])-m2*g*l2*np.cos(x[1])
    return dict(t0=0.,t1=20.,x0=np.array([2.,2.5,0,0]),f=f,E=E,exact=lambda t: None)
def saddle(M,W,h,zeta):
    nq,nl=W.shape; B=np.block([[M,-W],[-W.T,np.zeros((nl,nl))]]); return np.linalg.solve(B,np.concatenate([h,zeta]))
def particle(om=2*np.pi,ab=0.):
    def acc(t,x):
        q,u=x[:2],x[2:]; W=q.reshape(2,1); hh=-om*np.sin(t)/np.linalg.norm(q)*np.array([-q[1],q[0]])
        g=0.5*(q@q-1); gd=q@u; return saddle(np.eye(2),W,hh,np.array([u@u+2*ab*gd+ab*ab*g]))
    ex=lambda t: np.array([np.cos(om*np.sin(t)),np.sin(om*np.sin(t)),-np.sin(om*np.sin(t))*om*np.cos(t),np.cos(om*np.sin(t))*om*np.cos(t)])
    return dict(t0=0.,t1=20*np.pi,x0=ex(0.),f=lambda t,x: np.concatenate([x[2:],acc(t,x)[:2]]),exact=ex,
                lam=lambda t,x: acc(t,x)[2], lam_ex=lambda t: -(om*np.cos(t))**2, g=lambda x: 0.5*(x[:2]@x[:2]-1))
def knife(m=1.,th=1.,Om=1.,al=np.deg2rad(35),grav=9.81):
    c=grav*np.sin(al)
    def acc(x):
        ph,u,v,w=x[2],x[3],x[4],x[5]
        W=np.array([[-np.cos(ph)],[np.sin(ph)],[0.]]); hh=np.array([0,m*c,0]); z=np.array([w*(u*np.sin(ph)+v*np.cos(ph))])
        return saddle(np.diag([m,m,th]),W,hh,z)
    ex=lambda t: np.array([c/Om*(t/2-np.sin(2*Om*t)/(4*Om)),c/(2*Om**2)*np.sin(Om*t)**2,Om*t,c/Om*np.sin(Om*t)**2,c/Om*np.sin(Om*t)*np.cos(Om*t),Om])
    return dict(t0=0.,t1=4*np.pi,x0=ex(0.),f=lambda t,x: np.concatenate([x[3:],acc(x)[:3]]),exact=ex,
                lam=lambda t,x: acc(x)[3], lam_ex=lambda t: -2*m*c*np.sin(Om*t), gam=lambda x: x[4]*np.sin(x[2])-x[3]*np.cos(x[2]))
