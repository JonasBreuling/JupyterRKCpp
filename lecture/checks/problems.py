import numpy as np
def dahlquist(lam=-1.):
    return dict(t0=0.,x0=np.array([1.]),f=lambda t,x: lam*x, exact=lambda t: np.array([np.exp(lam*t)]))
def prothero_robinson(lam=-20.):
    ph=lambda t: np.arctan(2*t); dph=lambda t: 2/(1+4*t**2)
    return dict(t0=0.,x0=np.array([0.]),f=lambda t,x: lam*(x-ph(t))+dph(t), exact=lambda t: np.array([ph(t)]))
def harmonic(m=2.,k=3.,q0=1.,u0=0.):
    w=np.sqrt(k/m)
    return dict(t0=0.,x0=np.array([q0,u0]),M=lambda t,x: np.diag([1.,m]),f=lambda t,x: np.array([x[1],-k*x[0]]),
        exact=lambda t: np.array([q0*np.cos(w*t)+u0/w*np.sin(w*t), -q0*w*np.sin(w*t)+u0*np.cos(w*t)]))
def ghp(eta=1.):
    # Gear-Hsu-Petzold underlying ODE as time-dependent mass matrix system
    p1=np.sin; dp1=np.cos; p2=np.cos; dp2=lambda t:-np.sin(t); ddp2=lambda t:-np.cos(t)
    ex=lambda t: np.array([p2(t)-eta*t*(p1(t)-dp2(t)), p1(t)-dp2(t)])
    return dict(t0=0.,x0=ex(0.),M=lambda t,x: np.array([[1.,eta*t],[0.,1.]]),
        f=lambda t,x: np.array([-(1+eta)*x[1]+p1(t), dp1(t)-ddp2(t)]), exact=ex)
def circular_track(om=2*np.pi):
    phi=lambda t: om*np.sin(t); dphi=lambda t: om*np.cos(t); ddphi=lambda t: -om*np.sin(t)
    def ex(t):
        p,dp=phi(t),dphi(t)
        return np.array([np.cos(p),np.sin(p),-np.sin(p)*dp,np.cos(p)*dp])
    lam_ex=lambda t: -dphi(t)**2
    def solve(t,x):
        qx,qy,u,v=x; F=ddphi(t); r=np.hypot(qx,qy)
        f=np.array([-qy*F/r, qx*F/r]); W=np.array([[qx],[qy]]); zeta=u*u+v*v
        B=np.block([[np.eye(2),-W],[W.T,np.zeros((1,1))]])
        sol=np.linalg.solve(B,np.concatenate([f,[-zeta]]))
        return sol[:2],sol[2]
    F=lambda t,x: np.concatenate([x[2:],solve(t,x)[0]])
    return dict(t0=0.,x0=ex(0.),f=F,exact=ex,lam=lambda t,x: solve(t,x)[1],lam_ex=lam_ex,
                g=lambda x: 0.5*(x[0]**2+x[1]**2-1), gd=lambda x: x[0]*x[2]+x[1]*x[3])
def knife_edge(m=1.,th=1.,Om=1.,al=np.deg2rad(35),g=9.81):
    s=g*np.sin(al)
    def ex(t):
        return np.array([s/Om*(t/2-np.sin(2*Om*t)/(4*Om)), s/(2*Om**2)*np.sin(Om*t)**2, Om*t,
                         s/Om*np.sin(Om*t)**2, s/Om*np.sin(Om*t)*np.cos(Om*t), Om])
    lam_ex=lambda t: -2*m*s*np.sin(Om*t)
    def solve(t,x):
        q=x[:3]; u=x[3:]; ph=q[2]
        Mm=np.diag([m,m,th]); f=np.array([0.,m*s,0.]); w=np.array([[-np.cos(ph)],[np.sin(ph)],[0.]])
        wd=np.array([np.sin(ph),np.cos(ph),0.])*u[2]
        B=np.block([[Mm,-w],[w.T,np.zeros((1,1))]])
        sol=np.linalg.solve(B,np.concatenate([f,[-wd@u]]))
        return sol[:3],sol[3]
    F=lambda t,x: np.concatenate([x[3:],solve(t,x)[0]])
    return dict(t0=0.,x0=ex(0.),f=F,exact=ex,lam=lambda t,x: solve(t,x)[1],lam_ex=lam_ex,
                gam=lambda x: x[4]*np.sin(x[2])-x[3]*np.cos(x[2]))
def linear_index3(C=np.array([[1.],[2.]])):
    # Example 2.11: q'=u, u'=C lam, 0=C^T q - z(t), z=sin t
    z=np.sin; dz=np.cos; ddz=lambda t:-np.sin(t)
    CtCi=np.linalg.inv(C.T@C); q0=np.array([0.3,-0.1]); q0=q0-C@CtCi@(C.T@q0)  # C^T q0 = z(0)=0
    u0=C@CtCi@np.array([dz(0.)])
    ex=lambda t: np.concatenate([C@CtCi@np.array([z(t)-z(0)])+q0, C@CtCi@np.array([dz(t)-dz(0)])+u0])
    def solve(t,x):
        B=np.block([[np.eye(2),-C],[C.T,np.zeros((1,1))]])
        sol=np.linalg.solve(B,np.concatenate([np.zeros(2),[ddz(t)]]))
        return sol[:2],sol[2]
    F=lambda t,x: np.concatenate([x[2:],solve(t,x)[0]])
    return dict(t0=0.,x0=ex(0.),f=F,exact=ex,lam_ex=lambda t: (CtCi@np.array([ddz(t)]))[0],lam=lambda t,x: solve(t,x)[1],
                g=lambda x: (C.T@x[:2])[0])
