import numpy as np
# ---------- tableaus ----------
def bs23():
    c=np.array([0,1/2,3/4,1.]); A=np.zeros((4,4))
    A[1,0]=1/2; A[2,1]=3/4; A[3,:3]=[2/9,1/3,4/9]
    b=np.array([2/9,1/3,4/9,0]); bh=np.array([7/24,1/4,1/3,1/8])
    return dict(c=c,A=A,b=b,bh=bh,p=3,ph=2,fsal=True)
def dopri5():
    c=np.array([0,1/5,3/10,4/5,8/9,1,1.]); A=np.zeros((7,7))
    A[1,:1]=[1/5]; A[2,:2]=[3/40,9/40]; A[3,:3]=[44/45,-56/15,32/9]
    A[4,:4]=[19372/6561,-25360/2187,64448/6561,-212/729]
    A[5,:5]=[9017/3168,-355/33,46732/5247,49/176,-5103/18656]
    A[6,:6]=[35/384,0,500/1113,125/192,-2187/6784,11/84]
    b=A[6].copy(); bh=np.array([5179/57600,0,7571/16695,393/640,-92097/339200,187/2100,1/40])
    P=np.array([[1,-8048581381/2820520608,8663915743/2820520608,-12715105075/11282082432],[0,0,0,0],
      [0,131558114200/32700410799,-68118460800/10900136933,87487479700/32700410799],
      [0,-1754552775/470086768,14199869525/1410260304,-10690763975/1880347072],
      [0,127303824393/49829197408,-318862633887/49829197408,701980252875/199316789632],
      [0,-282668133/205662961,2019193451/616988883,-1453857185/822651844],
      [0,40617522/29380423,-110615467/29380423,69997945/29380423]])
    return dict(c=c,A=A,b=b,bh=bh,p=5,ph=4,fsal=True,P=P)
def rk4():
    c=np.array([0,.5,.5,1]);A=np.zeros((4,4));A[1,0]=.5;A[2,1]=.5;A[3,2]=1
    return dict(c=c,A=A,b=np.array([1,2,2,1])/6,p=4)
def heun():
    c=np.array([0,1.]);A=np.zeros((2,2));A[1,0]=1
    return dict(c=c,A=A,b=np.array([.5,.5]),bh=np.array([1,0.]),p=2,ph=1)
def check_order_conditions(T):
    A,b,c=T['A'],T['b'],T['c']
    out=[abs(b.sum()-1),abs(b@c-1/2),abs(b@c**2-1/3),abs(b@A@c-1/6),abs(b@c**3-1/4),abs(b@(c*(A@c))-1/8),abs(b@A@c**2-1/12),abs(b@A@A@c-1/24)]
    return np.array(out), np.abs(A.sum(1)-c).max()
# ---------- stage derivative: M(t,x) Xdot = f(t,x) ----------
def make_rhs(prob):
    if 'M' in prob:
        return lambda t,x: np.linalg.solve(prob['M'](t,x), prob['f'](t,x))
    return prob['f']
def step(T,F,t,x,h,k1=None):
    A,c=T['A'],T['c']; s=len(c); K=np.zeros((s,len(x)))
    K[0]=F(t,x) if k1 is None else k1
    for i in range(1,s):
        K[i]=F(t+c[i]*h, x+h*A[i,:i]@K[:i])
    return K
def fixed(T,prob,h,t1):
    F=make_rhs(prob); t=prob['t0']; x=prob['x0'].copy(); n=int(round((t1-t)/h))
    for _ in range(n):
        K=step(T,F,t,x,h); x=x+h*T['b']@K; t+=h
    return x
def initial_step(F,t0,x0,p,atol,rtol):
    # Hairer, Norsett, Wanner I, Sec II.4
    sc=atol+np.abs(x0)*rtol; nrm=lambda v: np.sqrt(np.mean((v/sc)**2))
    f0=F(t0,x0); d0,d1=nrm(x0),nrm(f0)
    h0=1e-6 if (d0<1e-5 or d1<1e-5) else 0.01*d0/d1
    x1=x0+h0*f0; f1=F(t0+h0,x1); d2=nrm(f1-f0)/h0
    h1=max(1e-6,h0*1e-3) if max(d1,d2)<=1e-15 else (0.01/max(d1,d2))**(1/(p+1))
    return min(100*h0,h1)
def adaptive(T,prob,t1,rtol=1e-6,atol=1e-8,fac=0.9,tmin=0.2,tmax=5.,dense=None):
    F=make_rhs(prob); t=prob['t0']; x=prob['x0'].copy()
    p,ph=T['p'],T['ph']; e=1/(min(p,ph)+1)
    h=initial_step(F,t,x,p,atol,rtol); nf=2
    ts=[t]; xs=[x.copy()]; acc=rej=0; k1=F(t,x); nf+=1; rejected=False
    dout=[]  # dense output samples
    while t<t1:
        h=min(h,t1-t)
        K=step(T,F,t,x,h,k1); nf+=len(T['c'])-1
        xn=x+h*T['b']@K; err=h*(T['b']-T['bh'])@K
        sc=atol+np.maximum(np.abs(x),np.abs(xn))*rtol
        r=np.sqrt(np.mean((err/sc)**2))
        tau=(1/r)**e if r>0 else np.inf
        if r<=1:
            if T['fsal']: k1n=K[-1]
            else: k1n=F(t+h,xn); nf+=1
            if dense is not None:
                for th in dense['theta']:
                    dout.append((t+th*h, dense['f'](T,x,xn,k1,k1n,K,h,th)))
            t+=h; x=xn; k1=k1n; acc+=1; ts.append(t); xs.append(x.copy())
            h=h*max(tmin,min(fac*tau, 1. if rejected else tmax)); rejected=False
        else:
            rej+=1; rejected=True; h=h*max(tmin,fac*tau)
    return np.array(ts),np.array(xs),dict(nf=nf,acc=acc,rej=rej),dout
def hermite(T,xn,xn1,f0,f1,K,h,th):
    # q(t_n+th h)=q0+q1 th+q2 th^2+q3 th^3 (Exercise 5.6)
    q0=xn; q1=h*f0; q2=3*(xn1-xn)-h*(2*f0+f1); q3=-2*(xn1-xn)+h*(f0+f1)
    return q0+q1*th+q2*th**2+q3*th**3
def dopri_dense(T,xn,xn1,f0,f1,K,h,th):
    Q=K.T@T['P']; return xn+h*Q@np.array([th,th**2,th**3,th**4])
