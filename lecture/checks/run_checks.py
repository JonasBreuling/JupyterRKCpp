import numpy as np, erk, problems as P
for name,T in [('BS23',erk.bs23()),('DOPRI5',erk.dopri5()),('RK4',erk.rk4())]:
    oc,cs=erk.check_order_conditions(T); print(name,'order-cond residuals',np.round(oc,14),'rowsum',cs)
    if 'bh' in T:
        Th=dict(T); Th['b']=T['bh']; print('  embedded',np.round(erk.check_order_conditions(Th)[0],14))
print('\n== fixed-step observed order (t1=1) ==')
probs={'dahlquist':P.dahlquist(),'prothero':P.prothero_robinson(-5.),'harmonic':P.harmonic(),'ghp':P.ghp(),
       'circular':P.circular_track(),'knife':P.knife_edge(),'lin_idx3':P.linear_index3()}
for tn,T in [('heun',erk.heun()),('BS23',erk.bs23()),('RK4',erk.rk4()),('DOPRI5',erk.dopri5())]:
    row=[]
    for pn,pr in probs.items():
        t1=1.; es=[]
        hs=[0.1,0.05,0.025] if tn!='DOPRI5' else [0.2,0.1,0.05]
        for h in hs: es.append(np.abs(erk.fixed(T,pr,h,t1)-pr['exact'](t1)).max())
        row.append(f"{pn}:{np.log2(es[1]/es[2]):.2f}")
    print(tn,T['p'],' '.join(row))
print('\n== adaptive: error vs tolerance (t1=2*pi) ==')
for tn,T in [('BS23',erk.bs23()),('DOPRI5',erk.dopri5())]:
    for pn,pr in probs.items():
        out=[]
        for tol in [1e-3,1e-6,1e-9]:
            ts,xs,st,_=erk.adaptive(T,pr,2*np.pi,rtol=tol,atol=tol)
            err=np.abs(xs[-1]-pr['exact'](ts[-1])).max()
            extra=''
            if 'lam' in pr: extra=f" lamerr={abs(pr['lam'](ts[-1],xs[-1])-pr['lam_ex'](ts[-1])):.1e}"
            if 'g' in pr: extra+=f" |g|={abs(pr['g'](xs[-1])):.1e}"
            if 'gam' in pr: extra+=f" |gam|={abs(pr['gam'](xs[-1])):.1e}"
            out.append(f"tol={tol:.0e}: err={err:.1e} nf={st['nf']} acc={st['acc']} rej={st['rej']}{extra}")
        print(tn,pn); [print('   ',o) for o in out]
print('\n== dense output ==')
pr=P.harmonic()
for tn,T,fn,pd in [('BS23+Hermite',erk.bs23(),erk.hermite,3),('DOPRI5+Hermite',erk.dopri5(),erk.hermite,3),('DOPRI5+cont.ext.',erk.dopri5(),erk.dopri_dense,4)]:
    for tol in [1e-4,1e-7]:
        _,_,_,d=erk.adaptive(T,pr,2*np.pi,rtol=tol,atol=tol,dense=dict(theta=np.linspace(0,1,11)[1:-1],f=fn))
        print(tn,tol,'max dense err',max(np.abs(x-pr['exact'](t)).max() for t,x in d))
# local dense error order with one step
for tn,T,fn in [('BS23 hermite',erk.bs23(),erk.hermite),('DOPRI5 hermite',erk.dopri5(),erk.hermite),('DOPRI5 context',erk.dopri5(),erk.dopri_dense)]:
    F=erk.make_rhs(pr); es=[]
    for h in [0.2,0.1]:
        K=erk.step(T,F,0.,pr['x0'],h); xn=pr['x0']+h*T['b']@K
        es.append(np.abs(fn(T,pr['x0'],xn,F(0,pr['x0']),F(h,xn),K,h,0.5)-pr['exact'](0.5*h)).max())
    print(tn,'local dense error order ~',np.log2(es[0]/es[1])-1)
