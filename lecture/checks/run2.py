import numpy as np, erk, problems2 as P
def run(T,pr,tol,ab=None):
    pr=dict(pr); pr['t0']=pr['t0']
    ts,xs,st,_=erk.adaptive(T,pr,pr['t1'],rtol=tol,atol=tol)
    xe=pr['exact'](ts[-1]); info=''
    if xe is not None: info=f"err={np.abs(xs[-1]-xe).max():.1e}"
    if 'E' in pr: info=f"Edrift={max(abs(pr['E'](x)-pr['E'](pr['x0'])) for x in xs):.1e}"
    if 'lam' in pr: info+=f" lam={max(abs(pr['lam'](t,x)-pr['lam_ex'](t)) for t,x in zip(ts,xs)):.1e}"
    if 'g' in pr: info+=f" |g|={abs(pr['g'](xs[-1])):.1e} errq={max(np.linalg.norm(x[:2]-pr['exact'](t)[:2]) for t,x in zip(ts,xs)):.1e}"
    if 'gam' in pr: info+=f" |gam|={abs(pr['gam'](xs[-1])):.1e}"
    return f"{info} nf={st['nf']} acc={st['acc']} rej={st['rej']}"
probs=[('osc',P.osc()),('osc k4',P.osc(1,4)),('nonlin',P.nonlin()),('kepler',P.kepler()),('arenstorf',P.arenstorf()),('vdp',P.vdp()),
       ('pr10',P.pr(-10.)),('pr1000',P.pr(-1000.)),('ghp',P.ghp()),('bar',P.bar()),('dpend',P.dpend()),('particle',P.particle()),('particle B10',P.particle(ab=10.)),('knife',P.knife())]
for nm,pr in probs:
    for tn,T in [('ode23',erk.bs23()),('ode45',erk.dopri5())]:
        print(f"{nm:13s} {tn}", run(T,pr,1e-6))
b=P.bar(); print('bar w', b['wmin'], b['wmax'])
