import numpy as np, erk, problems as P
from fractions import Fraction as Fr
# exact order conditions with fractions
c=[Fr(0),Fr(1,2),Fr(3,4),Fr(1)]
A=[[0,0,0,0],[Fr(1,2),0,0,0],[0,Fr(3,4),0,0],[Fr(2,9),Fr(1,3),Fr(4,9),0]]
b=[Fr(2,9),Fr(1,3),Fr(4,9),Fr(0)]; bh=[Fr(7,24),Fr(1,4),Fr(1,3),Fr(1,8)]
Ac=[sum(A[i][j]*c[j] for j in range(4)) for i in range(4)]
Ac2=[sum(A[i][j]*c[j]**2 for j in range(4)) for i in range(4)]
AAc=[sum(A[i][j]*Ac[j] for j in range(4)) for i in range(4)]
print('Ac',Ac,'Ac2',Ac2,'AAc',AAc)
for nm,w in [('b',b),('bh',bh)]:
    d=lambda v: sum(wi*vi for wi,vi in zip(w,v))
    print(nm,[d([1]*4),d(c),d([x**2 for x in c]),d(Ac),d([x**3 for x in c]),d([ci*a for ci,a in zip(c,Ac)]),d(Ac2),d(AAc)])
T=erk.bs23(); Th=dict(T); Th['b']=T['bh']
probs={'dahlquist':P.dahlquist(),'prothero':P.prothero_robinson(-5.),'harmonic':P.harmonic(),'ghp':P.ghp(),
       'circular':P.circular_track(),'knife':P.knife_edge(),'lin':P.linear_index3()}
for pn,pr in probs.items():
    r=[]
    for TT in (T,Th):
        hs=[0.02,0.01] if pn=='circular' else [0.05,0.025]
        es=[np.abs(erk.fixed(TT,pr,h,1.)-pr['exact'](1.)).max() for h in hs]
        r.append(np.log2(es[0]/es[1]))
    out=[]
    for tol in [1e-3,1e-6,1e-9]:
        ts,xs,st,d=erk.adaptive(T,pr,2*np.pi,rtol=tol,atol=tol,tmax=5.,dense=dict(theta=np.linspace(0,1,6)[1:-1],f=erk.hermite))
        e=np.abs(xs[-1]-pr['exact'](ts[-1])).max(); ed=max(np.abs(x-pr['exact'](t)).max() for t,x in d)
        out.append(f"{e:.1e}/{ed:.1e}/{st['nf']}/{st['acc']}/{st['rej']}")
    print(f"{pn:10s} p={r[0]:.2f} ph={r[1]:.2f} ", ' | '.join(out))
