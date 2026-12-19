import sympy as sp
t=sp.symbols('t', real=True)
# Particle on circular track
om=sp.symbols('omega', positive=True)
phi=om*sp.sin(t)
x=sp.cos(phi); y=sp.sin(phi); u=sp.diff(x,t); v=sp.diff(y,t)
lam=-sp.diff(phi,t)**2; F=sp.diff(phi,t,2)
r=sp.sqrt(x**2+y**2)
res=[sp.diff(u,t)-(x*lam - y*F/r), sp.diff(v,t)-(y*lam + x*F/r), (x**2+y**2-1)/2]
print('circular track', [sp.simplify(e) for e in res])
# Knife edge
m,th,Om,al,g=sp.symbols('m theta Omega alpha g', positive=True)
ph=Om*t
yk=g*sp.sin(al)/(2*Om**2)*sp.sin(Om*t)**2
xk=g*sp.sin(al)/Om*(t/2-sp.sin(2*Om*t)/(4*Om))
lk=-2*m*g*sp.sin(al)*sp.sin(Om*t)
uk,vk,wk=sp.diff(xk,t),sp.diff(yk,t),sp.diff(ph,t)
res=[m*sp.diff(uk,t)-(-sp.cos(ph)*lk), m*sp.diff(vk,t)-(sp.sin(ph)*lk+m*g*sp.sin(al)), th*sp.diff(wk,t), vk*sp.sin(ph)-uk*sp.cos(ph)]
print('knife edge', [sp.simplify(sp.expand_trig(e)) for e in res])
# Gear-Hsu-Petzold
eta=sp.symbols('eta')
p1=sp.Function('p1')(t); p2=sp.Function('p2')(t)
x2=p1-sp.diff(p2,t); x1=p2-eta*t*x2
res=[sp.diff(x1,t)-(-(1+eta)*x2-eta*t*sp.diff(x2,t)+p1), x1+eta*t*x2-p2]
print('GHP', [sp.simplify(e) for e in res])
