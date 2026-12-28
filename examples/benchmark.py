import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import numpy as np
from invariant_check import InvariantMonitor
from scipy.integrate import solve_ivp

def chain(t,y):
    k=[100.,10.,1.,0.1]
    return [-k[0]*y[0],k[0]*y[0]-k[1]*y[1],k[1]*y[1]-k[2]*y[2],k[2]*y[2]-k[3]*y[3],k[3]*y[3]]
def hires(t,u):
    return [-1.71*u[0]+0.43*u[1]+8.32*u[2]+0.0007,1.71*u[0]-8.75*u[1],
    -10.03*u[2]+0.43*u[3]+0.035*u[4],1.12*u[1]+1.71*u[2]-1.12*u[3],
    -1.745*u[4]+0.43*u[5]+0.43*u[6],-280*u[5]*u[7]+1.71*u[3]-0.43*u[4]+0.43*u[6],
    280*u[5]*u[7]-1.81*u[6],-280*u[5]*u[7]+1.81*u[6]]
def seir(t,y):
    S,E,I,R=y; b,s,g=8.0,1.0,0.5
    return [-b*S*I,b*S*I-s*E,s*E-g*I,g*I]
def lv(t,y):
    x,yv=y; return [1.5*x-x*yv,-3.0*yv+x*yv]

MODELS=[
 ('Decay chain (chemical)',chain,(0,50),[1,0,0,0,0],[[1,1,1,1,1]],1e-4,1e-7),
 ('HIRES (chemical)',hires,(0,321.8122),[1,0,0,0,0,0,0,0.0057],[],1e-4,1e-7),
 ('SEIR (epidemic)',seir,(0,30),[0.99,0.005,0.005,0],[[1,1,1,1]],1e-3,1e-6),
 ('Lotka-Volterra (ecology)',lv,(0,10),[1.0,0.5],[],1e-4,1e-7),
]
out={}
for name,fun,(t0,t1),y0,inv,rtol,atol in MODELS:
    ref=solve_ivp(fun,(t0,t1),y0,method='BDF',rtol=1e-11,atol=1e-13).y[:,-1]
    out[name]={}
    for strat in ['none','reject','clip']:
        m=InvariantMonitor(invariants=inv,strategy=strat,rtol=rtol,atol=atol,pos_tol=1e-8)
        r=m.solve(fun,t0,t1,y0)
        out[name][strat]=dict(min_component=r['min_component'],
            max_invariant_drift=r['max_invariant_drift'],
            endpoint_error=float(np.max(np.abs(r['yend']-ref))),
            nfev=r['nfev'],violations=r['violations'],
            invariant_rejections=r['invariant_rejections'],
            accepted=r['accepted'],rejected=r['rejected'])
        print(name,strat,out[name][strat],flush=True)
json.dump(out,open(os.path.join(os.path.dirname(__file__),'results.json'),'w'),indent=1)
