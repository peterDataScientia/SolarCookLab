import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
from solar_box_model import SolarBoxCookerModel
weather=SolarBoxCookerModel().weather

def simulate(k=2.5,rho=2700,cp=600,m=15,n=40,f=.2,fn=.2):
    A=.16; Cf=8372.; h=7.; H=5.04; hvf=55.; hp=192500.; L=m/(rho*A); dx=L/n; C=m*cp/n; G=k*A/dx
    hs=1/(1/hp+dx/(2*k)); gn=fn*A/(1/hp+dx/(2*k)+1/hvf)
    M=np.array([[h+H,-h*f,-h*(1-f)],[-h,h+hvf,0],[-h,0,h+hs]])
    def conduction(T):
        q=G*np.diff(T); d=np.zeros(n); d[:-1]+=q; d[1:]-=q; return d
    def day(t,y):
        T=y[:n]; Tf=y[n]; I,Ta=weather(t); air,tv,tp=np.linalg.solve(M,[H*Ta,I+hvf*Tf,I+hs*T[0]])
        d=conduction(T); d[0]+=hs*(1-f)*A*(tp-T[0]); qw=hvf*f*A*(tv-Tf)
        return np.r_[d/C,qw/Cf,A*(I-H*(air-Ta))]
    def boil(t,y): return y[n]-100
    boil.direction=1
    def sparsity(extra):
        S=lil_matrix((n+extra,n+extra),dtype=int)
        for i in range(n):
            S[i,max(0,i-1):min(n,i+2)]=1
        S[0,n]=1; S[n,0]=1; S[n,n]=1
        if extra==2: S[n+1,0]=1; S[n+1,n]=1
        return S.tocsr()
    s=solve_ivp(day,[0,36000],np.r_[np.full(n+1,34.1022),0.],method='BDF',rtol=1e-8,atol=1e-8,max_step=60,events=boil,dense_output=True,jac_sparsity=sparsity(2))
    assert s.success
    ts=np.arange(0,36001,30); yy=s.sol(ts); i=np.argmax(yy[:n].mean(axis=0)); T=yy[:n,i]; peak=T.mean()
    err=np.max(np.abs(C*(yy[:n]-34.1022).sum(axis=0)+Cf*(yy[n]-34.1022)-yy[n+1]))
    def discharge(t,y):
        d=conduction(y[:n]); q=gn*(y[0]-y[n]); d[0]-=q; return np.r_[d/C,q/Cf]
    z=solve_ivp(discharge,[0,36000],np.r_[T,25.],method='BDF',rtol=1e-8,atol=1e-8,max_step=60,events=boil,jac_sparsity=sparsity(1))
    assert z.success
    en=C*z.y[:n].sum(axis=0)+Cf*z.y[n]; ne=np.max(np.abs(en-en[0]))
    return dict(n=n,k=k,thickness_m=L,day_min=s.t_events[0][0]/60 if len(s.t_events[0]) else np.inf,peak_mean_C=peak,peak_gradient_C=np.ptp(T),night_min=z.t_events[0][0]/60 if len(z.t_events[0]) else np.inf,day_energy_residual_J=err,night_energy_residual_J=ne)
