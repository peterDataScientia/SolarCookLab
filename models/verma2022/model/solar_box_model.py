from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

@dataclass
class SolarBoxCookerModel:
    area: float = .16
    water_cp: float = 4186.
    h: float = 7.
    hvf: float = 55.
    hp: float = 192500.
    H: float = 5.04
    initial_temperature: float = 34.1022
    night_initial_temperature: float = 25.
    solar_amplitudes: tuple = (866.7,76.74,29.8,66.33,86.23)
    solar_frequencies: tuple = (6.172e-5,2.135e-4,4.707e-4,6.284e-4,6.01e-4)
    solar_phases: tuple = (.9909,-1.324,-2.212,1.087,-1.52)
    ambient_amplitudes: tuple = (55.04,21.38,17.93,15.35,.2031)
    ambient_frequencies: tuple = (7.115e-5,1.43e-4,3.151e-4,3.311e-4,5.696e-4)
    ambient_phases: tuple = (.3888,2.301,2.771,5.658,4.579)
    def weather(self,t):
        return tuple(float(np.dot(a,np.sin(np.asarray(w)*t+p))) for a,w,p in [(self.solar_amplitudes,self.solar_frequencies,self.solar_phases),(self.ambient_amplitudes,self.ambient_frequencies,self.ambient_phases)])
    def simulate(self,storage_mass=15,specific_heat=600,water_mass=2,fday=.2,fnight=.2):
        if min(storage_mass,specific_heat,water_mass)<=0 or not (0<fday<1 and 0<fnight<=1):
            raise ValueError('Positive masses and Cp; 0 < fday < 1; 0 < fnight <= 1 required')
        Cs=storage_mass*specific_heat; Cf=water_mass*self.water_cp
        h,H,hvf,hp,A=self.h,self.H,self.hvf,self.hp,self.area
        M=np.array([[h+H,-h*fday,-h*(1-fday)],[-h,h+hvf,0],[-h,0,h+hp]])
        def rhs(t,y):
            Ts,Tf=y; I,Ta=self.weather(t)
            air,tv,tp=np.linalg.solve(M,[H*Ta,I+hvf*Tf,I+hp*Ts])
            return [hp*(1-fday)*A*(tp-Ts)/Cs,hvf*fday*A*(tv-Tf)/Cf]
        def event(t,y): return y[1]-100
        event.direction=1
        s=solve_ivp(rhs,[0,36000],[self.initial_temperature]*2,events=event,dense_output=True,rtol=1e-9,atol=1e-9,max_step=60)
        if not s.success: raise RuntimeError(s.message)
        ts=np.arange(0,36001,60); ys=s.sol(ts); k=np.argmax(ys[0]); opt=minimize_scalar(lambda t:-s.sol(t)[0],bounds=(max(0,ts[k]-60),min(36000,ts[k]+60)),method='bounded')
        peak=-opt.fun; Tn=self.night_initial_temperature; mu=1/Cf+1/Cs; lam=hp*hvf/(hp+hvf)*fnight*A
        z=(100-Tn)*Cf*mu/(peak-Tn) if peak>Tn else np.inf
        night=-np.log1p(-z)/(lam*mu)/60 if 0<=z<1 else np.inf
        nt=np.arange(0,36001,60); e=np.exp(-lam*mu*nt); nf=Tn+(peak-Tn)*(1-e)/(Cf*mu); ns=nf+(peak-Tn)*e
        return dict(day_cooking_min=float(s.t_events[0][0]/60) if len(s.t_events[0]) else np.inf,peak_storage_C=float(peak),night_cooking_min=float(night),stored_energy_J=float(Cs*(peak-self.initial_temperature)),day_time_s=ts,day_storage_C=ys[0],day_water_C=ys[1],night_time_s=nt,night_storage_C=ns,night_water_C=nf)
