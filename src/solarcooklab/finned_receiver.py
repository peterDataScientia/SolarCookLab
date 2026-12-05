"""Chord-weighted x-z finite-volume charging model for the Bhave–Kale receiver.

Separate PCM and aluminium enthalpy states; reduced dimensional approximation,
not a full 3D CFD model or fabrication design.
"""
from dataclasses import dataclass,asdict,replace
from math import pi,sqrt,asin,ceil,isfinite
import numpy as np
from scipy.sparse import coo_matrix,diags,bmat,csr_matrix
from scipy.integrate import solve_ivp
from .external_reference import salt_enthalpy_kJ_kg
from .external_reference_data import CHARGE,SALT_SOURCE
SIGMA=5.670374419e-8
R=.07
HEIGHT=.08
FIN_CENTERS=(-.04,-.02,0.,.02,.04)
FIN_WIDTHS=(.085,.115,.13,.115,.085)
FIN_THICKNESS=.003

@dataclass(frozen=True)
class ReceiverInputs:
    mesh_mm: float=5.
    max_step_s: float=30.
    fin_gap_mm: float=2.
    pcm_mass_kg: float=2.
    optical_fraction: float=.86*.90*.92
    bottom_h_W_m2K: float=8.
    side_U_W_m2K: float=2.
    top_U_W_m2K: float=2.
    absorber_emissivity: float=.9
    absorber_thickness_mm: float=1.5
    pot_mass_kg: float=.3
    contact_m2K_W: float=0.
    absorber_contact_m2K_W: float=0.
    fin_contact_m2K_W: float=0.
    probe_x_mm: float=10.
    liquid_vertical_multiplier: float=1.
    liquid_conductivity_ratio: float=1.
    optical_time_tilt: float=0.
    fins: bool=True
    limit_C: float=400.
    fin_thickness_mm: float=3.
    fin_spacing_mm: float=20.
    def __post_init__(self):
        values=[v for k,v in asdict(self).items() if k!="fins"]
        if not all(isfinite(v) for v in values): raise ValueError("Nonfinite receiver input")
        if not 2<=self.mesh_mm<=20 or not 1<=self.max_step_s<=120: raise ValueError("Mesh 2–20 mm; integration max step 1–120 s")
        if not .5<=self.fin_gap_mm<=10 or not .1<=self.pcm_mass_kg<=5: raise ValueError("Invalid fin clearance or PCM mass")
        if not 0<=self.optical_fraction<=1 or not 0<=self.absorber_emissivity<=1: raise ValueError("Invalid optical fractions")
        if not .25<=self.liquid_conductivity_ratio<=3.: raise ValueError('Liquid conductivity ratio 0.25–3')
        if not 1<=self.liquid_vertical_multiplier<=10 or abs(self.optical_time_tilt)>.4:
            raise ValueError("Liquid multiplier 1–10; optical time tilt −0.4 to 0.4")
        if not 2<=self.probe_x_mm<=18: raise ValueError("Probe x must be in nominal central gap (2–18 mm)")
        if not 1<=self.fin_thickness_mm<=5 or not 14<=self.fin_spacing_mm<=24:
            raise ValueError("Fin thickness 1–5 mm; centre spacing 14–24 mm")
        if self.fins:
            thickness=self.fin_thickness_mm/1000
            spacing=self.fin_spacing_mm/1000
            if not thickness/2 < self.probe_x_mm/1000 < spacing-thickness/2:
                raise ValueError("Requested probe must lie inside central inter-fin PCM gap")
            # Each rectangular fin must fit inside the circular cylinder over its full width.
            for i,w in zip(range(-2,3),FIN_WIDTHS):
                far=abs(i*spacing)+thickness/2
                if far>=R or w>=2*sqrt(R*R-far*far):
                    raise ValueError("Fin rectangle exceeds cylinder chord")
        if min(self.bottom_h_W_m2K,self.side_U_W_m2K,self.top_U_W_m2K,self.contact_m2K_W,self.absorber_contact_m2K_W,self.fin_contact_m2K_W)<0: raise ValueError("Negative loss or contact coefficient")
        if self.absorber_thickness_mm<=0 or self.pot_mass_kg<=0 or not 250<=self.limit_C<=500 or type(self.fins) is not bool: raise ValueError("Invalid metal capacity or temperature limit")

def _split(breaks,step):
    return np.concatenate([np.linspace(a,b,max(1,ceil((b-a)/step))+1)[:-1] for a,b in zip(breaks[:-1],breaks[1:])]+[np.array([breaks[-1]])])

def _primitive(x):
    return x*sqrt(max(0.,R*R-x*x))+R*R*asin(np.clip(x/R,-1,1))

def _chord(x):
    return 2*sqrt(max(0.,R*R-x*x))

def _salt_T(h):
    """Exact inverse of the continuous, piecewise-linear apparent enthalpy."""
    knots=np.array([110.,120.,210.,220.])
    hk=salt_enthalpy_kJ_kg(knots)
    idx=np.searchsorted(hk,h,side="right")
    t0=np.r_[0.,knots][idx];h0=np.r_[0.,hk][idx]
    cp=np.array([.75,4.1,1.4,12.,1.6])[idx]
    return t0+(h-h0)/cp

def mesh(u):
    """Nodes: PCM in every x-z cell, separate fin nodes where metal exists.
    Areas use the cylinder's integrated chord; unresolved y-end paths are lumped.
    """
    xbreak=[-R,R]
    thickness=u.fin_thickness_mm/1000
    spacing=u.fin_spacing_mm/1000
    centers=tuple(i*spacing for i in range(-2,3))
    if u.fins:
        xbreak+= [c+s*thickness/2 for c in centers for s in (-1,1)]
    xe=_split(sorted(xbreak),u.mesh_mm/1000)
    zb=[0,HEIGHT] if not u.fins else [0,u.fin_gap_mm/1000,HEIGHT]
    ze=_split(zb,u.mesh_mm/1000)
    xc=(xe[:-1]+xe[1:])/2;zc=(ze[:-1]+ze[1:])/2
    dx=np.diff(xe);dz=np.diff(ze)
    nx,nz=len(xc),len(zc)
    area=np.array([_primitive(b)-_primitive(a) for a,b in zip(xe[:-1],xe[1:])])
    fw=np.zeros(nx)
    if u.fins:
        for c,w in zip(centers,FIN_WIDTHS):
            fw[np.abs(xc-c)<thickness/2+1e-12]=w
    ma=np.outer(dz,area)
    metal=np.outer(dz,fw*dx)*(zc[:,None]>=u.fin_gap_mm/1000) if u.fins else np.zeros_like(ma)
    pcmvol=ma-metal
    if np.any(pcmvol<=0): raise ValueError("Fin geometry exceeds local cylinder volume")
    pcm_idx=np.arange(nz*nx).reshape(nz,nx)
    fin_idx=np.full((nz,nx),-1,dtype=int)
    fin_idx[metal>0]=np.arange(np.count_nonzero(metal))+pcm_idx.size
    n=pcm_idx.size+np.count_nonzero(metal)+2;bottom=n-2;top=n-1
    volumes=np.r_[pcmvol.ravel(),metal[metal>0]]
    mass=np.r_[pcmvol.ravel()*u.pcm_mass_kg/pcmvol.sum(),metal[metal>0]*2700.,
        pi*.08**2*u.absorber_thickness_mm/1000*7900.,u.pot_mass_kg]
    cp=np.r_[np.zeros(pcm_idx.size),np.full(np.count_nonzero(metal),896.),500.,896.]
    edges=[];vertical=[];conductive=[]
    def add(a,b,area,dist_a,dist_b,ka,kb,contact=0.):
        if area>1e-15:
            ra,rb=dist_a/ka,dist_b/kb
            g=area/(ra+rb+contact)
            edges.append((int(a),int(b),float(g)))
            if a<pcm_idx.size or b<pcm_idx.size:
                conductive.append((int(a),int(b),area,ra,rb,contact,g,float(a<pcm_idx.size),float(b<pcm_idx.size)))
    k=.8;al=167.;steel=16.
    fin_contact=u.contact_m2K_W+u.fin_contact_m2K_W
    # x faces: partition the shared chord into PCM/metal and remaining PCM paths.
    for j in range(nz):
        for l in range(nx-1):
            rr=l+1; ch=_chord(xe[rr]);wl=fw[l] if fin_idx[j,l]>=0 else 0.;wr=fw[rr] if fin_idx[j,rr]>=0 else 0.
            common=min(wl,wr);a=pcm_idx[j,l];b=pcm_idx[j,rr]
            dl,dr=dx[l]/2,dx[rr]/2
            add(a,b,(ch-max(wl,wr))*dz[j],dl,dr,k,k)
            if common: add(fin_idx[j,l],fin_idx[j,rr],common*dz[j],dl,dr,al,al)
            if wl>wr: add(fin_idx[j,l],b,(wl-wr)*dz[j],dl,dr,al,k,fin_contact)
            if wr>wl: add(a,fin_idx[j,rr],(wr-wl)*dz[j],dl,dr,k,al,fin_contact)
    # y-end transfer within each mixed fin strip, lumped through unresolved chord ends.
    for j,l in zip(*np.where(metal>0)):
        remaining=area[l]/dx[l]-fw[l]
        add(pcm_idx[j,l],fin_idx[j,l],2*dx[l]*dz[j],max(remaining/4,1e-6),fw[l]/4,k,al,fin_contact)
    # z interfaces; preserve the gap between fin tips and absorber.
    for j in range(nz-1):
        for l in range(nx):
            a,b=pcm_idx[j,l],pcm_idx[j+1,l];a0=metal[j,l]/dz[j];a1=metal[j+1,l]/dz[j+1]
            da,db=dz[j]/2,dz[j+1]/2
            pcm_face=area[l]-max(a0,a1)
            add(a,b,pcm_face,da,db,k,k)
            if pcm_face>1e-15: vertical.append((int(a),int(b),float(pcm_face/(da/k+db/k))))
            if a0 and a1: add(fin_idx[j,l],fin_idx[j+1,l],min(a0,a1),da,db,al,al)
            if a1>a0: add(a,fin_idx[j+1,l],a1-a0,da,db,k,al,fin_contact)
            if a0>a1: add(fin_idx[j,l],b,a0-a1,da,db,al,k,fin_contact)
    for l in range(nx):
        add(bottom,pcm_idx[0,l],area[l],u.absorber_thickness_mm/2000,dz[0]/2,steel,k,u.contact_m2K_W+u.absorber_contact_m2K_W)
        af=metal[-1,l]/dz[-1]
        add(pcm_idx[-1,l],top,area[l]-af,dz[-1]/2,.001,k,al,u.contact_m2K_W)
        if af: add(fin_idx[-1,l],top,af,dz[-1]/2,.001,al,al)
    a,b,g=np.array(edges).T;a=a.astype(int);b=b.astype(int)
    L=coo_matrix((np.r_[-g,-g,g,g],(np.r_[a,b,a,b],np.r_[a,b,b,a])),shape=(n,n)).tocsr()
    # Cylinder side area mapped to each x strip (both +/- y sides).
    arcs=2*R*np.diff(np.arcsin(np.clip(xe/R,-1,1)))
    side=np.zeros(n);side[:pcm_idx.size]=np.outer(dz,arcs).ravel()
    return dict(xe=xe,ze=ze,xc=xc,zc=zc,pcm_idx=pcm_idx,fin_idx=fin_idx,n=n,bottom=bottom,top=top,
        mass=mass,cp=cp,L=L,side=side,pcm_volume_m3=float(pcmvol.sum()),fin_volume_m3=float(metal.sum()),
        fin_mass_kg=float(metal.sum()*2700),pcmvol=pcmvol,metal=metal,vertical=np.asarray(vertical,float).reshape(-1,3),conductive=np.asarray(conductive,float).reshape(-1,9))

def _liquid_gate(T):
    """Smooth nominal melt-progress proxy and derivative; not measured phase fraction."""
    x=np.clip((T-210.)/10.,0.,1.)
    return x*x*(3-2*x),6*x*(1-x)/10.

def _vertical_extra(lower,upper,g,multiplier):
    """Conservative excess upward flux with analytic temperature derivatives.
    Enhancement requires molten/melting material on BOTH sides and unstable
    (lower hotter) stratification. No Rayleigh correlation or momentum solver.
    """
    fl,dl=_liquid_gate(lower);fu,du=_liquid_gate(upper)
    delta=np.maximum(lower-upper,0.)
    gate=delta**2/(1.+delta**2)
    h=delta*gate
    dh=gate+2*delta**2/(1.+delta**2)**2
    c=g*(multiplier-1.)
    return c*fl*fu*h,c*fu*(dl*h+fl*dh),c*fl*(du*h-fu*dh)

def _optical_profile(t,q,u):
    # Exact irradiance-weighted mean time for piecewise linear irradiance.
    dt=np.diff(t);total=np.sum(dt*(q[:-1]+q[1:])/2)
    moment=np.sum(dt*(t[:-1]*(q[:-1]+q[1:])/2+dt*(q[:-1]+2*q[1:])/6))
    center=float(moment/total) if total>0 else float(t[-1]/2)
    def fraction(sec): return u.optical_fraction*(1+u.optical_time_tilt*2*(sec-center)/t[-1])
    if min(fraction(0),fraction(t[-1]))<0 or max(fraction(0),fraction(t[-1]))>1:
        raise ValueError("Time-varying optical fraction leaves physical [0,1] range")
    return fraction

def _conductivity_correction(Ta,Tb,area,ra,rb,contact,g0,pa,pb,ratio):
    """Change only PCM half-cell resistance, keeping metal/contact unchanged."""
    fa,dfa=_liquid_gate(Ta);fb,dfb=_liquid_gate(Tb)
    ka=1+(ratio-1)*pa*fa;kb=1+(ratio-1)*pb*fb
    den=ra/ka+rb/kb+contact
    g=area/den
    ga=g/den*ra*(ratio-1)*pa*dfa/ka**2
    gb=g/den*rb*(ratio-1)*pb*dfb/kb**2
    delta=Ta-Tb
    return (g-g0)*delta,ga*delta+g-g0,gb*delta-(g-g0)

def solve(time_s,beam_W_m2,ambient_C,initial,u=ReceiverInputs(),*,absorber_boundary_C=None,pathway_step_s=None):
    t=np.asarray(time_s,float);q=np.asarray(beam_W_m2,float);amb=np.asarray(ambient_C,float)
    if t.ndim!=1 or len(t)<2 or q.shape!=t.shape or amb.shape!=t.shape or not np.isfinite([t,q,amb]).all() or t[0]!=0 or np.any(np.diff(t)<=0) or t[-1]>86400 or np.any(q<0): raise ValueError("Invalid charging profile")
    if np.any((amb<-40)|(amb>80)): raise ValueError("Ambient outside model range")
    start=np.asarray(initial,float)
    if start.shape!=(3,) or not np.isfinite(start).all() or np.any(start>=u.limit_C) or np.any(start<-40): raise ValueError("Initial absorber/lower/upper temperatures required")
    forced=absorber_boundary_C is not None
    if pathway_step_s is not None:
        if not forced: raise ValueError("Pathway audit requires prescribed absorber boundary")
        if not isfinite(pathway_step_s) or not 2 <= pathway_step_s <= 60:
            raise ValueError("Pathway quadrature coarse step must be 2–60 s")
    if forced:
        bc=np.asarray(absorber_boundary_C,float)
        if bc.shape!=t.shape or not np.isfinite(bc).all() or np.any(bc>=u.limit_C) or np.any(bc<-40) or abs(bc[0]-start[0])>1e-8:
            raise ValueError("Prescribed absorber profile must match time and initial state and remain below limit")
        if np.any(q!=0) or u.optical_time_tilt!=0: raise ValueError("Prescribed-boundary mode excludes solar input and optical ramps")
    m=mesh(u);n=m["n"];np_=m["pcm_idx"].size;mass=m["mass"];cp=m["cp"]
    bottom=m["bottom"]
    # The fixed absorber energy slot is not part of diagnostic storage.
    # It is held constant and the boundary value overrides decoded temperature.
    mask_dynamic=np.ones(n)
    if forced: mask_dynamic[bottom]=0.
    dynamic=diags(mask_dynamic)
    # Lower probe at 10 mm, upper at 60 mm. Lateral location unreported:
    # use x=10 mm midway between central and adjacent fins, symmetric plane.
    z=m["zc"];x=m["xc"]
    # Interpolate in x using pure-PCM columns in the central inter-fin gap.
    # Exclude mixed fin strips, whose PCM state represents unresolved chord ends.
    eligible=np.flatnonzero((x>u.fin_thickness_mm/2000)&(x<u.fin_spacing_mm/1000-u.fin_thickness_mm/2000))
    if not len(eligible): eligible=np.flatnonzero(~np.any(m["fin_idx"]>=0,axis=0))
    if not len(eligible): raise ValueError("No probe interpolation support")
    target_x=u.probe_x_mm/1000.
    probe_x=float(np.clip(target_x,x[eligible[0]],x[eligible[-1]]))
    # Coarse grids may not bracket the requested coordinate; report actual x.
    w=np.zeros(len(x))
    if len(eligible)==1: w[eligible[0]]=1.
    else:
        j=int(np.clip(np.searchsorted(x[eligible],probe_x),1,len(eligible)-1))
        l,r=eligible[j-1],eligible[j]
        w[r]=(probe_x-x[l])/(x[r]-x[l]);w[l]=1-w[r]
    profile=np.interp(z,[.01,.06],start[1:])
    T0=np.empty(n);T0[:np_]=np.repeat(profile,len(x))
    for j,l in zip(*np.where(m["fin_idx"]>=0)): T0[m["fin_idx"][j,l]]=profile[j]
    T0[m["bottom"]]=start[0];T0[m["top"]]=start[2]
    def encode(T):
        H=T*mass*cp
        H[:np_]=1000*mass[:np_]*salt_enthalpy_kJ_kg(T[:np_])
        return H
    def decode(E,sec):
        T=np.empty(n);T[:np_]=_salt_T(E[:np_]/(1000*mass[:np_]))
        T[np_:]=E[np_:]/(mass[np_:]*cp[np_:])
        if forced: T[bottom]=np.interp(sec,t,bc)
        return T
    E0=encode(T0);A=pi*.08**2
    optical=(lambda sec:0.) if forced else _optical_profile(t,q,u)
    va,vb,vg=m['vertical'].T;va=va.astype(int);vb=vb.astype(int)
    enhance=u.liquid_vertical_multiplier>1.
    variable_k=u.liquid_conductivity_ratio!=1.
    ca,cb,*cr=m['conductive'].T;ca=ca.astype(int);cb=cb.astype(int)
    def correction(T): return _conductivity_correction(T[ca],T[cb],*cr,u.liquid_conductivity_ratio)
    def rhs(sec,y):
        T=decode(y[:n],sec);ta=float(np.interp(sec,t,amb));I=float(np.interp(sec,t,q))*1.13
        gain=I*optical(sec)
        Tb=T[m["bottom"]];Tt=T[m["top"]]
        bot=A*(u.bottom_h_W_m2K*(Tb-ta)+SIGMA*u.absorber_emissivity*((Tb+273.15)**4-(ta+273.15)**4))
        side=u.side_U_W_m2K*m["side"]*(T-ta);top=u.top_U_W_m2K*A*(Tt-ta)
        heat=m["L"]@T-side;heat[m["bottom"]]+=gain-bot;heat[m["top"]]-=top
        if enhance:
            extra,_,_=_vertical_extra(T[va],T[vb],vg,u.liquid_vertical_multiplier)
            np.add.at(heat,va,-extra);np.add.at(heat,vb,extra)
        if variable_k:
            extra,_,_=correction(T)
            np.add.at(heat,ca,-extra);np.add.at(heat,cb,extra)
        if forced:
            # Remove the absorber equation and its exterior losses.
            # The net conductive flow into the remaining domain is the input.
            gain=-(heat[bottom]+bot)
            heat[bottom]=0.
            bot=0.
        return np.r_[heat,I,gain,bot,side.sum(),top]
    def cutoff(sec,y): return u.limit_C-np.max(decode(y[:n],sec))
    cutoff.terminal=True;cutoff.direction=-1
    # Analytic piecewise Jacobian: derivative of heat flux with respect to
    # enthalpy. One-sided derivative at cp knots, consistent with inverse.
    L=m["L"]
    hk=salt_enthalpy_kJ_kg(np.array([110.,120.,210.,220.]))
    cps=1000*np.array([.75,4.1,1.4,12.,1.6])
    side_coeff=u.side_U_W_m2K*m["side"]
    top_coeff=u.top_U_W_m2K*A
    def jac(sec,y):
        T=decode(y[:n],sec)
        inv=np.empty(n)
        inv[:np_]=1/(mass[:np_]*cps[np.searchsorted(hk,y[:np_]/(1000*mass[:np_]),side="right")])
        inv[np_:]=1/(mass[np_:]*cp[np_:])
        bot_coeff=A*(u.bottom_h_W_m2K+4*SIGMA*u.absorber_emissivity*(T[m["bottom"]]+273.15)**3)
        loss=side_coeff.copy()
        loss[m["bottom"]]+=bot_coeff
        loss[m["top"]]+=top_coeff
        JT=L-diags(loss)
        if enhance:
            _,da,db=_vertical_extra(T[va],T[vb],vg,u.liquid_vertical_multiplier)
            JT=JT+coo_matrix((np.r_[-da,-db,da,db],(np.r_[va,va,vb,vb],np.r_[va,vb,va,vb])),shape=(n,n)).tocsr()
        if variable_k:
            _,da,db=correction(T)
            JT=JT+coo_matrix((np.r_[-da,-db,da,db],(np.r_[ca,ca,cb,cb],np.r_[ca,cb,ca,cb])),shape=(n,n)).tocsr()
        if forced: inv[bottom]=0.
        J=JT@diags(inv)
        ledger=np.zeros((5,n))
        ledger[2,m["bottom"]]=bot_coeff*inv[m["bottom"]]
        ledger[3]=side_coeff*inv
        ledger[4,m["top"]]=top_coeff*inv[m["top"]]
        if forced:
            # External boundary flux is negative absorber conduction row;
            # exterior absorber losses are excluded and its state is fixed.
            ledger[1]=-J.getrow(bottom).toarray().ravel()
            ledger[2]=0.
            J=dynamic@J
        return bmat([[J,csr_matrix((n,5))],[csr_matrix(ledger),csr_matrix((5,5))]],format="csc")
    sol=solve_ivp(rhs,(0,float(t[-1])),np.r_[E0,np.zeros(5)],method="BDF",jac=jac,dense_output=True,
        rtol=2e-6,atol=.002,max_step=u.max_step_s,events=cutoff)
    if not sol.success: raise RuntimeError(sol.message)
    end=float(sol.t[-1]);out=np.unique(np.r_[np.arange(0,end,60.),t[t<=end],end])
    Y=sol.sol(out);T=np.column_stack([decode(v,sec) for v,sec in zip(Y[:n].T,out)]).T
    if not np.isfinite(Y).all() or not np.isfinite(T).all(): raise RuntimeError("Nonfinite receiver solution")
    pcm=T[:,:np_].reshape(-1,len(z),len(x))
    probe=pcm@w
    low=np.array([np.interp(.01,z,v) for v in probe]);high=np.array([np.interp(.06,z,v) for v in probe])
    stored=Y[:n].sum(axis=0)-E0.sum();saltgain=Y[:np_].sum(axis=0)-E0[:np_].sum()
    residual=Y[n+1]-Y[n+2:n+5].sum(axis=0)-stored
    hit=bool(len(sol.t_events[0]))
    crossed=np.flatnonzero(high>=220.)
    series=dict(time_s=out.tolist(),absorber_C=T[:,m["bottom"]].tolist(),lower_pcm_C=low.tolist(),upper_pcm_C=high.tolist(),
        pot_C=T[:,m["top"]].tolist(),pcm_min_C=pcm.min(axis=(1,2)).tolist(),pcm_max_C=pcm.max(axis=(1,2)).tolist(),
        pcm_mean_C=(pcm.reshape(len(out),-1)@mass[:np_]/u.pcm_mass_kg).tolist(),
        pcm_enthalpy_gain_J=saltgain.tolist(),total_stored_J=stored.tolist(),incident_J=Y[n].tolist(),absorbed_J=Y[n+1].tolist(),
        bottom_loss_J=Y[n+2].tolist(),side_loss_J=Y[n+3].tolist(),top_loss_J=Y[n+4].tolist(),energy_residual_J=residual.tolist())
    phase=np.clip((pcm.reshape(len(out),-1)-210.)/10.,0.,1.)
    series["mean_melt_progress_proxy"]=(phase@mass[:np_]/u.pcm_mass_kg).tolist()
    series["optical_fraction"]=[float(optical(sec)) for sec in out]
    series["extra_upward_heat_transfer_W"]=[float(_vertical_extra(v[va],v[vb],vg,u.liquid_vertical_multiplier)[0].sum()) if enhance else 0. for v in T]
    if forced:
        series["boundary_heat_J"]=series.pop("absorbed_J")
        series["domain_stored_J"]=series.pop("total_stored_J")
        for key in ("incident_J","bottom_loss_J","optical_fraction"): series.pop(key)
        # No solar-energy inference: boundary heat is calculated conductive input.
    last_fin=np.zeros((len(z),len(x)));mask=m["fin_idx"]>=0
    last_fin[mask]=T[-1,m["fin_idx"][mask]]
    result = {"inputs":asdict(u),"summary":{"boundary_mode":"prescribed_absorber" if forced else "solar_forward","duration_s":end,"termination":"temperature_limit" if hit else "schedule_end",
        "nodes":int(n),"pcm_nodes":int(np_),"fin_nodes":int(mask.sum()),"pcm_volume_m3":m["pcm_volume_m3"],"fin_volume_m3":m["fin_volume_m3"],
        "fin_mass_kg":m["fin_mass_kg"],"effective_pcm_density_kg_m3":u.pcm_mass_kg/m["pcm_volume_m3"],
        "probe_x_m":probe_x,"probe_target_x_m":target_x,"accepted_solver_steps":int(len(sol.t)-1),"upper_probe_first_sample_at_220_s":float(out[crossed[0]]) if len(crossed) else None,
        "max_abs_energy_residual_J":float(np.max(abs(residual))),"pcm_stored_kJ":float(saltgain[-1]/1000),
        "peak_temperature_C":float(T.max()),"final_melt_progress_proxy":series["mean_melt_progress_proxy"][-1],"peak_extra_upward_heat_transfer_W":max(series["extra_upward_heat_transfer_W"])},"series":series,
        "mesh":{"x_edges_m":m["xe"].tolist(),"z_edges_m":m["ze"].tolist(),"final_pcm_C":pcm[-1].tolist(),
                "final_fin_C":last_fin.tolist(),"fin_mask":mask.tolist()}}

    if pathway_step_s is not None:
        from .receiver_pathways import account
        result["pathways"] = account(m,u,sol,decode,end,t,amb,correction,
            lambda T: _vertical_extra(T[va],T[vb],vg,u.liquid_vertical_multiplier),pathway_step_s)
    return result

def experiment(name,u=ReceiverInputs(),*,prescribed_absorber=False,pathway_step_s=None):
    a=np.asarray(CHARGE[name],float)
    result=solve(a[:,0]*60,np.zeros(len(a)) if prescribed_absorber else a[:,-1],a[:,4],a[0,1:4],u,
        absorber_boundary_C=a[:,1] if prescribed_absorber else None,pathway_step_s=pathway_step_s)
    s=result["series"];ts=np.asarray(s["time_s"]);metrics={}
    rows=[]
    for j,field in enumerate(("absorber_C","lower_pcm_C","upper_pcm_C"),1):
        if prescribed_absorber and field=="absorber_C": continue
        valid=(a[:,0]>0)&(a[:,0]*60<=ts[-1]+1e-8)
        obs=a[valid,j];pred=np.interp(a[valid,0]*60,ts,s[field]);e=pred-obs
        metrics[field]={"matched":len(e),"total":len(a)-1,"rmse_C":float(np.sqrt(np.mean(e**2))) if len(e) else None,
            "bias_C":float(np.mean(e)) if len(e) else None}
        rows.extend({"field":field,"time_s":float(t*60),"measured_C":float(o),"predicted_C":float(p)} for t,o,p in zip(a[valid,0],obs,pred))
    result.update(name=name,source=SALT_SOURCE,observations=[dict(time_s=float(v[0]*60),absorber_C=float(v[1]),lower_pcm_C=float(v[2]),upper_pcm_C=float(v[3])) for v in a],
        metrics=metrics,matched=rows,validated=False)
    return result

FIELDS=("absorber_C","lower_pcm_C","upper_pcm_C")

def compare_resolution(cases):
    """Compare only the common time support (and disclose differing probe x)."""
    if not cases: raise ValueError("No resolution cases")
    end=min(c["summary"]["duration_s"] for c in cases)
    grid=np.unique(np.r_[np.arange(0,end,60.),end])
    ref=min(cases,key=lambda c:(c["inputs"]["mesh_mm"],c["inputs"]["max_step_s"]))
    def sample(c,field): return np.interp(grid,c["series"]["time_s"],c["series"][field])
    rows=[]
    for c in cases:
        s=c["summary"]
        row={"mesh_mm":c["inputs"]["mesh_mm"],"max_step_s":c["inputs"]["max_step_s"],**s,
             "common_duration_s":float(end),"reference_mesh_mm":ref["inputs"]["mesh_mm"],
             "reference_max_step_s":ref["inputs"]["max_step_s"],
             "same_probe_x":bool(abs(s["probe_x_m"]-ref["summary"]["probe_x_m"])<1e-10)}
        for field in FIELDS:
            values=sample(c,field);delta=values-sample(ref,field)
            row[field+"_common_final"]=float(values[-1])
            row[field+"_common_max_abs_difference"]=float(np.max(abs(delta)))
            row[field+"_common_rmse_difference"]=float(np.sqrt(np.mean(delta**2)))
        row["pcm_stored_common_kJ"]=float(sample(c,"pcm_enthalpy_gain_J")[-1]/1000)
        rows.append(row)
    return rows

def resolution_cases(u,base=None):
    return [base if base is not None and (mm,step)==(u.mesh_mm,u.max_step_s) else
        experiment("potatoes",replace(u,mesh_mm=mm,max_step_s=step))
        for mm,step in ((10.,30.),(5.,30.),(2.5,30.),(5.,15.))]

def benchmark():
    u=ReceiverInputs()
    cases={name:experiment(name,u) for name in CHARGE}
    convergence=compare_resolution(resolution_cases(u,cases["potatoes"]))
    return {"cases":cases,"convergence":convergence,"validated":False,
        "limitations":"Uncalibrated reduced x-z model; nominal cylinder, assumed fin clearance, lateral probes and boundary losses. Chord-integrated y dimension, no melt convection, no food or discharge prediction. Resolution differences evaluated over common support, not proof of convergence. Probe interpolation is clamped if coarse cells do not bracket target."}
