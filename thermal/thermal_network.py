"""B02: proposed lumped thermal network, not a reproduction of Goyal FEM.
SI units. All conductances and capacities supplied explicitly; no fitted defaults."""
import math
def rhs(T, G, Ta, Tsky, p):
    # order: glazing, absorber, water, storage
    g,a,w,s=T
    C=p['capacity_J_K']; K=p['conductance_W_K']
    assert len(C)==4 and min(C)>0 and min(K.values())>=0
    assert min(*T,Ta,Tsky)>0 and G>=0
    q=[p['glass_solar_area_m2']*G,p['absorber_solar_area_m2']*G,0.,0.]
    solar=sum(q)
    for i,j,key in [(0,1,'ga'),(0,2,'gw'),(1,2,'aw'),(1,3,'as'),(2,3,'ws')]:
        flux=K[key]*(T[i]-T[j]);q[i]-=flux;q[j]+=flux
    rad=p['internal_radiation_area_emissivity_m2']*5.670374419e-8*(a**4-g**4)
    q[1]-=rad;q[0]+=rad
    losses=[K['ambient_glass']*(g-Ta)+p['sky_radiation_area_emissivity_m2']*5.670374419e-8*(g**4-Tsky**4),K['ambient_absorber']*(a-Ta),0.,K['ambient_storage']*(s-Ta)]
    q=[v-l for v,l in zip(q,losses)]
    return [v/c for v,c in zip(q,C)],solar,sum(losses)
def verify():
    # synthetic parameters solely for algebraic verification
    p={'capacity_J_K':[1000,2000,6279,3810.4],'conductance_W_K':{'ga':2,'gw':1,'aw':4,'as':3,'ws':1,'ambient_glass':2,'ambient_absorber':1,'ambient_storage':.5},'glass_solar_area_m2':.01,'absorber_solar_area_m2':.1,'internal_radiation_area_emissivity_m2':.08,'sky_radiation_area_emissivity_m2':.1}
    d,_,_=rhs([300]*4,0,300,300,p);assert max(map(abs,d))<1e-12
    d,Q,L=rhs([320,380,340,350],800,300,290,p)
    residual=sum(c*v for c,v in zip(p['capacity_J_K'],d))-(Q-L)
    assert abs(residual)<1e-10
    p['conductance_W_K'].update(ambient_glass=0,ambient_absorber=0,ambient_storage=0)
    p['sky_radiation_area_emissivity_m2']=0
    d,Q,L=rhs([300,400,320,350],0,300,300,p)
    assert abs(sum(c*v for c,v in zip(p['capacity_J_K'],d)))<1e-10
    print('PASS equilibrium; PASS open energy balance; PASS isolated energy conservation')
    print('Energy residual W:',residual)
    return residual
if __name__=='__main__':
    import json
    from pathlib import Path
    r=verify();o=Path('thermal/results/b02');o.mkdir(parents=True,exist_ok=True)
    (o/'verification.json').write_text(json.dumps({'status':'PASS','energy_residual_W':r,'scope':'synthetic algebraic tests only; no numerical integration or experimental validation'},indent=2))
