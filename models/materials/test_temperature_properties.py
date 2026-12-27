from temperature_properties import Material
import math
for s in ("CS","US","CG","UG"):
    m=Material(s)
    for prop,p in m.points.items():
        for t,v in p:
            assert math.isclose(m.value(prop,t),v,rel_tol=1e-12)
        for (a,u),(b,v) in zip(p,p[1:]):
            assert math.isclose(m.value(prop,(a+b)/2),(u+v)/2,rel_tol=1e-12)
        for t in (p[0][0]-1,p[-1][0]+1):
            try: m.value(prop,t)
            except ValueError: pass
            else: raise AssertionError("Extrapolation allowed")
    for t in (20,64.5,100,164.5,264.5):
        assert m.cvol(t)>0 and m.alpha(t)>0
    print(s,"PASS")
assert math.isclose(Material("US",scenario="identity").k(264.5),2.0542313333)
assert math.isclose(Material("CG",scenario="identity").k(664.5),1.591402338)
assert math.isclose(Material("CG",scenario="identity").cp(20),2392820/2228)
assert Material("CS",room_temperature=25).rho(25)==2796
print("Sensitivity scenarios PASS")
