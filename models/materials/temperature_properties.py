"""Piecewise-linear SI properties; original data preserved."""
import csv
from pathlib import Path
from bisect import bisect_right
DEFAULT = Path(__file__).resolve().parents[2] / "materials/origin-extracted/master/thermophysical_master_v0.4.0.csv"
class Material:
    def __init__(self, sample, path=DEFAULT, scenario="original", room_temperature=20.0):
        if sample not in ("CS","US","CG","UG"):
            raise ValueError("Unknown sample")
        if scenario not in ("original","identity"):
            raise ValueError("Unknown scenario")
        if not room_temperature < 64.5:
            raise ValueError("Room temperature must be below 64.5 C")
        with open(path, newline="", encoding="utf-8-sig") as f:
            rows=[r for r in csv.DictReader(f) if r["sample"]==sample]
        self.points={}
        for prop in ("k","cp","rho"):
            points=[]
            for r in rows:
                v=r[prop+"_SI_candidate"]
                if not v: continue
                t=float(r["temperature_C"])
                v=float(v)
                if scenario=="identity":
                    if prop=="k" and "K_IDENTITY_DISCREPANCY" in r["qc_flags"]:
                        v=float(r["alpha_SI_candidate"])*float(r["cvol_SI_candidate"])
                    if prop=="cp" and "CVOL_IDENTITY_DISCREPANCY" in r["qc_flags"]:
                        v=float(r["cvol_SI_candidate"])/float(r["rho_SI_candidate"])
                if prop=="rho" and t==20: t=room_temperature
                points.append((t,v))
            self.points[prop]=sorted(points)
    def value(self, prop, T):
        p=self.points[prop]
        if not p[0][0]<=T<=p[-1][0]:
            raise ValueError("Temperature outside available range")
        i=bisect_right([x[0] for x in p],T)
        if i==len(p): return p[-1][1]
        a,b=p[i-1],p[i]
        return a[1]+(b[1]-a[1])*(T-a[0])/(b[0]-a[0])
    def k(self,T): return self.value("k",T)
    def cp(self,T): return self.value("cp",T)
    def rho(self,T): return self.value("rho",T)
    def cvol(self,T): return self.rho(T)*self.cp(T)
    def alpha(self,T): return self.k(T)/self.cvol(T)
