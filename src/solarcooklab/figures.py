"""Publication figures using the released Figentra package; data unchanged."""
from io import BytesIO
from zipfile import ZipFile,ZIP_DEFLATED
from math import radians,cos,sin
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle,Polygon
from matplotlib.lines import Line2D
from figentra import style_context,style_axes,legend_bold

COLORS={"cover_C":"#287F68","storage_C":"#8C4C24","absorber_C":"#B43D32","water_C":"#1463A3","pot_C":"#7852A0","air_C":"#D18420",
        "glass_C":"#138B86","outer_glass_C":"#547B94","insulation_C":"#79634D",
        "ambient_C":"#53606C"}
LABELS={"cover_C":"Cover (mean)","storage_C":"Storage (mean)","absorber_C":"Absorber","water_C":"Water","pot_C":"Pot","air_C":"Cavity air",
        "glass_C":"Inner glazing","outer_glass_C":"Outer glazing","insulation_C":"Insulation","ambient_C":"Ambient"}


def _figure(size=(130,100)):
    return Figure(figsize=tuple(v/25.4 for v in size),facecolor="white",layout="constrained")


def temperatures(frame, time="time_s", hours=False):
    with style_context():
        fig=_figure((180,125)); ax=fig.subplots()
        for name in COLORS:
            if name in frame:
                ax.plot(frame[time]/(3600 if hours else 60),frame[name],color=COLORS[name],
                        lw=2.1,ls="--" if name=="ambient_C" else "-",label=LABELS[name])
        style_axes(ax,xlabel="Elapsed time [h]" if hours else "Elapsed time [min]",ylabel="Temperature [°C]")
        legend_bold(ax,ncol=2,loc="upper left",bbox_to_anchor=(0,1.19))
        return fig


def radiation_bars(power):
    with style_context():
        fig=_figure((145,100)); ax=fig.subplots()
        labels=["Direct","Diffuse","Reflected"]
        vals=[power[k] for k in ("direct_aperture_W","diffuse_aperture_W","reflected_aperture_W")]
        bars=ax.barh(labels,vals,color=["#D29429","#4295AD","#45816C"],height=.56)
        ax.bar_label(bars,fmt="%.1f",padding=5,fontsize=11,fontweight="bold")
        ax.set_xlim(0,max(max(vals)*1.20,1)); ax.invert_yaxis()
        style_axes(ax,xlabel="Incident aperture power [W]",ylabel="")
        return fig


def gap_plot(frame, column, ylabel):
    with style_context():
        fig=_figure(); ax=fig.subplots()
        ax.plot(frame["time_s"]/60,frame[column],color="#1463A3",lw=2)
        style_axes(ax,xlabel="Elapsed time [min]",ylabel=ylabel)
        return fig


def optimization_map(frame, objective):
    with style_context():
        fig=_figure((165,110)); ax=fig.subplots()
        energy=objective.endswith("_J")
        values=frame["score"]/(1000 if energy else 1)
        sc=ax.scatter(frame["rear_azimuth_deg"],frame["angle_deg"],c=values,cmap="viridis",s=26,edgecolors="none")
        cb=fig.colorbar(sc,ax=ax,pad=.035)
        cb.set_label("Aperture energy [kJ]" if energy else "Aperture power [W]",fontsize=12,fontweight="bold")
        cb.ax.tick_params(labelsize=10)
        style_axes(ax,xlabel="Rear azimuth [°]",ylabel="Reflector tilt [°]")
        return fig


def glazing_plot(rows):
    with style_context():
        fig=_figure((175,110)); ax=fig.subplots()
        labels=[f"{r['air_gap_mm']:g} mm" if r["glazing_layers"]==2 else "Single" for r in rows]
        # If any candidate does not boil, plot final temperature, not invented boiling times.
        all_boil=all(r["boiling_reached"] for r in rows)
        loaded=all(r["water_final_C"] is not None for r in rows)
        values=[r["boiling_time_s"]/60 if all_boil else r["water_final_C"] if loaded else r["absorber_final_C"] for r in rows]
        bars=ax.barh(labels,values,color=["#15816B" if r["within_gap_screening"] else "#A4AAB2" for r in rows])
        ax.bar_label(bars,fmt="%.1f",padding=4,fontsize=10)
        ax.set_xlim(min(0,min(values)*1.17),max(max(values)*1.17,1)); ax.invert_yaxis()
        style_axes(ax,xlabel="Time to threshold [min]" if all_boil else "Final water temperature [°C]" if loaded else "Final absorber temperature [°C]",ylabel="Glazing")
        legend_bold(ax,handles=[Line2D([0],[0],color="#15816B",lw=6,label="Passes gap screening"),Line2D([0],[0],color="#A4AAB2",lw=6,label="Exploratory")],loc="upper left",bbox_to_anchor=(0,1.17),ncol=2)
        return fig


def engineering_sheet(d):
    """Analytic orthographic mid-plane section and plan of current CAD primitives.

    Actual dimensions and reflector cross section; no hardware not in geometry.
    """
    with style_context():
        fig=_figure((245,170))
        gs=fig.add_gridspec(2,2,height_ratios=[4,1.05],width_ratios=[1.25,1])
        ax=fig.add_subplot(gs[0,0]); plan=fig.add_subplot(gs[0,1]); notes=fig.add_subplot(gs[1,:])
        ink="#233749"; ins="#E1C69D"; glass="#81C9E0"; metal="#B2C2D3"; plate="#273A4A"
        l,w,h,t=d.length,d.width,d.height,d.insulation
        L,W,H=d.outer_dimensions_mm
        top=h+d.glazing_height_mm
        rad=radians(d.reflector_angle); hinge=w/2+t+d.reflector_thickness
        def block(a,x,y,dx,dy,fill,hatch=None):
            a.add_patch(Rectangle((x,y),dx,dy,facecolor=fill,edgecolor=ink,linewidth=.8,hatch=hatch))
        # Y-Z section through x=0; actual floor, walls, absorber and panes.
        block(ax,-W/2,-t,W,t,ins,"///")
        block(ax,-W/2,0,t,h,ins,"///"); block(ax,w/2,0,t,h,ins,"///")
        block(ax,-w/2,0,w,d.absorber,plate)
        for j in range(d.glazing_layers):
            block(ax,-W/2,h+j*(d.glass+d.glazing_gap_mm),W,d.glass,glass)
        pts=[(hinge,top),(hinge+w*cos(rad),top+w*sin(rad)),
             (hinge+w*cos(rad)-d.reflector_thickness*sin(rad),top+w*sin(rad)+d.reflector_thickness*cos(rad)),
             (hinge-d.reflector_thickness*sin(rad),top+d.reflector_thickness*cos(rad))]
        ax.add_patch(Polygon(pts,closed=True,facecolor=metal,edgecolor=ink,lw=1))
        pad=.10*max(L,W,h)
        def dim(a,start,end,label,vertical=False):
            a.annotate("",xy=end,xytext=start,arrowprops=dict(arrowstyle="<->",color=ink,lw=.9,shrinkA=0,shrinkB=0))
            x=(start[0]+end[0])/2; y=(start[1]+end[1])/2
            a.text(x-(pad*.12 if vertical else 0),y+(0 if vertical else pad*.12),label,ha="right" if vertical else "center",va="center" if vertical else "bottom",rotation=90 if vertical else 0,fontsize=9,fontweight="bold",color=ink)
        dim(ax,(-W/2,-t-pad),(W/2,-t-pad),f"{W:g} mm")
        dim(ax,(-W/2-pad,-t),(-W/2-pad,top),f"{H:g} mm",True)
        ax.text(0,h*.47,"COOKING\nCHAMBER",ha="center",va="center",color=ink,fontsize=11,fontweight="bold")
        ax.annotate(f"Reflector {d.reflector_angle:g}°",xy=(hinge+.65*w*cos(rad),top+.65*w*sin(rad)),xytext=(0,top+.78*w),ha="center",fontsize=10,color=ink,arrowprops=dict(arrowstyle="-",color=ink))
        ax.set_xlim(-W/2-2.3*pad,max(W/2,pts[1][0])+1.1*pad); ax.set_ylim(-t-1.8*pad,top+w+1.2*pad)
        ax.set_title("A  |  MID-PLANE SECTION (Y–Z)",loc="left",fontsize=12,fontweight="bold",color=ink)
        # Plan: outline of glazing and cavity projected beneath transparent panes.
        block(plan,-L/2,-W/2,L,W,ins); block(plan,-l/2,-w/2,l,w,"#F3F8FA")
        plan.add_patch(Rectangle((-L/2,-W/2),L,W,facecolor=glass,edgecolor=ink,alpha=.18))
        plan.add_patch(Rectangle((-l/2,-w/2),l,w,fill=False,edgecolor=ink,linestyle="--",lw=.9))
        if abs(w*cos(rad))>1e-6:
            block(plan,-L/2,hinge,L,w*cos(rad),metal)
        else:
            plan.plot([-L/2,L/2],[hinge,hinge],color=ink,lw=1.2)
        dim(plan,(-L/2,-W/2-pad),(L/2,-W/2-pad),f"{L:g} mm")
        dim(plan,(-L/2-pad,-W/2),(-L/2-pad,W/2),f"{W:g} mm",True)
        plan.text(0,0,f"Cavity\n{l:g} × {w:g} mm",ha="center",va="center",fontsize=11,color=ink,fontweight="bold")
        plan.set_xlim(-L/2-2.2*pad,L/2+pad); plan.set_ylim(-W/2-1.8*pad,max(W/2,hinge+w*cos(rad))+pad)
        plan.set_title("B  |  TOP PLAN (X–Y)",loc="left",fontsize=12,fontweight="bold",color=ink)
        for a in (ax,plan):
            a.set_aspect("equal"); a.axis("off")
        notes.axis("off")
        notes.text(.01,.95,"SOLARCOOKLAB  /  PARAMETRIC ENGINEERING SHEET",transform=notes.transAxes,fontsize=13,fontweight="bold",color=ink,va="top")
        notes.text(.01,.54,f"Cavity: {l:g} × {w:g} × {h:g} mm   |   Insulation: {t:g} mm   |   Absorber: {d.absorber:g} mm",transform=notes.transAxes,fontsize=10,color=ink)
        notes.text(.01,.23,f"Glazing: {d.glazing_layers} × {d.glass:g} mm"+(f"   |   Air gap: {d.glazing_gap_mm:g} mm" if d.glazing_layers==2 else "")+"   |   Reflector thickness: "+f"{d.reflector_thickness:g} mm",transform=notes.transAxes,fontsize=10,color=ink)
        notes.text(.99,.04,"Concept CAD • dimensions in mm • not fabrication-ready",transform=notes.transAxes,ha="right",fontsize=8,color="#52687B")
        return fig


def figure_zip(figures):
    """600 dpi PNG plus true PDF and SVG vector plots, using Figentra context."""
    result=BytesIO()
    with style_context(),ZipFile(result,"w",ZIP_DEFLATED) as z:
        for name,fig in figures.items():
            for fmt in ("png","pdf","svg"):
                buf=BytesIO()
                fig.savefig(buf,format=fmt,dpi=600,facecolor="white")
                z.writestr(f"{name}.{fmt}",buf.getvalue())
    return result.getvalue()


def evening_comparison(results):
    """Compare water histories at their actual simulated times, no extrapolation."""
    with style_context():
        fig=_figure((180,125)); ax=fig.subplots()
        colors=["#62788B","#A65B32","#16806C","#135FA0"]
        for (name,result),color in zip(results.items(),colors):
            stage=result["stages"][-1]; series=stage["series"]
            field="water_C" if "water_C" in series else "absorber_C"
            ax.plot([t/60 for t in series["time_s"]],series[field],lw=2.2,color=color,label=name.replace("_"," ").title())
        style_axes(ax,xlabel="Evening time [min]",ylabel="Water temperature [°C]" if "water_C" in series else "Absorber temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.18),ncol=2)
        return fig


def pareto_plot(frame):
    """Projected mass-temperature tradeoff; full Pareto status may include cost."""
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        for mask,label,color,marker in ((~frame.pareto,"Other evaluated","#9BA8B3","o"),(frame.pareto,"Screened Pareto","#137E69","D")):
            sub=frame[mask]
            if len(sub): ax.scatter(sub.total_mass_kg,sub.peak_water_C,c=color,marker=marker,s=35,label=label)
        style_axes(ax,xlabel="Modeled dry mass [kg]",ylabel="Peak water temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=2)
        return fig


def pcm_phase_plot(frame):
    """Actual mean and cell liquid fractions; no extrapolation."""
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        for col in frame:
            if col.startswith("storage_") and col.endswith("_liquid_fraction"):
                ax.plot(frame.time_s/60,100*frame[col],color="#A8B8C6",lw=.8,alpha=.8)
        ax.plot(frame.time_s/60,100*frame.pcm_liquid_fraction,color="#156E9A",lw=2.4,label="Mean liquid fraction")
        ax.set_ylim(-2,102)
        style_axes(ax,xlabel="Stage time [min]",ylabel="Liquid fraction [%]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.12))
        return fig


def pcm_enhancement_plot(frame):
    """Matched-duration PCM-minus-reference water temperature; no interpolated grid."""
    with style_context():
        fig=_figure((170,115));ax=fig.subplots()
        data=frame[frame.delta_final_C.notna()]
        if len(data):
            sc=ax.scatter(data.conductivity_factor,data.melting_midpoint_C,c=data.delta_final_C,
                          cmap="coolwarm",s=42,edgecolors="#233746",linewidths=.4)
            cb=fig.colorbar(sc,ax=ax,pad=.04)
            cb.set_label("PCM − reference [°C]",fontsize=12,fontweight="bold")
        else:
            ax.text(.5,.5,"No matched-duration cases",transform=ax.transAxes,ha="center")
        style_axes(ax,xlabel="Effective conductivity multiplier",ylabel="Melting midpoint [°C]")
        # Multiple thicknesses can overlap; keep all rows in the CSV.
        if len(data) and data.thickness_mm.nunique()>1:
            ax.set_title("Multiple thicknesses; overlapping points possible",fontsize=10)
        return fig


def validation_plot(frame):
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        ax.scatter(frame.time_s/60,frame.measured_C,c="#233C52",s=28,label="Measured")
        ax.plot(frame.time_s/60,frame.predicted_C,c="#B45B37",lw=2,label="Predicted at observations")
        style_axes(ax,xlabel="Elapsed time [min]",ylabel="Water temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=2)
        return fig

def cooking_power_plot(report):
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        rows=[r for r in report["intervals"] if r["screened"]]
        fit=report["fit"];lo,hi=fit["delta_T_range_C"]
        ax.scatter([r["delta_T_C"] for r in rows],[r["standardized_power_W"] for r in rows],c="#1463A3",s=28,label="Screened intervals")
        ax.plot([lo,hi],[fit["intercept_W"]+fit["slope_W_K"]*x for x in (lo,hi)],c="#B45B37",lw=2,label="OLS fit")
        style_axes(ax,xlabel="Water − ambient [°C]",ylabel="Standardized power [W]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=2)
        return fig


def reconstruction_plot(case):
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        obs=case["observations"];field=case["field"];series=case["series"]
        ax.scatter([x["time_s"]/60 for x in obs],[x[field] for x in obs],c="#233C52",s=30,label="Measured")
        ax.plot([x/60 for x in series["time_s"]],series["absorber_C" if field=="plate_C" else "water_C"],c="#B45B37",lw=2,label="Model")
        style_axes(ax,xlabel="Elapsed time [min]",ylabel="Plate temperature [°C]" if field=="plate_C" else "Water temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=2)
        return fig


def epa_reference_plot(report):
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        for name,color in (("panel","#1463A3"),("box","#B45B37"),("parabolic","#7852A0")):
            c=report["cases"][name];rows=c["rows"];lo,hi=c["delta_T_range_C"]
            ax.scatter([x["delta_T_C"] for x in rows],[x["standardized_power_W"] for x in rows],s=16,c=color)
            ax.plot([lo,hi],[c["intercept_W"]+c["slope_W_K"]*v for v in (lo,hi)],color=color,lw=2,label=name.title())
        ax.axvline(50,ls="--",lw=1,color="#666666")
        style_axes(ax,xlabel="Water − ambient [°C]",ylabel="Standardized cooking power [W]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=3)
        return fig

def salt_reference_plot(case,phase="charge"):
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        rows=case[phase];t=[r["time_min"] for r in rows]
        fields=[("lower_pcm_C","Lower PCM","#D18420"),("upper_pcm_C","Upper PCM","#1463A3")]
        fields.append(("absorber_C","Absorber","#B43D32") if phase=="charge" else ("load_C","Cooking load","#16806C"))
        for field,label,color in fields:
            ax.plot(t,[r[field] for r in rows],marker="o",ms=3,lw=2,color=color,label=label)
        ax.axhspan(210,220,color="#C7A96B",alpha=.18)
        style_axes(ax,xlabel="Elapsed time [min]",ylabel="Temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=3)
        return fig


def finned_receiver_plot(case):
    import numpy as np
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        s=case["series"];obs=case["observations"]
        for key,label,color in (("absorber_C","Absorber","#B43D32"),("lower_pcm_C","Lower PCM","#D18420"),("upper_pcm_C","Upper PCM","#1463A3")):
            ax.plot(np.array(s["time_s"])/60,s[key],color=color,lw=2,label=label)
            ax.scatter([r["time_s"]/60 for r in obs],[r[key] for r in obs],facecolors="none",edgecolors=color,s=25)
        ax.axhspan(210,220,color="#C7A96B",alpha=.18)
        style_axes(ax,xlabel="Charging time [min]",ylabel="Temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.17),ncol=3)
        ax.text(.02,.98,"Open symbols: measured",transform=ax.transAxes,va="top",fontsize=9)
        return fig

def finned_receiver_field(case):
    import numpy as np
    with style_context():
        fig=_figure((155,115));ax=fig.subplots();m=case["mesh"]
        x=1000*np.array(m["x_edges_m"]);z=1000*np.array(m["z_edges_m"])
        vals=np.array(m["final_pcm_C"]);mask=np.array(m["fin_mask"],bool);metal=np.array(m["final_fin_C"])
        lo=min(vals.min(),metal[mask].min()) if mask.any() else vals.min()
        hi=max(vals.max(),metal[mask].max()) if mask.any() else vals.max()
        im=ax.pcolormesh(x,z,vals,cmap="inferno",vmin=lo,vmax=hi,shading="flat")
        # Fin strips contain residual PCM at chord ends; overlay outlines only.
        if mask.any(): ax.pcolormesh(x,z,np.ma.masked_where(~mask,metal),cmap="inferno",vmin=lo,vmax=hi,shading="flat",edgecolors="#dedede",linewidth=.15)
        cb=fig.colorbar(im,ax=ax,pad=.03);cb.set_label("Temperature [°C]",fontweight="bold")
        style_axes(ax,xlabel="Transverse coordinate [mm]",ylabel="Height above absorber [mm]")
        ax.set_aspect("equal")
        ax.set_title("Final x–z field (fin strips overlaid)",fontsize=10)
        return fig


def receiver_sensitivity_plot(report,name):
    import numpy as np
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        for scenario,color,style in (("baseline","#233C52","-"),("liquid_2x","#16806C","-"),("liquid_5x","#D18420","-"),("liquid_10x","#B43D32","-"),("optical_minus20","#7897A6","--"),("optical_plus20","#7852A0","--"),("early_weighted","#94784A",":"),("late_weighted","#1463A3",":")):
            c=report["cases"].get(name+"__"+scenario)
            if c:
                s=c["series"]
                ax.plot(np.array(s["time_s"])/60,s["upper_pcm_C"],color=color,ls=style,lw=1.8,label=scenario.replace("_"," "))
        obs=report["cases"][name+"__baseline"]["observations"]
        ax.scatter([r["time_s"]/60 for r in obs],[r["upper_pcm_C"] for r in obs],facecolors="white",edgecolors="#222222",s=26,label="Measured",zorder=5)
        ax.axhline(220,color="#888888",ls="--",lw=.8)
        style_axes(ax,xlabel="Charging time [min]",ylabel="Upper PCM temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.22),ncol=3)
        return fig


def receiver_diagnostic_plot(report,name,field="upper_pcm_C"):
    import numpy as np
    if field not in ("lower_pcm_C","upper_pcm_C"): raise ValueError("Only PCM probes are predicted")
    with style_context():
        fig=_figure((165,115));ax=fig.subplots()
        s=report["forward"][name]["series"]
        ax.plot(np.array(s["time_s"])/60,s[field],color="#888888",ls="--",lw=2,label="Solar forward")
        for scenario,color,style in (("baseline","#233C52","-"),("liquid_k_half","#16806C","-"),("liquid_k_1_5x","#D18420","-"),("liquid_k_2x","#B43D32","-"),("contact_zero","#7897A6",":"),("contact_half","#7852A0",":"),("contact_double","#1463A3",":")):
            c=report["cases"].get(name+"__"+scenario)
            if c:
                s=c["series"]
                ax.plot(np.array(s["time_s"])/60,s[field],color=color,ls=style,lw=1.8,label=scenario.replace("_"," "))
        obs=report["cases"][name+"__baseline"]["observations"]
        ax.scatter([r["time_s"]/60 for r in obs],[r[field] for r in obs],facecolors="white",edgecolors="#222222",s=26,label="Measured PCM",zorder=5)
        ax.axhspan(210,220,color="#C7A96B",alpha=.14)
        style_axes(ax,xlabel="Charging time [min]",ylabel=("Upper" if field=="upper_pcm_C" else "Lower")+" PCM temperature [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.23),ncol=3)
        return fig


def receiver_identifiability_plot(report):
    import numpy as np
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        series=[("Joint",report["joint"],"#233C52")]+[(n.title(),v,c) for (n,v),c in zip(report["per_experiment"].items(),("#1463A3","#B45B37"))]
        for label,row,color in series:
            y=np.array(row["relative_singular_values"])
            ax.semilogy(np.arange(1,len(y)+1),np.maximum(y,1e-12),marker="o",lw=2,color=color,label=label)
        ax.axhline(.01,color="#777777",ls="--",lw=1,label="1% screening threshold")
        ax.set_xticks(range(1,len(report["parameter_order"])+1))
        style_axes(ax,xlabel="Singular mode",ylabel="Relative singular value")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.19),ncol=2)
        return fig


def receiver_phase_residual_plot(report, name):
    """Signed baseline and fine-mesh probe residuals on actual observation times."""
    with style_context():
        fig = _figure((165, 115))
        ax = fig.subplots()
        for field, color in (("lower_pcm_C", "#1463A3"), ("upper_pcm_C", "#B45B37")):
            for scenario, style in (("baseline", "-"), ("fine_mesh", "--")):
                rows = [r for r in report["residual_rows"] if r["experiment"] == name
                        and r["field"] == field and r["scenario"] == scenario]
                rows.sort(key=lambda r: r["time_s"])
                ax.plot([r["time_s"]/60 for r in rows], [r["residual_C"] for r in rows],
                        ls=style, marker="o", color=color, lw=1.6,
                        label=field.split("_")[0].title()+" / "+scenario.replace("_", " "))
        ax.axhline(0, color="#777777", lw=.8)
        style_axes(ax, xlabel="Charging time [min]", ylabel="Predicted − measured [°C]")
        legend_bold(ax, loc="upper left", bbox_to_anchor=(0, 1.23), ncol=2)
        return fig


def receiver_pathway_plot(report, name, mesh_mm=5.):
    """Compare signed net energies across the model's control-volume pairs."""
    import numpy as np
    rows = [r for r in report["path_rows"] if r["experiment"] == name and r["mesh_mm"] == mesh_mm]
    paths = list(dict.fromkeys((r["source"],r["destination"]) for r in rows))
    with style_context():
        fig = _figure((180,150))
        ax = fig.subplots()
        y = np.arange(len(paths))
        for label, offset, color in (("baseline",-.18,"#1463A3"),("contact_scenario",.18,"#B45B37")):
            vals = {(r["source"],r["destination"]):r["net_kJ"] for r in rows if r["scenario"] == label}
            ax.barh(y+offset,[vals.get(p,0.) for p in paths],height=.34,color=color,label=label.replace("_"," ").title())
        ax.set_yticks(y, [a.replace("_"," ")+" → "+b.replace("_"," ") for a,b in paths])
        ax.invert_yaxis()
        ax.axvline(0,color="#777777",lw=.8)
        style_axes(ax,xlabel="Signed net energy [kJ]",ylabel="")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.1),ncol=2)
        return fig


def receiver_geometry_plot(report,name):
    """Geometry effect on probe gradient bias under two fixed contact assumptions."""
    import numpy as np
    rows=[r for r in report["rows"] if r["experiment"]==name]
    names=list(dict.fromkeys(r["geometry"] for r in rows))
    with style_context():
        fig=_figure((165,120));ax=fig.subplots()
        x=np.arange(len(names))
        for label,offset,color in (("baseline_contact",-.17,"#1463A3"),("alternative_contact",.17,"#B45B37")):
            vals={r["geometry"]:r["gradient_bias_C"] for r in rows if r["contact"]==label}
            ax.bar(x+offset,[vals[g] for g in names],width=.34,color=color,label=label.replace("_"," ").title())
        ax.set_xticks(x,[g.replace("_"," ") for g in names],rotation=30,ha="right")
        ax.axhline(0,color="#777777",lw=.8)
        style_axes(ax,xlabel="Geometry scenario",ylabel="Lower − upper gradient bias [°C]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.13),ncol=2)
        return fig


def receiver_design_plot(report):
    """2D projection of the four-objective Pareto screen."""
    with style_context():
        fig=_figure((160,115));ax=fig.subplots()
        for flag,color,label in ((False,"#9CA3AF","Dominated (4 objectives)"),(True,"#1463A3","Non-dominated (4 objectives)")):
            rows=[r for r in report["candidate_rows"] if r["pareto"]==flag]
            ax.scatter([r["worst_uniformity_sd_C"] for r in rows],[r["worst_stored_kJ"] for r in rows],
                       s=[60+180*r["fin_mass_kg"] for r in rows],c=color,edgecolors="white",linewidths=.7,label=label)
        b=next(r for r in report["candidate_rows"] if r["design"]=="baseline")
        ax.scatter([b["worst_uniformity_sd_C"]],[b["worst_stored_kJ"]],s=150,facecolors="none",edgecolors="#B45309",
                   linewidths=1.8,label="Baseline")
        style_axes(ax,xlabel="Worst final spatial temperature SD [°C]",ylabel="Minimum PCM storage [kJ]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.15),ncol=2)
        return fig


def receiver_forward_plot(report):
    """Worst-case storage comparison between the two different forcing modes."""
    import numpy as np
    rows=[r for r in report["summary_rows"] if r["mesh_mm"]==2.5]
    names=list(dict.fromkeys(r["design"] for r in rows))
    with style_context():
        fig=_figure((155,110));ax=fig.subplots()
        x=np.arange(len(names))
        for mode,offset,color,label in (("prescribed_absorber",-.17,"#64748B","Prescribed absorber"),("solar_forward",.17,"#1463A3","Solar forward")):
            vals={r["design"]:r["worst_stored_kJ"] for r in rows if r["mode"]==mode}
            ax.bar(x+offset,[vals[n] for n in names],width=.34,color=color,label=label)
        ax.set_xticks(x,names)
        style_axes(ax,xlabel="Shortlisted design",ylabel="Minimum PCM stored energy [kJ]")
        legend_bold(ax,loc="upper left",bbox_to_anchor=(0,1.13),ncol=2)
        return fig


def receiver_discharge_plot(report,name):
    """Measured load/PCM probes versus nominal baseline discharge modes."""
    with style_context():
        fig=_figure((175,150));axes=fig.subplots(2,1,sharex=True)
        cases=[c for k,c in report["cases"].items() if k.startswith(name+"__baseline__baseline_contact__") and c["scenario"]=="nominal"]
        for c in cases:
            r=c["rows"];time=[v["time_s"]/60 for v in r]
            color="#1463A3" if c["mode"]=="probe_initialized" else "#B45309"
            label=c["mode"].replace("_"," ")
            axes[0].plot(time,[v["load_C"] for v in r],color=color,label=label)
            for field,ls in (("lower_pcm_C","-"),("upper_pcm_C","--")):
                axes[1].plot(time,[v[field] for v in r],color=color,ls=ls,label=label+" "+field.split("_")[0])
        if cases:
            from .external_reference_data import COOK
            a=COOK[name]
            axes[0].scatter([v[0] for v in a],[v[3] for v in a],c="black",s=14,label="Measured")
            for i,marker in ((1,"o"),(2,"x")):
                axes[1].scatter([v[0] for v in a],[v[i] for v in a],c="black",marker=marker,s=14,label="Measured "+("lower" if i==1 else "upper"))
        if name=="potatoes":
            for ax in axes:ax.axvspan(11,17,color="#9CA3AF",alpha=.18)
        style_axes(axes[0],ylabel="Load temperature [°C]")
        style_axes(axes[1],xlabel="Discharge time [min]",ylabel="PCM probe temperature [°C]")
        legend_bold(axes[0],loc="best");legend_bold(axes[1],loc="best",ncol=2,fontsize=7)
        return fig


def receiver_discharge_assessment_plot(report,name,mode):
    """Signed RMSE change for comparable one-factor scenarios, coarse screen."""
    import numpy as np
    rows=[r for r in report["sensitivity_rows"] if r["experiment"]==name and r["mode"]==mode and r["mesh_mm"]==5.]
    labels=list(dict.fromkeys(r["scenario"] for r in rows))
    with style_context():
        fig=_figure((180,135));ax=fig.subplots();y=np.arange(len(labels))
        for field,off,color in (("lower",-.24,"#1463A3"),("upper",0,"#B45309"),("load",.24,"#64748B")):
            vals={r["scenario"]:r["delta_rmse_C"] if r["same_coverage"] and r.get("full_schedule_pair",True) else np.nan for r in rows if r["field"]==field}
            ax.barh(y+off,[vals.get(k,np.nan) for k in labels],height=.22,color=color,label=field.title())
        ax.set_yticks(y,[k.replace("_"," ") for k in labels]);ax.invert_yaxis()
        ax.axvline(0,color="black",lw=.8)
        style_axes(ax,xlabel="RMSE change versus nominal [°C]",ylabel="Discharge scenario")
        legend_bold(ax,loc="upper center",bbox_to_anchor=(.5,1.16),ncol=3)
        return fig


def discharge_calibration_plot(report):
    """Fine-mesh conditional cross-experiment comparison, no refitting."""
    import numpy as np
    rows=[r for r in report["transfer_rows"] if r["mesh_mm"]==2.5 and r["mode"]=="probe_initialized"]
    if not rows:rows=[r for r in report["transfer_rows"] if r["mesh_mm"]==5. and r["mode"]=="probe_initialized"]
    labels=list(dict.fromkeys(r["selection"] for r in rows))
    with style_context():
        fig=_figure((165,112));ax=fig.subplots();x=np.arange(len(labels))
        for name,offset,color in (("potatoes",-.18,"#1463A3"),("rice",.18,"#B45309")):
            lookup={r["selection"]:r["balanced_rmse_C"] if r["full_coverage"] else np.nan for r in rows if r["experiment"]==name}
            ax.bar(x+offset,[lookup.get(k,np.nan) for k in labels],width=.36,label=name.title(),color=color)
        ax.set_xticks(x,[k.replace("_"," ") for k in labels])
        style_axes(ax,xlabel="Discharge parameter selection",ylabel="Channel-balanced RMSE [°C]")
        legend_bold(ax,loc="upper center",bbox_to_anchor=(.5,1.13),ncol=2)
        return fig


def discharge_identifiability_plot(report):
    """Range-scaled singular spectrum at nominal; 1% diagnostic threshold."""
    import numpy as np
    with style_context():
        fig=_figure((155,105));ax=fig.subplots()
        for name,color,marker in (("potatoes","#1463A3","o"),("rice","#B45309","s"),("joint","#64748B","^")):
            if name in report["identifiability"]:
                vals=report["identifiability"][name]["relative_singular_values"]
                ax.plot(np.arange(1,len(vals)+1),vals,color=color,marker=marker,label=name.title())
        ax.axhline(.01,ls="--",color="black",lw=.8,label="1% heuristic")
        ax.set_yscale("log");ax.set_xticks([1,2,3])
        style_axes(ax,xlabel="Singular direction",ylabel="Relative singular value")
        legend_bold(ax,loc="upper center",bbox_to_anchor=(.5,1.16),ncol=2)
        return fig
