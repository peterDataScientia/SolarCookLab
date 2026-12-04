"""Published factual observations, transcribed without adjustment."""
SOURCE="Folaranmi (2013), Performance Evaluation of a Double-Glazed Box-Type Solar Oven with Reflector, DOI 10.1155/2013/184352"
URL="https://doi.org/10.1155/2013/184352"
# Tables 2 and 3, times 10:00 to 14:00 local clock. Reported horizontal total solar radiation (Section 7.1); not aperture power.
DATA={
"2013-03-06":[(28,48,604.61,2.5),(29,56,642.62,2.5),(31,66,668.24,2.5),(32,73,691.48,2.3),(33,84,719.31,2.2),(35,87,727.23,2.2),(35,93,737.52,2.0),(34,96,725.45,2.1),(32,89,725.16,2.0)],
"2013-03-07":[(29,48,614.63,2.6),(30,57,644.72,2.5),(32,67,666.34,2.5),(33,78,693.28,2.2),(35,85,721.11,2.2),(35,93,737.23,2.2),(35,95,740.52,2.0),(34,92,735.45,2.1),(33,89,725.16,2.0)]}
def reference_case(day):
    rows=DATA[day]
    return {"source":SOURCE,"url":URL,"date":day,"table":2 if day=="2013-03-06" else 3,
            "water_mass_kg":2.,"time_basis":"elapsed from 10:00 local clock; not solar time",
            "insolation_plane":"reported horizontal total solar radiation; reflector contribution not separately measured",
            "rows":[dict(time_s=i*1800,ambient_C=a,water_C=w,reported_insolation_W_m2=g,wind_m_s=v) for i,(a,w,g,v) in enumerate(rows)],
            "limitations":"30-min sampling, wind above S580.1 mean-wind limit, no complete optical or material reconstruction. Use for curve comparison, not standard certification. No calibration performed."}
