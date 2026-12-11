# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Physical plane sweep on actual adjacent-level geometry before native pick testing."""
import json
import sys
from pathlib import Path
from math import sin,cos,radians
from author import HERE,atlas,r5

def study(path,name):
    geom=atlas.decode_geometry(path)
    results=[]
    for side,sgn in (("left",-1),("right",1)):
        for x in (.0100,.0115,.0130,.0145,.0160,.0175,.0187,.0200,.0215,.023,.025):
            for degree in (0,-10,10,-20,20,32,-32):
                h=radians(degree)
                a=sgn*cos(h)
                c=sin(h)
                plane=(a,0.,c,-(a*sgn*x+c*-.006))
                loops=atlas.section_contours(geom,plane)
                real=[row for row in loops if row.get("enclosedPositiveContour")]
                inferred=[row for row in real if .007<sum(edge[0] for edge in row["boundsM"])/2<.028 and -.018<sum(edge[1] for edge in row["boundsM"])/2<.002]
                results.append(dict(side=side,nominalX=sgn*x,angleDeg=degree,plane=plane,
                      physicalPositiveContours=real,likelyActualInterlevel= inferred))
    found=[r for r in results if r["likelyActualInterlevel"]]
    atlas.save(HERE/(name+".json"),dict(source=atlas.pin(path),allPlaneTrials=results,
                                        physicalIsolatedCandidateCount=len(found),candidates=found))
    print(len(found),[(p["side"],p["nominalX"],p["angleDeg"]) for p in found],flush=True)

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"native-region-foramen/export/foramen-section-source.10d"
    label="contact-trial-foramen-physical-plane-sweep" if path.name.startswith("contact_trial") else ("fitted-foramen-physical-plane-sweep" if len(sys.argv)>1 else "initial-foramen-physical-plane-sweep")
    study(path,label)

