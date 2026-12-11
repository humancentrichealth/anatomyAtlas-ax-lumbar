# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Evaluate narrow posterior facet capsule and anterior annular contact bands, no tube."""
from concurrent.futures import ThreadPoolExecutor
from math import cos,sin,pi
import json
from author import HERE,atlas,ASSET,TARGETS
from assembly import local
from facets import sculpt
from discs import native_disc
from geometry_check import bone,Y
from regions import descriptor

def margin(rows,name,side,kind):
    target=local("intact","l2-l3")
    cx,cz,rx,rz=((.01455,-.0191,.0020,.00095) if kind=="capsule" else (.0137,.0058,.00195,.00065))
    sections=[]
    bony_gaps=[]
    for a,u in ((.05,0),(.25,0),(.57,0),(.86,0),(1,.08),(1,.28),(1,.62),
                (1,.88),(.86,1),(.57,1),(.25,1),(.05,1)):
        ring=[]
        for j in range(48):
            t=-2*pi*j/48
            xx=side*(cx+rx*a*cos(t))
            zz=cz+rz*a*sin(t)+.00022*cos(t)**2
            a1,a2=Y(bone("l2"),xx,zz),Y(bone("l3"),xx,zz)
            if a1 is None or a2 is None:
                raise ValueError("A proposed anatomical boundary would not reach an actual native osseous attachment")
            top=a1[0]-.000040
            bottom=a2[1]+.000040
            if kind=="anterior":
                actual_disc=Y(target,xx,zz)
                if actual_disc:
                    bottom=max(bottom,actual_disc[1]+.000040)
            y=bottom+(top-bottom)*u
            if top-bottom<.00022:
                raise ValueError("The true spatial margin is too thin for supported stand-off")
            bony_gaps.append((xx,y,zz,top,bottom))
            ring.append((xx,y,zz))
        if side<0:
            ring=ring[:1]+ring[:0:-1]
        sections.append(ring)
    return atlas.loft(rows,name,sections),bony_gaps

def run():
    rows=atlas.HEADER.copy()
    sculpt(rows,("l2","l3"))
    d=native_disc(rows,1,"actual_disc_annulus")
    parts=["l2","l3",d]
    anchors={}
    for side,sign in (("left",-1),("right",1)):
        for kind in ("capsule","anterior"):
            h,represented=margin(rows,side+"_"+kind,sign,kind)
            parts.append(h)
            anchors[side+"-"+kind]=represented
    mesh=atlas.combine(rows,"chromatic_real_contact_trial",parts)
    outputs=atlas.seal_mesh(rows,mesh,"contact_trial",atlas.NEUTRAL,48)
    folder=HERE/"native-foraminal-contact-margin-trial"
    atlas.execute_vibe(folder,atlas.source(rows,outputs),"actual-ligament-contact-geometry.hmc")
    path=folder/"export/contact_trial-section-source.10d"
    rows=atlas.HEADER.copy()
    outputs={}
    inputs=[]
    for side,sgn in (("left",-1),("right",1)):
        for i,x in enumerate((.0134,.0142,.0148,.0154,.0162)):
            descriptor(rows,outputs,inputs,path,(1,0,0,-sgn*x),"actual-contact-"+side+"-"+str(i),"sections")
    atlas.execute_vibe(folder/"cut",atlas.source(rows,outputs,[(n,k) for n,k,_ in inputs]),"actual-contact-cutmarks.hmc",inputs)
    atlas.save(folder/"trial-attachment-datum.json",dict(contactCandidateMesh=atlas.pin(path),
       assumedProximalDriftM=.000040,perRibbonStoredRayIntersections=anchors,
       scope="Specific posterior interfacet capsule and anterior annular/endplate attachment trial. Residual stand-off is explicit. An independent positive aperture is not presumed."))

if __name__=="__main__":
    run()
