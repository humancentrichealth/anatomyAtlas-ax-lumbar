# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Finite opposed L2/L3 articular capsule and disc apposition in one native chart."""
from functools import lru_cache
from math import sin,cos,pi,hypot
from author import atlas,HERE,ASSET,LEVELS,LEVEL_SLUGS,TARGETS
from facets import moved_rings,HEIGHT_FRACTIONS,smooth
from geometry_check import Y
from discs import disc_geometry,native_disc,radial_point
from regions import descriptor
PREVIOUS=HERE/"native-cortical-facet-source/export"
FOCUS=1

def old_bone(level):
    return PREVIOUS/(LEVEL_SLUGS[level]+".10d")

@lru_cache(maxsize=1)
def pad_calibration():
    x,zc=radial_point(FOCUS,0,0.)
    ua=Y(old_bone("l2"),x,zc)[0]
    la=Y(old_bone("l3"),x,zc)[1]
    # Registered central apposition planes sample native opposing endplates.
    # The intact disc includes annulus and its two cartilaginous load faces.
    root=dict(id="disc-l2-l3",center=(x,zc),upper=ua,lower=la,inner=(.0215,.0142),guard=(.0260,.0196))
    caps=[]
    for side,sign in (("left",-1),("right",1)):
        x,z=sign*.01455,-.0190
        top=Y(old_bone("l2"),x,z)[0]
        bottom=Y(old_bone("l3"),x,z)[1]
        if top-bottom<.001:
            raise RuntimeError("Matched facet heights no longer leave true capsular tissue territory")
        caps.append(dict(id="capsule-"+side,center=(x,z),upper=top,lower=bottom,inner=(.0050,.00435),guard=(.0070,.00580),
                     fittedCapsuleRadii=(.00230,.00142),side=side))
    return root,*caps

def actual_bone_rows(rows,keys=LEVELS):
    from facets import sculpt
    for key in keys:
        if key not in ("l2","l3"):
            sculpt(rows,(key,))
            continue
        rows_in=moved_rings(key)
        out=[]
        for ring,v in zip(rows_in,HEIGHT_FRACTIONS):
            section=[]
            for x,y,z in ring:
                t=smooth((.57-v)/.47) if key=="l2" else smooth((v-.43)/.47)
                candidates=[]
                for pad in pad_calibration():
                    px,pz=pad["center"]
                    rx,rz=pad["inner"]
                    gx,gz=pad["guard"]
                    inner=hypot((x-px)/rx,(z-pz)/rz)
                    outer=hypot((x-px)/gx,(z-pz)/gz)
                    if outer>=1:
                        continue
                    factor=1. if inner<=1 else smooth((1-outer)/(inner-outer))
                    candidates.append((factor,pad["upper" if key=="l2" else "lower"]))
                if candidates:
                    factor,endpoint=max(candidates)
                    y=y+t*factor*(endpoint-y)
                section.append((x,y,z))
            out.append(section)
        rows.append(atlas.invoke(key+"_cortex","manifold.loft",
            '{sections:'+atlas.vibe_data(out)+',interpolation:"cubic",samples:1,caps:false}'))
        rows.append(atlas.invoke(key,"manifold.realize_instances",'{instances:{prototype:'+key+'_cortex,points:[[0.0,0.0,0.0]]}}'))
    return keys

PROFILE=((.10,0),(.26,0),(.45,0),(.68,0),(.82,0),(.92,.06),(.99,.17),(1.,.33),
         (1.,.66),(.99,.82),(.93,.94),(.85,1),(.68,1),(.48,1),(.27,1),(.10,1))

def disc(rows,idx,name,core=False,inward=False):
    if idx!=FOCUS:
        return native_disc(rows,idx,name,core,inward)
    p=pad_calibration()[0]
    rings=[]
    low,high=p["lower"],p["upper"]
    for r,u in PROFILE:
        if core:
            r*=.56
            u=.21+.58*u
        y=low+(high-low)*u
        rings.append([(x,y,z) for x,z in (radial_point(idx,r,-2*pi*i/64) for i in range(64))])
    return atlas.loft(rows,name,rings,inside=inward)

def capsules(rows):
    result=[]
    for p in pad_calibration()[1:]:
        x,z=p["center"]
        u,v=p["fittedCapsuleRadii"]
        a,b=p["lower"],p["upper"]
        name=p["id"].replace("-","_")
        prof=[(0,.89),(.13,.96),(.31,1),(.50,.94),(.69,.96),(.88,.97),(1,.89)]
        rings=[]
        for h,t in prof:
            ring=[]
            for j in range(48):
                theta=-2*pi*j/48
                ring.append((x+u*t*cos(theta)+.00020*(h-.5),a+h*(b-a),
                             z+v*t*sin(theta)+.00013*sin(2*theta)))
            rings.append(ring)
        result.append(atlas.loft(rows,name,rings))
    return result

def stage():
    rows=atlas.HEADER.copy()
    actual_bone_rows(rows,("l2","l3"))
    parts=["l2","l3",disc(rows,FOCUS,"intact_l2_l3_disc"),*capsules(rows)]
    exact=atlas.combine(rows,"same_coordinate_contact_pair",parts)
    for name in parts:
        rows.append(atlas.invoke("probe_"+name,"manifold.compile_10d",f'{{mesh:{name},entity_iri:"{ASSET}#{name}"}}'))
    exports=atlas.seal_mesh(rows,exact,"apposed_pair",TARGETS["exit"],48)
    exports.update({k+".10d":"probe_"+k for k in parts})
    root=HERE/"native-apposed-l2-l3"
    atlas.execute_vibe(root,atlas.source(rows,exports),"registered-apposed-pair.hmc")
    atlas.save(root/"exact-anatomical-contact-calibration.json",
               dict(plannedFiniteContactPads=pad_calibration(),scope="Exact planar opposition measured from actual native adjacent structures. No sleeve."))
    src=root/"export/apposed_pair-section-source.10d"
    r=atlas.HEADER.copy()
    out={}
    inputs=[]
    for side,sign in (("left",-1),("right",1)):
        for j,x in enumerate((.0129,.0138,.0142,.0146,.0152,.0158,.0162)):
            descriptor(r,out,inputs,src,(1.,0.,0.,-sign*x),"l2-l3-"+side+"-x-cut-"+str(j),"sections")
    atlas.execute_vibe(root/"cuts",atlas.source(r,out,[(k,t) for k,t,_ in inputs]),"native-apposed-pair-sections.hmc",inputs)

if __name__=="__main__":
    stage()
