# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Weld opposing facet elevations into the direct closed cortical loft profiles."""
from math import exp
from author import HERE,atlas,ASSET,LEVELS,LEVEL_SLUGS,osseous,r5
from discs import vertical_extent

V=(.48,.71,.88,.96,.991,1,1,1,1,1,.997,.976,.93,.85,.72,.54,.36,.21,.105,.033,.006,0,0,0,0,0,.01,.04,.12,.27,.48)
HEIGHT_FRACTIONS=tuple(v for i,v in enumerate(V) if i not in (1,5,7,9,13,15,17,21,23,25))
ARTICULAR_CENTRES=((.0135,-.0215),(.0145,-.0190),(.0150,-.0190),(.0165,-.0190))
MARGIN=.00105

def footprint(index,x,z,superior):
    cx,cz=ARTICULAR_CENTRES[index]
    # The corresponding cartilage-bearing elevations are opposing with a
    # shallow curved footprint and slight registered sagittal asymmetry.
    x=abs(x)
    target=cx+(.00028 if superior else -.00028)
    centre_z=cz+.00064*((x-cx)/.0045)**2
    d=((x-target)/.0051)**2+((z-centre_z)/.0046)**2
    return (exp(-d)-.075)/.925 if d<2.59 else 0.

def smooth(t):
    t=max(0,min(1,t))
    return t*t*(3-2*t)

def moved_rings(key):
    index=LEVELS.index(key)
    base=r5.rings(key,placed=True,compact=True)
    prof=[]
    for row,v in zip(base,HEIGHT_FRACTIONS):
        ring=[]
        for x,y,z in row:
            change=0.
            if z<-.009:
                pair=index-1 if v>.55 and index>0 else index if v<.45 and index<4 else None
                if pair is not None:
                    above,below=LEVELS[pair:pair+2]
                    cup=v>.55
                    upper=vertical_extent(above,x,z)
                    lower=vertical_extent(below,x,z)
                    if upper and lower:
                        gap=upper[0]-lower[1]
                        limit=max(0.,(gap-MARGIN)*.49)
                        blend=footprint(pair,x,z,cup)
                        shape=smooth((v-.55)/.45 if cup else (.45-v)/.45)
                        change=limit*blend*shape*(1 if cup else -1)
            ring.append((x,y+change,z))
        prof.append(ring)
    return prof

def sculpt(rows,keys=LEVELS):
    for key in keys:
        if key=="s1":
            osseous(rows,("s1",))
            continue
        rings=moved_rings(key)
        rows.append(atlas.invoke(key+"_cortex","manifold.loft",
            '{sections:'+atlas.vibe_data(rings)+',interpolation:"cubic",samples:1,caps:false}'))
        rows.append(atlas.invoke(key,"manifold.realize_instances",
            '{instances:{prototype:'+key+'_cortex,points:[[0.0,0.0,0.0]]}}'))
    return keys

def stage():
    rows=atlas.HEADER.copy()
    sculpt(rows)
    out={}
    for key in LEVELS:
        rows.append(atlas.invoke(key+"_asset","manifold.compile_10d",f'{{mesh:{key},entity_iri:"{ASSET}#{key}"}}'))
        out[LEVEL_SLUGS[key]+".10d"]=key+"_asset"
    atlas.execute_vibe(HERE/"native-cortical-facet-source",atlas.source(rows,out),"registered-cortical-facet-sources.hmc")

if __name__=="__main__":
    stage()
