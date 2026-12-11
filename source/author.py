# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Articulated lumbar teaching anatomy from Wave 63 and Wave 59 native loft lineage."""
import json
import sys
from pathlib import Path
from math import cos,sin,pi,atan2,dist
from importlib.util import spec_from_file_location,module_from_spec

HERE=Path(__file__).resolve().parent
PRODUCTION=HERE.parents[1]
def load(name,path):
    spec=spec_from_file_location(name,path)
    mod=module_from_spec(spec)
    # Dataclasses resolve the source module during import.
    sys.modules[name]=mod
    spec.loader.exec_module(mod)
    return mod
r5=load("wave63_chamfered_lumbar",PRODUCTION/"anatomy-wave63/lumbar-l1-l5-chamfered-r5/author.py")
atlas=load("wave74_native_author",PRODUCTION/"anatomy-wave74/dev-term-placenta-cord-r3/author.py")
SLUG="female-complete-l1-to-l5-lumbar-vertebrae-chamfered-pedicles-mamillary-facets-and-l1-s1-intervertebral-discs-skl2"
ASSET="urn:qualia:anatomy:medical-atlas:lumbar:adult-reference:"+SLUG+":r6"
atlas.HERE=HERE
atlas.SLUG=SLUG
atlas.ASSET=ASSET
atlas.MEMBER="outputs/"+SLUG+".10d"
atlas.WALL=ASSET+"#lumbar-vertebral-disc-and-capsular-tissue"
atlas.NEUTRAL=ASSET+"#unassigned-mixed-compartment-control"
TARGETS={
   "canal":ASSET+"#lumbar-l1-l5-continuous-vertebral-canal-lumen",
   "nucleus":ASSET+"#lumbar-intervertebral-nucleus-pulposus-lumen",
   "exit":ASSET+"#lumbar-intervertebral-foraminal-exit-lumen",
}
LEVELS=("l1","l2","l3","l4","l5","s1")
DISCS=tuple(zip(LEVELS,LEVELS[1:]))
LEVEL_SLUGS={level:level+"-registered-native-vertebra" for level in LEVELS}
CONTROLS={
   "midsagittal-l1-l5-vertebrae-and-discs": (1.,0.,0.,0.),
   "coronal-l1-l5-pedicles-and-facets": (0.,0.,1.,.006),
   "axial-l3-vertebral-canal-and-lateral-recess": (0.,1.,0.,0.),
}

def osseous(rows,keys=LEVELS):
    for key in keys:
        if key=="s1":
            sacral_base(rows)
            continue
        sides=r5.rings(key,placed=True,compact=True)
        # Compact closed native axial cross section uses the preserved R5
        # analytic kidney and chamfer profiles at the original placement.
        # No additional boolean or imported mesh enters the chain.
        rows.append(atlas.invoke(key+"_cortex","manifold.loft",
                     '{sections:'+atlas.vibe_data(sides)+',interpolation:"cubic",samples:1,caps:false}'))
        rows.append(atlas.invoke(key,"manifold.realize_instances",
            '{instances:{prototype:'+key+'_cortex,points:[[0.0,0.0,0.0]]}}'))
    return keys

def sacral_base(rows):
    shapes=[]
    # Superior S1 support includes shaped ala and a shallow anterior kidney
    # profile. This is the short registered superior fragment used by L5/S1.
    for v,rad in ((0,.88),(.10,.94),(.23,1),(.65,1.),(.89,.97),(.98,.91),(1,.86)):
        ring=[]
        for j in range(80):
            a=2*pi*j/80
            x=.036*cos(a)*rad
            z=-.001-.021*sin(a)*rad-.0035*cos(2*a)
            y=-.117+.020*v+.221*(z+.001)-.0007*cos(a)**2
            ring.append((x,y,z))
        shapes.append(ring)
    atlas.loft(rows,"s1",shapes)

def stage_oss():
    rows=atlas.HEADER.copy()
    osseous(rows)
    out={}
    for key in LEVELS:
        leaf=LEVEL_SLUGS[key]
        rows.append(atlas.invoke(key+"_asset","manifold.compile_10d",
             f'{{mesh:{key},entity_iri:"{ASSET}#{key}"}}'))
        out[leaf+".10d"]=key+"_asset"
    atlas.execute_vibe(HERE/"native-osseous-source-basal-fit",atlas.source(rows,out),"regional-osseous-sources.hmc")

def bone_leaf(key):
    return HERE/"native-osseous-source-basal-fit/export"/(LEVEL_SLUGS[key]+".10d")

if __name__=="__main__":
    stage_oss()

