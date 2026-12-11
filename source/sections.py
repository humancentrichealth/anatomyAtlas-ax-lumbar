# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native exact lumbar sections and byte-identical full-mesh disc optics."""
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
import sys
from author import HERE,atlas,ASSET,CONTROLS,TARGETS,DISCS
from assembly import primary,local
from discs import DISC_IDS,radial_point,vertical_extent,native_disc
from regions import descriptor,leaf as regional

def plane_for(idx):
    upper,lower=DISCS[idx]
    x,z=radial_point(idx,0,0)
    y=(vertical_extent(upper,x,z)[0]+vertical_extent(lower,x,z)[1])/2
    return 0.,1.,0.,-y

def optic_source(idx):
    key=DISC_IDS[idx]
    return HERE/("native-optic-apposed-"+key)/"export"/(key+"-whole-with-local-intact-optic.10d")

def optic(idx):
    key=DISC_IDS[idx]
    text=(primary().parent.parent/"source.vibe").read_text(encoding="utf8").splitlines()
    row_cut=next(i for i,line in enumerate(text) if line.startswith("let lumbar = "))
    rows=text[:row_cut]
    from apposed import disc
    local_volume=disc(rows,idx,"direct_registered_optical_disc_tissue")
    rows.append(atlas.invoke("focused","manifold.seal_sdf_brick_10d",
        f'{{mesh:{local_volume},base_10d:indexed_base,wall_iri:"{atlas.WALL}",lumen_iri:"{atlas.NEUTRAL}",resolution:48,padding:0.003,narrow_band_voxels:4.0}}'))
    path=optic_source(idx)
    atlas.execute_vibe(path.parent.parent,atlas.source(rows,{path.name:"focused.asset",path.with_suffix(".sdfb").name:"focused.field"}),"disc-intact-optic.hmc")

def sections(early=False):
    rows=atlas.HEADER.copy()
    resources={}
    inputs=[]
    for i,key in enumerate(DISC_IDS):
        for state in ("intact","enucleated","intact-optic"):
            leaf=optic_source(i) if state=="intact-optic" else local(state,key)
            if early and not leaf.exists():
                continue
            name=key+"-registered-nucleus-teaching-dissection" if state=="enucleated" else key+"-registered-"+state+"-tissue"
            descriptor(rows,resources,inputs,leaf,plane_for(i),name,"sections")
    if not early:
        for name,plane in CONTROLS.items():
            descriptor(rows,resources,inputs,primary(),plane,name,"controls")
    atlas.execute_vibe(HERE/("native-fit-disc-cuts-initial" if early else "native-apposed-definitive-cuts"),
       atlas.source(rows,resources,[(key,kind) for key,kind,_ in inputs]),"lumbar-definitive-cuts.hmc",inputs)

if __name__=="__main__":
    if "optics" in sys.argv:
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(optic,range(len(DISC_IDS))))
    else:
        sections("early" in sys.argv)
