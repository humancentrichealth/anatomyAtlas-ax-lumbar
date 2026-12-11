# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native 48³ regional sources on the exact cortical/disc assembly geometry."""
import json
from concurrent.futures import ThreadPoolExecutor
from author import HERE,atlas,ASSET,TARGETS
from assembly import primary,local
from facets import sculpt
from discs import native_disc

REGIONAL_CUTS={
    "l3":("axial-l3-isolated-vertebral-canal",(0.,1.,0.,.0008)),
    "l2":("axial-l2-registered-vertebral-canal",(0.,1.,0.,-.0322)),
    "foramen-right":("parasagittal-right-l2-l3-natural-foraminal-exit",(1.,0.,0.,-.0187)),
    "foramen-left":("parasagittal-left-l2-l3-natural-foraminal-exit",(1.,0.,0.,.0187)),
}

def station(key):
    rows=atlas.HEADER.copy()
    if key in ("l2","l3"):
        from apposed import actual_bone_rows
        actual_bone_rows(rows,(key,))
        mesh=key
        iri=TARGETS["canal"] if key=="l3" else atlas.NEUTRAL
    elif key=="foramen":
        sculpt(rows,("l2","l3"))
        disc=native_disc(rows,1,"registered_l2_l3_ivd")
        mesh=atlas.combine(rows,"registered_adjacent_level_formation",["l2","l3",disc])
        iri=atlas.NEUTRAL
    else:
        raise ValueError(key)
    out=atlas.seal_mesh(rows,mesh,key if key=="foramen" else "region_"+key,iri,48)
    out={name.removeprefix("region_"):value for name,value in out.items()}
    atlas.execute_vibe(HERE/("native-region-"+key+("-fit" if key=="foramen" else "-apposed")),atlas.source(rows,out),key+".hmc")

def leaf(key):
    return HERE/("native-region-"+key+("-fit" if key=="foramen" else "-apposed"))/"export"/(key+"-section-source.10d")

def descriptor(rows,resources,inputs,source,plane,key,folder):
    i=len(inputs)
    alias=f"native-reference-{i}.10d"
    inputs.append((alias,"10d",source))
    rows.append(atlas.invoke(f"cut_{i}","manifold.configure_interactive_cutaway",
       "{source:"+atlas.sq(alias)+",plane_abcd:"+json.dumps(plane)+"}"))
    name=folder+"/"+key+".json"
    resources[name]=f"cut_{i}.descriptor"

def region_cuts():
    rows=atlas.HEADER.copy()
    resources={}
    inputs=[]
    for key,(name,plane) in REGIONAL_CUTS.items():
        descriptor(rows,resources,inputs,leaf("foramen" if key.startswith("foramen") else key),plane,name,"sections")
    atlas.execute_vibe(HERE/"native-regional-cuts-apposed",atlas.source(rows,resources,[(key,kind) for key,kind,_ in inputs]),"native-regional-cuts.hmc",inputs)

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(station,("l2","l3","foramen")))
    region_cuts()
