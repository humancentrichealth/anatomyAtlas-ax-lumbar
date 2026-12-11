# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native whole lumbar geometry, sealed display and all physical disc stages."""
from concurrent.futures import ThreadPoolExecutor
import json
import sys
from author import atlas,HERE,ASSET,SLUG,TARGETS,DISCS,LEVELS
from discs import disc_geometry,native_disc,DISC_IDS
from facets import sculpt

def full(rows,apposed=False):
    if apposed:
        from apposed import actual_bone_rows,disc,capsules
        bones=actual_bone_rows(rows)
        discs=[disc(rows,i,"disc_"+a+"_"+b) for i,(a,b) in enumerate(DISCS)]
        return atlas.combine(rows,"whole_lumbar",[*bones,*discs,*capsules(rows)])
    bones=sculpt(rows)
    discs=[native_disc(rows,i,"disc_"+a+"_"+b) for i,(a,b) in enumerate(DISCS)]
    return atlas.combine(rows,"whole_lumbar",[*bones,*discs])

CORE_PALETTE=((.30,.51,.60,1),(.34,.54,.62,1),(.39,.58,.65,1),(.45,.61,.68,1),(.49,.64,.70,1))
def add_indexed_tissue(rows,apposed=False):
    if apposed:
        from apposed import disc as core_geometry
    else:
        core_geometry=native_disc
    pieces=[]
    for key in LEVELS:
        pieces.append(dict(key=key,semantic=ASSET+"#"+key,mesh=key,color=(.79,.74,.61,1)))
    for i,(a,b) in enumerate(DISCS):
        key=a+"-"+b
        pieces.append(dict(key="disc-"+key,semantic=ASSET+"#disc-"+key,mesh="disc_"+a+"_"+b,color=(.58,.41,.36,1)))
        handle=core_geometry(rows,i,"embedded_nucleus_"+a+"_"+b,core=True)
        pieces.append(dict(key="nucleus-"+key,semantic=ASSET+"#nucleus-"+key,mesh=handle,color=CORE_PALETTE[i]))
    if apposed:
        for side in ("left","right"):
            key="capsule-"+side
            pieces.append(dict(key=key,semantic=ASSET+"#"+key,mesh=key.replace("-","_"),color=(.42,.49,.59,1)))
    encoded=",".join("{key:"+atlas.sq(p["key"])+",semantic_id:"+atlas.sq(p["semantic"])+",mesh:"+p["mesh"]+
                      ",color:"+atlas.vibe_data(p["color"])+',shading:"smooth"}' for p in pieces)
    rows.append(atlas.invoke("native_tissue_palette","manifold.sweep_assembly_profile",
        '{title:"Indexed lumbar cortex, annulus and nucleus tissue",parts:['+encoded+']}'))
    rows.append("let indexed_base = native_tissue_palette.container_10d;")

def joints():
    parts=[(ASSET,None,0.),(ASSET+"#s1-superior-base",0,0.)]
    for level in ("l5","l4","l3","l2","l1"):
        parts.append((ASSET+"#"+level,len(parts)-1,.051))
    for i,(high,low) in enumerate(DISCS):
        parent=next(j for j,(iri,_,_) in enumerate(parts) if iri.endswith("#"+high))
        parts.append((ASSET+"#disc-"+high+"-"+low,parent,0.))
    for i,key in enumerate(DISC_IDS):
        parts.append((ASSET+"#nucleus-"+key,7+i,0.))
    for side in ("left","right"):
        parts.append((ASSET+"#capsule-"+side,5,0.))
    for i,target in enumerate(TARGETS.values()):
        parts.append((target,4 if i==0 or i==2 else 8,0.))
    return [dict(iri=iri,swing_twist_rad=[angle,angle,-angle,angle],**({"parent":parent} if parent is not None else {}))
        for iri,parent,angle in parts]

def state(kind,key=None):
    rows=atlas.HEADER.copy()
    if kind in ("whole","gross","whole-material","gross-material","whole-apposed","gross-apposed"):
        apposed=kind.endswith("-apposed")
        solid=full(rows,apposed=apposed)
        if kind.endswith("-material") or apposed:
            add_indexed_tissue(rows,apposed=apposed)
        if kind in ("whole","whole-material","whole-apposed"):
            if kind in ("whole-material","whole-apposed"):
                rows.append(atlas.invoke("lumbar","manifold.seal_sdf_brick_10d",f'{{mesh:{solid},base_10d:indexed_base,wall_iri:"{atlas.WALL}",lumen_iri:"{atlas.NEUTRAL}",resolution:56,padding:0.003,narrow_band_voxels:4.0}}'))
            else:
                atlas.seal_mesh(rows,solid,"lumbar",atlas.NEUTRAL,56)
            rows.append(atlas.invoke("rigged","kinetics.compile_skl2_rig","{source:lumbar.asset,joints:"+atlas.vibe_data(joints())+"}"))
            exports={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"lumbar.field"}
        elif kind in ("gross-material","gross-apposed"):
            exports={kind+"-lumbar-reference.10d":"indexed_base","native-tissue-material-reference.10d":"native_tissue_palette.container_10d"}
        else:
            rows.append(atlas.invoke("gross","manifold.compile_10d",f'{{mesh:{solid},entity_iri:"{ASSET}"}}'))
            exports={"gross-lumbar-reference.10d":"gross"}
    else:
        i=DISC_IDS.index(key)
        name=kind.replace("-","_")
        if key=="l2-l3":
            from apposed import disc as local_geometry
        else:
            local_geometry=native_disc
        if kind=="nucleus":
            solid=local_geometry(rows,i,"actual_filling_material",core=True)
            rows.append(atlas.invoke("filling","manifold.compile_10d",f'{{mesh:{solid},entity_iri:"{ASSET}#nucleus-{key}"}}'))
            exports={key+"-nucleus-physical-solid.10d":"filling"}
        else:
            solid=local_geometry(rows,i,"annulus_intact_wall")
            uri=atlas.NEUTRAL
            if kind=="enucleated":
                core=local_geometry(rows,i,"exact_removed_nucleus",core=True,inward=True)
                solid=atlas.combine(rows,"dissection",[solid,core])
                uri=TARGETS["nucleus"]
            exports=atlas.seal_mesh(rows,solid,name,uri,48)
            exports={key+"-"+k:v for k,v in exports.items()}
    folder=HERE/("native-"+("apposed" if key=="l2-l3" else "fit")+"-"+kind+(("-"+key) if key else ""))
    atlas.execute_vibe(folder,atlas.source(rows,exports),kind+".hmc")

def primary():
    return HERE/"native-fit-whole-apposed"/"export"/(SLUG+".10d")

def local(kind,key):
    return HERE/("native-"+("apposed" if key=="l2-l3" else "fit")+"-"+kind+"-"+key)/"export"/(key+"-"+kind+"-section-source.10d")

if __name__=="__main__":
    if sys.argv[1] in ("whole","gross","whole-material","gross-material","whole-apposed","gross-apposed"):
        state(sys.argv[1])
    else:
        kind=sys.argv[1]
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(lambda key:state(kind,key),sys.argv[2:] or DISC_IDS))
