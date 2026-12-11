# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Inspectable physically opened native views of lumbar anatomy."""
import json
from author import atlas,ASSET,HERE
from assembly import full,add_indexed_tissue
from discs import native_disc

def run():
    rows=atlas.HEADER.copy()
    full(rows,apposed=True)
    add_indexed_tissue(rows,apposed=True)
    mesh="native_tissue_palette.mesh"
    exports={}
    for i,(key,normal,d) in enumerate((("midsagittal-five-disc-registration",[1,0,0],0),
       ("coronal-pedicle-and-facet-registration",[0,0,1],-.006),
       ("axial-l3-osseous-arch-display",[0,1,0],0))):
        xyz=[d*v for v in normal]
        rows.append(atlas.invoke(f"clip_{i}","manifold.bisect_plane",
             "{mesh:"+mesh+",plane_origin:"+json.dumps(xyz)+",plane_normal:"+json.dumps(normal)+",clear_outer:true,fill_cap:false}"))
        handle=f"opened_{i}"
        rows.append(atlas.invoke(handle,"manifold.compile_10d",f'{{mesh:clip_{i},entity_iri:"{ASSET}#{key}"}}'))
        exports[key+".10d"]=handle
    box=HERE/"native-display-apposed"
    atlas.execute_vibe(box,atlas.source(rows,exports),"lumbar-native-view-plates.hmc")
    for key in exports:
        view=box/key.removesuffix(".10d")
        if not view.exists():
            atlas.native(["preview","--asset",box/"export"/key,"--out",view],view.with_suffix(".log"))

if __name__=="__main__":
    run()
