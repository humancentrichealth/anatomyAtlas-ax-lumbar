# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native signed candidate and alternate cuts for the osseous lumbar canal."""
from pathlib import Path
import json
import sys
from author import HERE,atlas,ASSET,TARGETS,osseous
CANAL_PLANE=(0.,1.,0.,.0008)

def stage():
    rows=atlas.HEADER.copy()
    osseous(rows,("l3",))
    out=atlas.seal_mesh(rows,"l3","l3_canal",TARGETS["canal"],48)
    atlas.execute_vibe(HERE/"native-l3-canal",atlas.source(rows,out),"l3-canal.hmc")
    rows=atlas.HEADER.copy()
    file=HERE/"native-l3-canal/export/l3_canal-section-source.10d"
    alias="l3-source.10d"
    rows.append(atlas.invoke("axial_cut","manifold.configure_interactive_cutaway",
      '{source:'+atlas.sq(alias)+',plane_abcd:'+json.dumps(CANAL_PLANE)+'}'))
    atlas.execute_vibe(HERE/"native-l3-cut",atlas.source(rows,{"axial-l3-isolated-vertebral-canal.json":"axial_cut.descriptor"},((alias,"10d"),)),
        "l3-axial-cut.hmc",((alias,"10d",file),))

if __name__=="__main__":
    stage()
