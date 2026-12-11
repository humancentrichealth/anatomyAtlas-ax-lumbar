# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compute the measured physical union of genuine attached foraminal boundary arcs."""
from collections import Counter,deque
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import ast
import json
import sys
from math import floor,dist
from author import atlas,HERE,PRODUCTION,ASSET,TARGETS

R=HERE/"native-apposed-l2-l3"
LEAF=R/"export/apposed_pair-section-source.10d"
FIELD=R/"export/apposed_pair.sdfb"
NAMES=("l2","l3","intact_l2_l3_disc","capsule_left","capsule_right")
CONTACT_POINT=(.0168,-.0070)

def helper():
    file=PRODUCTION/"anatomy-wave73/sense-bilateral-visual-chiasm-r3/supervisor/independent-native-cap-replay.py"
    code=file.read_text(encoding="utf8").split("source=Path(sys.argv[1])")[0]
    space={}
    exec(compile(code,str(file),"exec"),space)
    return space

def exact_parts():
    positions,triangles=atlas.decode_geometry(LEAF)
    cursor=0
    out={}
    for key in NAMES:
        path=R/"export"/(key+".10d")
        points,faces=atlas.decode_geometry(path)
        matched=triangles[cursor:cursor+len(faces)]
        chosen={i for f in matched for i in f}
        mapped=[positions[i] for i in chosen]
        if len(chosen)!=len(points) or max(min(dist(p,q) for q in mapped) for p in points)>.000025:
            raise ValueError(f"Part topology does not follow actual native constituent offsets: {key}")
        out[key]=(positions,matched)
        cursor+=len(faces)
    if cursor!=len(triangles):
        raise ValueError("Actual native apposed pair contains unexpected submeshes")
    return out

def contact_readback(parts):
    dep=PRODUCTION/"anatomy-wave77/ax-thoracic-t1-t12-complete-r4/apposition.py"
    data=ast.parse(dep.read_text(encoding="utf8"))
    scope={}
    funcs=("shave","area","cross","ordered")
    for fn in data.body:
        if isinstance(fn,ast.FunctionDef) and fn.name in funcs:
            exec(compile(ast.Module(body=[fn],type_ignores=[]),str(dep),"exec"),scope)
    shrink=scope["shave"]; area=scope["area"]
    from apposed import pad_calibration
    cases=[]
    matched=dict(zip([p["id"] for p in pad_calibration()],("intact_l2_l3_disc","capsule_left","capsule_right")))
    for plan in pad_calibration():
        key=matched[plan["id"]]
        points,faces=parts[key]
        for wall,datum in (("l2",plan["upper"]),("l3",plan["lower"])):
            y=min((p[1] for tri in faces for p in (points[tri[0]],)),key=lambda q:abs(q-datum))
            def local_flat(geom):
                pts,ff=geom
                return [[(pts[i][0],pts[i][2]) for i in tri] for tri in ff
                         if all(pts[i][1]==y for i in tri)]
            capsule=local_flat(parts[key])
            bone=local_flat(parts[wall])
            contact=sum(shrink(a,b) for a in capsule for b in bone if area(a)>1e-14 and area(b)>1e-14)
            if contact<.0000005:
                raise ValueError(f"No finite exact native apposition {key} {wall}: {contact}")
            cases.append(dict(softTissuePart=key,corticalPart=wall,quantizedCommonYMetres=y,
                         verifiedAreaMm2=contact*1e6,actualCorticalPlanarTriangles=len(bone),
                         actualSoftTissuePlanarTriangles=len(capsule)))
    return cases

def spans(poly,y):
    out=[]
    for (a,b),(c,d) in zip(poly,poly[1:]+poly[:1]):
        if (a>y)!=(c>y):
            out.append(b+(y-a)*(d-b)/(c-a))
    return out

def raster(parts,plane,tool,pitch=.000090):
    loops={}
    for key,mesh in parts.items():
        loops[key]=[p["points"] for p in tool["section_contours"](mesh,plane,retain_points=True)]
    oy,oz=CONTACT_POINT
    n=round(.018/pitch)
    occupancy={}
    for i in range(-n,n+1):
        y=oy+i*pitch
        walls={key:sorted(z for poly in polygons for z in spans(poly,y)) for key,polygons in loops.items()}
        for j in range(-n,n+1):
            z=oz+j*pitch
            tags=tuple(k for k,events in walls.items() if sum(event>z for event in events)%2)
            if tags:
                occupancy[i,j]=tags
    seed=min((p for p in product(range(-12,13),repeat=2) if p not in occupancy),key=lambda p:p[0]**2+p[1]**2)
    pending=deque([seed])
    seen={seed}
    supports=Counter()
    while pending:
        i,j=pending.popleft()
        for q in ((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
            if max(map(abs,q))>=n:
                return dict(physicalContourClosed=False,gridPitchM=pitch,rawLoopsByPart=loops)
            if q in seen:
                continue
            if q in occupancy:
                supports.update(occupancy[q])
            else:
                seen.add(q)
                pending.append(q)
    return dict(physicalContourClosed=True,gridPitchM=pitch,actualAreaEstimateMm2=len(seen)*pitch*pitch*1e6/abs(plane[0]),
          projectedBorderLengthMm={k:n*pitch*1000 for k,n in supports.items()},region=seen,
          nativeSeedXYZM=(-(plane[1]*oy+plane[2]*oz+plane[3])/plane[0],oy,oz),rawLoopsByPart=loops)

def candidate(side,dpath,parts,tool):
    native=json.loads(dpath.read_text(encoding="utf8"))
    plane=native["plane_abcd"]
    actual=raster(parts,plane,tool)
    seen=actual.pop("region",None)
    if not seen:
        return None
    sd,cell,w,steps,size,sp,_=tool["renderer_graph"](FIELD)
    lat=(size[0],w((0,0,0)),w(tuple(x-1 for x in size)),tool["Values"](size[0],sd))
    cap=tool["aperture_report"](lat,plane)
    if cap["lumenTriangles"]!=native["lumen_triangles"]:
        raise ValueError("Native tetra replay mismatch")
    rows=[]
    for aperture in cap["apertures"]:
        def inside(t):
            yz=[sum(p[j] for p in t[:3])/3 for j in (1,2)]
            ij=tuple(round((v-o)/actual["gridPitchM"]) for v,o in zip(yz,CONTACT_POINT))
            return ij in seen
        correct=[t for t in aperture["nativeTriangles"] if inside(t)]
        rows.append(dict(triangles=aperture["triangles"],correct=len(correct),
                         nativeAreaMm2=aperture["areaMm2"],trueAreaMm2=sum(t[3] for t in correct)*1e6))
    meaningful=[row for row in rows if row["correct"]>=350]
    if len(rows)!=1 or len(meaningful)!=1 or actual["projectedBorderLengthMm"].get("capsule_"+side,0)<=0:
        return None
    exact=raster(parts,plane,tool,pitch=.000060)
    exact.pop("region",None)
    if not exact["physicalContourClosed"]:
        return None
    return dict(mode="enclosed",member="outputs/sections/"+dpath.name,sourceSha256=native["source_sha256"],
        genuineLumenTriangles=meaningful[0]["correct"],excludedBoundaryTriangles=native["lumen_triangles"]-meaningful[0]["correct"],
        offTargetComponents=0,boundaryComparison=meaningful[0],selectedPlane=plane,actualWallTriangles=native["cut_wall_triangles"],
        truePhysicalRingCoarse=actual,truePhysicalRingConfirmed=exact,descriptor=atlas.pin(dpath),field=atlas.pin(FIELD))
    
def run():
    parts=exact_parts()
    tool=helper()
    cal=contact_readback(parts)
    base=R/"cuts/export/sections"
    result={}
    for side in ("left","right"):
        tried=[]
        # The plate includes all original plane trials. Prefer the narrow
        # physical capsule middle where its two natural attachment arcs join.
        for j in (3,2,4,1,5,0,6):
            path=base/("l2-l3-"+side+"-x-cut-"+str(j)+".json")
            native=json.loads(path.read_bytes())
            tried.append((path.name,native["lumen_triangles"]))
            if native["lumen_triangles"]<350:
                continue
            valid=candidate(side,path,parts,tool)
            if valid:
                result[side]=valid
                print(side,valid["genuineLumenTriangles"],valid["truePhysicalRingConfirmed"]["projectedBorderLengthMm"],flush=True)
                break
        if side not in result:
            print(side,"no qualifying genuinely bounded physical contour",tried,flush=True)
    out=HERE/"lumbar-exact-apposed-foraminal-proof.json"
    atlas.save(out,dict(target=TARGETS["exit"],apposedPair=atlas.pin(LEAF),signedPair=atlas.pin(FIELD),
       finiteIdenticalQuantizedPadAreas=cal,selectedSided=result))
    if len(result)!=2:
        raise ValueError("Both exact registered tissue-bounded naturally open foramina need a real transverse pick")

if __name__=="__main__":
    run()
