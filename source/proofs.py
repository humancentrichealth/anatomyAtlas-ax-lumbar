# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Independent native section comparisons for exact visible lumbar tissue and apertures."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import dist
import json
from pathlib import Path
import subprocess
import sys
from author import HERE,PRODUCTION,ASSET,TARGETS,atlas
from assembly import primary,local
from sections import DISC_IDS,optic_source,plane_for
from discs import radial_point
from regions import leaf,REGIONAL_CUTS
from foramen_boundary import PORTAL_PLANE
OCCUPANCY="tissue-occupied-dissection-interface"
NEGATIVE=PRODUCTION/"anatomy-wave76/neuro-cranial-autonomic-plexuses-r3/supervisor/independent-target-tissue.py"
POSITIVE=PRODUCTION/"anatomy-wave73/sense-bilateral-visual-chiasm-r3/supervisor/independent-native-cap-replay.py"

def command(path,*args):
    result=subprocess.run([sys.executable,"-B",str(path),*map(str,args)],cwd=PRODUCTION.parent,
                           encoding="utf8",capture_output=True,check=True)
    return json.loads(result.stdout)

def get(path):
    return json.loads(path.read_text(encoding="utf8"))

def source_field(path):
    return path.with_name(path.name.replace("-section-source","")).with_suffix(".sdfb")

def max_residual(a,b):
    from collections import defaultdict
    from itertools import product
    from math import floor
    scale=.0001
    cell=lambda p:tuple(floor(v/scale) for v in p)
    buckets=defaultdict(list)
    for point in b:
        buckets[cell(point)].append(point)
    offsets=tuple(product((-1,0,1),repeat=3))
    def nearest(p):
        q=cell(p)
        candidates=(hit for delta in offsets for hit in buckets.get(tuple(i+d for i,d in zip(q,delta)),()))
        return min((dist(p,hit) for hit in candidates),default=float("inf"))
    return max(nearest(p) for p in a)

@lru_cache(maxsize=None)
def mesh_points(source):
    return atlas.decode_geometry(source)[0]

def primary_points_at(source,pts):
    lo=[min(p[i] for p in pts)-.0002 for i in range(3)]
    hi=[max(p[i] for p in pts)+.0002 for i in range(3)]
    return [p for p in mesh_points(source) if all(lo[i]<=p[i]<=hi[i] for i in range(3))]

def cached_disc_cap(idx):
    key=DISC_IDS[idx]
    optic=optic_source(idx)
    enuc=local("enucleated",key)
    nucleus=HERE/(("native-apposed-nucleus-" if key=="l2-l3" else "native-fit-nucleus-")+key)/"export"/(key+"-nucleus-physical-solid.10d")
    plane=plane_for(idx)
    p=HERE/(key+"-apposed-cap-geometry-readback.json")
    if not p.is_file():
        negative=command(NEGATIVE,optic,source_field(optic),nucleus,*plane)
        positive=command(POSITIVE,enuc,source_field(enuc),*plane)
        atlas.save(p,dict(intactNegativeTissue=negative,enucleatedPositiveInterface=positive))
    result=get(p)
    return result["intactNegativeTissue"],result["enucleatedPositiveInterface"]

def proof_disc(idx):
    key=DISC_IDS[idx]
    crown=primary()
    optic=optic_source(idx)
    opaque=local("intact",key)
    enuc=local("enucleated",key)
    nucleus=HERE/(("native-apposed-nucleus-" if key=="l2-l3" else "native-fit-nucleus-")+key)/"export"/(key+"-nucleus-physical-solid.10d")
    plane=plane_for(idx)
    root=HERE/"native-apposed-definitive-cuts/export/sections"
    descriptor_name=key+"-registered-nucleus-teaching-dissection"
    section= root/(descriptor_name+".json")
    tissue_name=key+"-registered-intact-optic-tissue"
    tissue=root/(tissue_name+".json")
    a=get(section)
    t=get(tissue)
    if atlas.sha_mesh(crown)!=atlas.sha_mesh(optic):
        raise ValueError("Full 56 primary mesh and 48 focused optic geometry differ")
    if atlas.sha(source_field(opaque))!=atlas.sha(source_field(optic)):
        raise ValueError("Focused optic changed the registered disc field")
    negative,positive=cached_disc_cap(idx)
    groups=positive["connectedPositiveCapGroups"]
    if len(groups)!=1 or positive["rawLumenTriangles"]!=a["lumen_triangles"]:
        raise ValueError("Enucleated interface enumerates unrelated aperture components "+key)
    inside=groups[0]["exactContourCentroids"]
    filling=negative["qualifiedTissueTriangles"]
    if min(filling,t["cut_wall_triangles"],a["cut_wall_triangles"])<200 or inside<350:
        raise ValueError("Actual lumen/intact qualifying floor failed "+key)
    op=mesh_points(opaque)
    dp=mesh_points(enuc)
    np=mesh_points(nucleus)
    outer=max_residual(op,dp)
    rest=max_residual(np,dp)
    reg=max_residual(op,primary_points_at(crown,op))
    if max(outer,reg,rest)>.000040:
        raise ValueError(f"Exact native contour or solid shell registration fails: {key} {outer,reg,rest}")
    x,z=radial_point(idx,0,0)
    anchor=(x,-plane[3],z)
    sign={}
    for state,path in (("intact",optic),("enucleated",enuc),("whole",crown)):
        shape,spacing,signed,world,index=atlas.decode_field(source_field(path))
        ix=index(anchor)
        sign[state]={"nearestNativePoint":world(ix),"signedDistanceM":signed(ix),"spacingM":spacing}
        if state=="enucleated":
            sign[state]["boundedNativeInterior"]=atlas.flood_14(ix,shape,signed,world)
            if sign[state]["boundedNativeInterior"]["boundaryEscape"]:
                raise ValueError(f"Native teaching interface leaks to exterior {key}")
    if sign["intact"]["signedDistanceM"]>=0:
        raise ValueError("Intact nucleus samples were not solid")
    out=HERE/(key+"-occupied-disc-interface-receipt.json")
    atlas.save(out,dict(target=TARGETS["nucleus"],label=key,compartmentOccupancy=OCCUPANCY,
        radialDepth=[0,.56],intrinsicRadialConvention="Endplate-attached centerline to actual renal outer annular contour in the X/Z cross section. Core axial band 21–79% of the local disc height.",
        primary=atlas.pin(crown),wholeIntactFocusedSource=atlas.pin(optic),intactField=atlas.pin(source_field(optic)),
        separateIntactPhysicalSource=atlas.pin(opaque),enucleatedSource=atlas.pin(enuc),
        enucleatedField=atlas.pin(source_field(enuc)),nucleusPhysicalFill=atlas.pin(nucleus),
        exactPlane=plane,signedAnchors={"requestedM":anchor,**sign},qualifiedIntactCoreCentroids=filling,
        qualifiedTeachingInterfaceCentroids=inside,intactRawPickTriangles=t["cut_wall_triangles"],
        enucleatedRawInterfaceTriangles=a["lumen_triangles"],registration=dict(wholeToExactNativeDiscM=reg,
          intactToDissectedOuterM=outer,actualSolidFillingToEnucleatedWallM=rest),
        nativeFillingClassifier=negative,nativeInterfaceClassifier=positive))
    return dict(mode="occupied-interface",member="outputs/sections/"+section.name,
        sourceSha256=a["source_sha256"],genuineLumenTriangles=inside,excludedBoundaryTriangles=a["lumen_triangles"]-inside,
        offTargetComponents=0,boundaryComparison=groups[0],intactPrimarySha256=atlas.sha(crown),
        intactTissueSourceSha256=atlas.sha(optic),intactTissueSection="outputs/sections/"+tissue.name,
        intactTissueIri=atlas.WALL,qualifiedIntactTissueTriangles=filling,radialDepth=[0,.56],
        intactRegistrationEvidence=atlas.pin(out),sameCoordinateInterfaceProof=atlas.pin(out),cutawayReceipt=atlas.pin(out),
        artifacts=[atlas.pin(out)])

def proof_canal():
    src=leaf("l3")
    name,plane=REGIONAL_CUTS["l3"]
    dpath=HERE/"native-regional-cuts-apposed/export/sections"/(name+".json")
    d=get(dpath)
    p=command(POSITIVE,src,source_field(src),*plane)
    groups=p["connectedPositiveCapGroups"]
    if len(groups)!=1 or p["rawLumenTriangles"]!=d["lumen_triangles"] or not p["closedNativeContourAreasMm2"]:
        raise ValueError("L3 signed canal aperture registration or classification mismatch")
    inside=groups[0]["exactContourCentroids"]
    if inside<350:
        raise ValueError("True bony L3 canal triangle floor failed")
    whole=primary()
    points=mesh_points(src)
    reg=max_residual(points,primary_points_at(whole,points))
    if reg>.000025:
        raise ValueError("Exact L3 source mesh is not a registered subregion")
    out=HERE/"lumbar-l3-canal-physical-and-signed-proof.json"
    atlas.save(out,dict(target=TARGETS["canal"],selectedRegisteredSource=atlas.pin(src),
       primary=atlas.pin(whole),field=atlas.pin(source_field(src)),plane=plane,meshVertexRegistrationM=reg,
       physicalSourceCapWitness=p,actualWholeRoutes=atlas.pin(HERE/"native-axial-canal-route.json"),
       intrinsicAnatomy="Enclosed L3 transverse ring with open longitudinal continuation. The positive route follows all five levels."))
    return dict(mode="enclosed",member="outputs/sections/"+dpath.name,sourceSha256=d["source_sha256"],
        genuineLumenTriangles=inside,excludedBoundaryTriangles=d["lumen_triangles"]-inside,
        offTargetComponents=0,boundaryComparison=groups[0],artifacts=[atlas.pin(out),atlas.pin(HERE/"native-axial-canal-route.json")])

def proof_exit(side):
    comparison=HERE/"lumbar-exact-apposed-foraminal-proof.json"
    actual=get(comparison)["selectedSided"][side]
    src=HERE/"native-apposed-l2-l3/export/apposed_pair-section-source.10d"
    field=src.with_name("apposed_pair.sdfb")
    routes=HERE/"native-apposed-foraminal-exit-route.json"
    side_data=get(routes)["sides"][side]
    original=HERE/"native-foraminal-exit-route.json"
    contour=HERE/"fitted-foramen-physical-plane-sweep.json"
    primary_path=primary()
    vertices=mesh_points(src)
    registration=max_residual(vertices,primary_points_at(primary_path,vertices))
    if registration>.000025 or side_data["nativeMinSignedM"]<=0:
        raise ValueError("Apposed pair must be an actual registered subset and anatomical egress must remain positive")
    out=HERE/("lumbar-l2-l3-"+side+"-foraminal-egress-proof.json")
    atlas.save(out,dict(target=TARGETS["exit"],side=side,intactWholeNativePrimary=atlas.pin(primary_path),
       nativePairToPrimaryMaxVertexResidualM=registration,sameFrameNativePair=atlas.pin(src),
       signedField=atlas.pin(field),apposedNativeTransverseBoundary=actual,finiteContactProof=atlas.pin(comparison),
       apposedSignedRoutes=atlas.pin(routes),originalNaturallyOpenSignedRoutes=atlas.pin(original),originalExactUnenclosedPlaneSweep=atlas.pin(contour),
       scope="Actual cortical, interbody disc and attached posterior facet capsule bound the native transverse aperture. The pathway is lateral and naturally open in three dimensions."))
    return dict(mode="enclosed",member=actual["member"],sourceSha256=actual["sourceSha256"],
       genuineLumenTriangles=actual["genuineLumenTriangles"],excludedBoundaryTriangles=actual["excludedBoundaryTriangles"],
       offTargetComponents=actual["offTargetComponents"],boundaryComparison=actual["boundaryComparison"],
       artifacts=[atlas.pin(out),atlas.pin(routes),atlas.pin(comparison)])

def result():
    with ThreadPoolExecutor(max_workers=3) as pool:
        discs=list(pool.map(proof_disc,range(5)))
    canal=proof_canal()
    exits={s:proof_exit(s) for s in ("left","right")}
    atlas.save(HERE/"all-five-disc-targets-and-bilateral-exits.json",dict(intervertebralNuclei=dict(zip(DISC_IDS,discs)),bilateralForaminalExits=exits))
    review={TARGETS["nucleus"]:discs[1],TARGETS["canal"]:canal,TARGETS["exit"]:exits["left"]}
    atlas.save(HERE/"target-reviews.json",dict(targetReviews=review))
    return review

if __name__=="__main__":
    if "cache" in sys.argv:
        with ThreadPoolExecutor(max_workers=4) as pool:
            print([(n["qualifiedTissueTriangles"],p["rawLumenTriangles"]) for n,p in pool.map(cached_disc_cap,range(5))],flush=True)
    else:
        result()
