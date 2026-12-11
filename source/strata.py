# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Read actual indexed nucleus and annulus material submeshes on the primary."""
import json
from math import dist
from struct import unpack_from
from hashlib import sha256
from author import atlas,HERE,ASSET
from assembly import primary,local
from sections import DISC_IDS,optic_source

def header(path):
    raw=path.read_bytes()
    table,n=unpack_from("<II",raw,56)
    for k in range(table,table+n*24,24):
        offset,length=unpack_from("<II",raw,k+4)
        if raw[offset:offset+4] in (b"MAT1",b"MAT2",b"MAT3",b"MAT4"):
            return raw[offset:offset+length]
    raise ValueError("No native material and semantic submesh table")

def material_ranges(path):
    raw=header(path)
    magic=raw[:4].decode("ascii")
    nmaterials,nranges,stride,row_stride=unpack_from("<IIII",raw,8)
    assert row_stride==24
    # Native MAT1–MAT4 24 byte header, material ID + RGBA and indexed ranges.
    bytes_material={unpack_from("<Q",raw,24+i*stride)[0]:raw[24+i*stride:24+(i+1)*stride]
                    for i in range(nmaterials)}
    result={}
    for k in range(24+nmaterials*stride,len(raw),row_stride):
        start,count,material,sem=unpack_from("<IIQQ",raw,k)
        result[sem]=dict(firstIndex=start,indexCount=count,triangleCount=count//3,materialId=material,
                          semanticHashHex=f"{sem:016x}",materialRecordSHA256=sha256(bytes_material[material]).hexdigest())
    if len(result)!=nranges:
        raise ValueError("Duplicate semantic submesh IDs")
    return result,magic

def prove(path=None):
    path=path or primary()
    ranges,magic=material_ranges(path)
    pts,tri=atlas.decode_geometry(path)
    result={}
    def region_vertices(row):
        start=row["firstIndex"]//3
        end=start+row["triangleCount"]
        ids={v for face in tri[start:end] for v in face}
        return [pts[v] for v in ids]
    def bounds(points):
        return [f(p[k] for p in points) for f in (min,max) for k in range(3)]
    groups=[(row,region_vertices(row)) for row in ranges.values()]
    registry=[(row,vertices,bounds(vertices)) for row,vertices in groups]
    def exact_native_submesh(witness):
        view=bounds(witness)
        match=min(registry,key=lambda region:max(abs(a-b) for a,b in zip(region[2],view)))
        row,vertices,encoded=match
        if max(abs(a-b) for a,b in zip(encoded,view))>.000025:
            raise ValueError("Native material range has no exact world-space bounds match")
        return row,vertices
    for i,key in enumerate(DISC_IDS):
        lig=ASSET+"#nucleus-"+key
        ann=ASSET+"#disc-"+key
        nucleus=HERE/(("native-apposed-nucleus-" if key=="l2-l3" else "native-fit-nucleus-")+key)/"export"/(key+"-nucleus-physical-solid.10d")
        witness,nfaces=atlas.decode_geometry(nucleus)
        n,vertices=exact_native_submesh(witness)
        actual_annulus,_=atlas.decode_geometry(local("intact",key))
        a,_=exact_native_submesh(actual_annulus)
        residual=max(min(dist(p,q) for q in vertices) for p in witness)
        if residual>.000025 or n["triangleCount"]!=len(nfaces) or len(vertices)!=len(witness):
            raise ValueError("Active native nucleus submesh range does not equal the individually registered nucleus")
        if n["materialId"]==a["materialId"]:
            raise ValueError("Native annulus and nucleus did not preserve separate material strata")
        optic=optic_source(i)
        optic_equal=optic.is_file() and header(optic)==header(path) and atlas.sha_mesh(optic)==atlas.sha_mesh(path)
        result[key]=dict(nucleusIRI=lig,annulusIRI=ann,nucleusIndexRange=n,apposedAnnulusIndexRange=a,
           nuclearBoundaryOutsideSurfaceExactReference=atlas.pin(nucleus),quantizedBoundaryMaxResidualM=residual,
           intrinsicRadialNucleusRange=[0,.56],intrinsicRadialAnnulusRange=[.56,1],
           nativeCoreVertexCount=len(vertices), canonicalSkl2IriHashHex=f"{atlas.q_hash(lig):016x}",wholeMeshFocusedOpticMatAndGeometryByteEqual=optic_equal)
    path_out=HERE/("lumbar-native-material-and-radial-strata.json" if path==primary() else "lumbar-gross-material-and-radial-strata.json")
    atlas.save(path_out,dict(actualPrimary=atlas.pin(path),materialSectionMagic=magic,materialSectionSha256=sha256(header(path)).hexdigest(),
       meshSectionSha256=atlas.sha_mesh(path),regions=result,
       scope="One native shared interface shell per disc nucleus, continuous solid bulk occupancy. Native material and actual index ranges distinguish the five nuclei from their outer annulus envelopes."))
    return path_out

if __name__=="__main__":
    import sys
    from pathlib import Path
    print(prove(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else None))
