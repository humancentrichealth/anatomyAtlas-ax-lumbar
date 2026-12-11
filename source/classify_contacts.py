# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Distinguish native opposed finite contact from actual physical penetration."""
from collections import Counter
import json
from math import hypot
from author import HERE,atlas
from apposed import pad_calibration
from strata import material_ranges

def run():
    p=HERE/"native-fit-gross-apposed/export/gross-apposed-lumbar-reference.10d"
    report=json.loads((HERE/"lumbar-indexed-native-proper-crossing-test.json").read_bytes())
    hits=report["properCrossingScreen"]["firstCrossings"]
    if report["meshSectionSHA256"]!=atlas.sha_mesh(p) or len(hits)!=report["properCrossingScreen"]["crossingPairs"]:
        raise RuntimeError("The complete input crossing list is required for native classification")
    ranges,_=material_ranges(p)
    roles=("l1","l2","l3","l4","l5","s1","disc-l1-l2","nucleus-l1-l2","disc-l2-l3","nucleus-l2-l3",
        "disc-l3-l4","nucleus-l3-l4","disc-l4-l5","nucleus-l4-l5","disc-l5-s1","nucleus-l5-s1","capsule-left","capsule-right")
    rr=list(sorted(ranges.values(),key=lambda x:x["firstIndex"]))
    if len(rr)!=len(roles):
        raise ValueError("Unexpected hierarchical full native mesh range structure")
    by_face=[None]*report["properCrossingScreen"]["triangleCount"]
    for role,row in zip(roles,rr):
        for k in range(row["firstIndex"]//3,(row["firstIndex"]+row["indexCount"])//3):
            by_face[k]=role
    pads={p["id"]:p for p in pad_calibration()}
    count=Counter()
    bad=[]
    for hit in hits:
        r1,r2=map(by_face.__getitem__,hit["triangles"])
        if r2 in ("l2","l3") and r1 not in ("l2","l3"):
            r1,r2=r2,r1
            bone,soft=hit["triangleVertices"][::-1]
        else:
            bone,soft=hit["triangleVertices"]
        if r1 not in ("l2","l3") or r2 not in pads:
            bad.append(dict(bone=r1,soft=r2,hit=hit))
            continue
        d=pads[r2]
        y=d["upper" if r1=="l2" else "lower"]
        # Because all coordinates belong to the same quantized mesh, native
        # plateau identity is exact. Compare the actual side of every vertex.
        bvals=[v[1] for v in bone]
        svals=[v[1] for v in soft]
        contacts=set(bvals)&set(svals)
        contacts={v for v in contacts if abs(v-y)<.000004}
        contact=next(iter(contacts)) if len(contacts)==1 else None
        cx,cz=d["center"]
        rx,rz=d["guard"]
        in_support=any(hypot((v[0]-cx)/rx,(v[2]-cz)/rz)<=1.001 for v in soft)
        clear=contact is not None and (
            min(bvals)>=contact and max(svals)<=contact if r1=="l2"
            else max(bvals)<=contact and min(svals)>=contact)
        if not clear or not in_support:
            bad.append(dict(bone=r1,soft=r2,hit=hit,intendedPlaneM=y,nativeSameQuantizedY=contact,actualOpposingHalfSpaces=clear,inGuardFootprint=in_support))
        else:
            count[r1+"-"+r2]+=1
    atlas.save(HERE/"lumbar-indexed-native-contact-classification.json",dict(nativeGross=atlas.pin(p),
        meshSectionSHA256=report["meshSectionSHA256"],rawIntersectionCandidates=len(hits),
        approvedOnlyAtExactlySharedQuantizedApposition=dict(count),unapprovedProperCrossings=len(bad),
        firstUnapproved=bad[:18],
        rule="Each accepted pair is limited to an exact common quantized Y, both real paired material parts on opposite closed half-spaces, and the actual apposition footprint. No numerical penetration tolerance is used."))
    print(len(hits),dict(count),len(bad),flush=True)

if __name__=="__main__":
    run()
