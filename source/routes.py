# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Restricted native signed route readback for actual vertebral canal and foraminal exits."""
from collections import deque
from itertools import product
from math import dist,radians,cos,sin
import sys
from author import HERE,atlas,r5,LEVELS,TARGETS
from assembly import primary
from regions import leaf
from geometry_check import bone,Y

def shortest(field,start,target,allow,axis_only=False):
    shape,spacing,sd,w,idx=atlas.decode_field(field)
    node=idx(start)
    if sd(node)<=0:
        raise ValueError(f"Input anchor sign failure {start}: {sd(node)}")
    steps=[tuple(s*v for v in edge) for edge in product((0,1),repeat=3)
           if (sum(edge)==1 if axis_only else any(edge)) for s in (-1,1)]
    parents={node:None}
    queue=deque([node])
    while queue:
        current=queue.popleft()
        if target(current,w(current)):
            path=[current]
            while parents[path[-1]] is not None:
                path.append(parents[path[-1]])
            path.reverse()
            world=[w(p) for p in path]
            return dict(grid=shape,pitchM=spacing,requestedStartM=start,terrainNodes=len(parents),
                        pathM=world,physicalEndpointM=world[-1],nativeMinSignedM=min(sd(p) for p in path),
                        routeLengthM=sum(dist(a,b) for a,b in zip(world,world[1:])))
        for move in steps:
            q=tuple(i+d for i,d in zip(current,move))
            if q not in parents and all(0<=i<n for i,n in zip(q,shape)) and allow(w(q)) and sd(q)>0:
                parents[q]=current
                queue.append(q)
    raise ValueError(f"No restricted signed continuation from {start}")

def axial():
    src=primary()
    field=src.with_suffix(".sdfb")
    shape,step,phi,meter,index=atlas.decode_field(field)
    named={}
    for key in LEVELS[:-1]:
        y,z,a=r5.PLACEMENT[key]
        p=(0,y-sin(radians(a))*r5.CANAL_Z*.01,z+cos(radians(a))*r5.CANAL_Z*.01)
        ix=index(p)
        named[key]=dict(referenceAnchorM=p,nativeAnchorM=meter(ix),signedDistanceM=phi(ix))
        if phi(ix)<=0:
            raise RuntimeError(f"Closed native lumbar canal at {key}")
    legs={}
    keys=LEVELS[:-1]
    for upper,lower in zip(keys,keys[1:]):
        goal=index(named[lower]["referenceAnchorM"])
        a,b=named[upper]["nativeAnchorM"][1],named[lower]["nativeAnchorM"][1]
        legs[upper+"-"+lower]=shortest(field,named[upper]["referenceAnchorM"],lambda i,p:i==goal,
            lambda p:abs(p[0])<.0046 and -.022<p[2]<-.001 and b-.002<=p[1]<=a+.002,True)
    starts=dict(cranial=named["l1"]["referenceAnchorM"],caudal=named["l5"]["referenceAnchorM"])
    for name,anchor in starts.items():
        ylimit=.083 if name=="cranial" else -.089
        legs[name+"-natural-continuation"]=shortest(field,anchor,
            lambda i,p:p[1]>=ylimit if name=="cranial" else p[1]<=ylimit,
            lambda p:abs(p[0])<.0046 and -.024<p[2]<-.003,True)
    atlas.save(HERE/"native-axial-canal-route.json",dict(target=TARGETS["canal"],leaf=atlas.pin(src),
      signedWholeField=atlas.pin(field),levelAnchors=named,actualPositiveSegments=legs,
      regionalL2=atlas.pin(leaf("l2")),regionalL3=atlas.pin(leaf("l3")),
      scope="L1–L5 central route uses only positive native cells inside a restricted sagittal axial band and confirms individual L2 and L3."))

def exit_routes(apposed=False):
    src=(HERE/"native-apposed-l2-l3/export/apposed_pair-section-source.10d") if apposed else leaf("foramen")
    field=src.with_name("apposed_pair.sdfb" if apposed else "foramen.sdfb")
    shape,step,phi,w,idx=atlas.decode_field(field)
    routes={}
    for side,sign in (("left",-1),("right",1)):
        candidates=[]
        for y,z in product((.0167,.0175,.0155),(-.0069,-.0075,-.0060)):
            origin=(sign*.0145,y,z)
            if phi(idx(origin))<=0:
                continue
            try:
                path=shortest(field,origin,lambda i,p:i[0]==(shape[0]-1 if sign==1 else 0),
                      lambda p:.0095<=p[1]<=.0235 and -.014<=p[2]<=.001 and sign*p[0]>=.012,True)
            except ValueError:
                continue
            candidates.append(path)
        if not candidates:
            raise RuntimeError(f"No legitimate {side} radial route from between the measured pedicles")
        winner=max(candidates,key=lambda c:(c["nativeMinSignedM"],-c["routeLengthM"]))
        plane_x=sign*.0187
        closest=min(winner["pathM"],key=lambda p:abs(p[0]-plane_x))
        from foramen_boundary import sections,ray
        radial_anchor=(.0170,-.0068)
        measurement_x=sign*.0160
        high=Y(bone("l2"),measurement_x,radial_anchor[1])
        low=Y(bone("l3"),measurement_x,radial_anchor[1])
        upper=high[0]-radial_anchor[0] if high else None
        lower=radial_anchor[0]-low[1] if low else None
        clearance=upper+lower if upper is not None and lower is not None else None
        winner.update(registeredPlaneTargetX=plane_x,measuredNearbyRoutePointM=closest,
                      nativePedicleClearanceYMetres=clearance,upperAndLowerRayDistancesM=[upper,lower],actualRadialMeasureAnchorXYZ=(measurement_x,*radial_anchor))
        routes[side]=winner
    atlas.save(HERE/("native-apposed-foraminal-exit-route.json" if apposed else "native-foraminal-exit-route.json"),dict(target=TARGETS["exit"],nativeAdjacency="L2–L3",
        sameFrameCorticalDiscSource=atlas.pin(src),sameFrameNativeField=atlas.pin(field),sides=routes,
        measuredBonyPlane="Sagittal X = ±18.7 mm. Native ray endpoints reference exact regional cortical profiles.",
        anatomy="Positive selected interlevel Y/Z band continues toward the corresponding lateral boundary. No free sleeve or artificial end closure."))
    print({k:(v["requestedStartM"],v["physicalEndpointM"],v["nativePedicleClearanceYMetres"]) for k,v in routes.items()},flush=True)

if __name__=="__main__":
    if "axial" in sys.argv:
        axial()
    else:
        exit_routes("apposed" in sys.argv)
