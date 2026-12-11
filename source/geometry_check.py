# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure physical whole topology, registered articular bone and actual endplate fit."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import dist,floor
import json
import sys
from author import atlas,HERE,LEVELS,LEVEL_SLUGS,DISCS,PRODUCTION,load
from assembly import primary,local
from discs import vertical_extent,disc_geometry,DISC_IDS,radial_point
from facets import ARTICULAR_CENTRES

PITCH=.0015
AP_SOURCE=HERE/"native-cortical-facet-source/export"

@lru_cache(maxsize=None)
def triangles(path):
    points,faces=atlas.decode_geometry(path)
    bins=defaultdict(list)
    for f in faces:
        p,q,r=[points[i] for i in f]
        u=tuple(a-b for a,b in zip(q,p))
        v=tuple(a-b for a,b in zip(r,p))
        d=u[0]*v[2]-u[2]*v[0]
        if abs(d)<1e-15:
            continue
        row=(p,u,v,d)
        for i in range(floor(min(p[0],q[0],r[0])/PITCH),floor(max(p[0],q[0],r[0])/PITCH)+1):
            for j in range(floor(min(p[2],q[2],r[2])/PITCH),floor(max(p[2],q[2],r[2])/PITCH)+1):
                bins[i,j].append(row)
    return bins

def Y(path,x,z):
    ys=[]
    for p,u,v,d in triangles(path)[floor(x/PITCH),floor(z/PITCH)]:
        dx=x-p[0]
        dz=z-p[2]
        a=(dx*v[2]-dz*v[0])/d
        b=(u[0]*dz-u[2]*dx)/d
        if a>=-1e-8 and b>=-1e-8 and a+b<=1+1e-8:
            ys.append(p[1]+a*u[1]+b*v[1])
    return (min(ys),max(ys)) if len(ys)>=2 else None

def bone(k):
    if k in ("l2","l3") and (HERE/"native-apposed-l2-l3/export"/(k+".10d")).is_file():
        return HERE/"native-apposed-l2-l3/export"/(k+".10d")
    return AP_SOURCE/(LEVEL_SLUGS[k]+".10d")

def measure():
    facets={}
    discs={}
    for i,(upper,lower) in enumerate(DISCS):
        high,low=bone(upper),bone(lower)
        key=DISC_IDS[i]
        if i<len(ARTICULAR_CENTRES):
            center=ARTICULAR_CENTRES[i]
            result={}
            for side,sign in (("left",-1),("right",1)):
                observations=[]
                for j,k in product(range(-12,13),repeat=2):
                    x=sign*(center[0]+j*.00025)
                    z=center[1]+k*.00025
                    a,b=Y(high,x,z),Y(low,x,z)
                    if a and b:
                        observations.append((a[0]-b[1],x,z,a[0],b[1]))
                near=min(observations)
                base_high=vertical_extent(upper,near[1],near[2])
                base_low=vertical_extent(lower,near[1],near[2])
                result[side]=dict(minVerticalClearanceM=near[0],baselineGapAtClosestRayM=base_high[0]-base_low[1],
                    closestRayXZ=near[1:3],opposingSurfaceY=near[3:],sampleCount=len(observations),
                    negativeClearanceRays=sum(a[0]<0 for a in observations),
                    areaWithin3mmM2=sum(a[0]<.003 for a in observations)*(.00025**2))
            facets[key]=result
        disc=local("intact",key)
        samples=[]
        for j,k in product(range(-24,25),repeat=2):
            x=j*.00067
            z=radial_point(i,0,0)[1]+k*.00042
            a,b,d=Y(high,x,z),Y(low,x,z),Y(disc,x,z)
            if a and b and d:
                samples.append((a[0]-d[1],d[0]-b[1],d[1]-d[0],x,z))
        if len(samples)<200:
            raise RuntimeError("Insufficient actual disc contact rays "+key)
        discs[key]=dict(disc=atlas.pin(disc),bones=[atlas.pin(high),atlas.pin(low)],actualRayCount=len(samples),
                 superiorMinimumGapM=min(a[0] for a in samples),inferiorMinimumGapM=min(a[1] for a in samples),
                 medianDiscThicknessM=sorted(a[2] for a in samples)[len(samples)//2],
                 maximumDiscThicknessM=max(a[2] for a in samples),interpenetratingRaysBeyondNativeQuantization=sum(a[0]<-.000004 or a[1]<-.000004 for a in samples),interpenetratingRays=sum(a[0]<0 or a[1]<0 for a in samples),
                 closestSuperiorRay=min(samples),closestInferiorRay=min(samples,key=lambda a:a[1]))
    atlas.save(HERE/"lumbar-fit-facet-and-disc-footprints.json",dict(axialDirection="positive Y cranial",
      facets=facets,discs=discs,longitudinalScope="Five modeled interbody levels through the explicitly short S1 support. Four bilateral lumbar interlevel osseous facet pairs."))
    print({k:(v["superiorMinimumGapM"],v["inferiorMinimumGapM"],v["interpenetratingRays"]) for k,v in discs.items()},flush=True)
    print({k:{s:(v["minVerticalClearanceM"],v["negativeClearanceRays"]) for s,v in a.items()} for k,a in facets.items()},flush=True)

def topology():
    raw=HERE/"native-fit-gross-apposed/export/gross-apposed-lumbar-reference.10d"
    mesh=atlas.inspect_leaf(raw)
    pts,tri=atlas.decode_geometry(raw)
    crossings=load("lumbar_geometric_screen",PRODUCTION/"anatomy-wave74/dev-term-placenta-cord-r3/crossings.py")
    cross=crossings.surface_pair_screen(pts,tri,report_limit=5000)
    atlas.save(HERE/"lumbar-indexed-native-proper-crossing-test.json",dict(gross=atlas.pin(raw),
       meshSectionSHA256=atlas.sha_mesh(raw),topology=mesh,properCrossingScreen=cross))
    print({k:v for k,v in cross.items() if k!="firstCrossings"},flush=True)

if __name__=="__main__":
    if "topology" in sys.argv:
        topology()
    else:
        measure()
