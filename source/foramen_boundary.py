# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Same-frame anatomically bounded L2/L3 foraminal dissection sources.

The regional boundary restricts its shape to the measured native tissue
clearance. Longitudinal mouths are left open. Soft boundary sectors represent
the posterior annulus/PLL and capsuloligamentous margins of the true exit.
"""
from functools import lru_cache
from math import cos,sin,pi,dist
from concurrent.futures import ThreadPoolExecutor
from author import HERE,atlas,TARGETS
from geometry_check import bone
from assembly import local
from regions import descriptor

RADIAL_COUNT=56
X=(.0122,.0131,.0145,.0160,.0180,.0200,.0220,.0235,.0245)
Y=(.0162,.0164,.0167,.0168,.0170,.0171,.0172,.0173,.0174)
Z=(-.0070,-.0070,-.0069,-.0069,-.0068,-.0068,-.0069,-.0070,-.0072)
PORTAL_PLANE=(.9659258262890683,0,.25881904510252074,-.01663014328356383)
COMPONENTS={"lower-pedicle":bone("l3"),"upper-pedicle":bone("l2"),"posterior-annulus":local("intact","l2-l3")}

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

@lru_cache(maxsize=None)
def sections(path,x):
    points,faces=atlas.decode_geometry(path)
    edges=[]
    for f in faces:
        tri=[points[i] for i in f]
        result=[]
        for p,q in zip(tri,tri[1:]+tri[:1]):
            if (p[0]<x)==(q[0]<x):
                continue
            a=(x-p[0])/(q[0]-p[0])
            result.append(tuple(p[k]+a*(q[k]-p[k]) for k in (1,2)))
        if len(result)==2:
            edges.append(result)
    return edges

def ray(origin,direction,edges):
    candidates=[]
    for p,q in edges:
        edge=(q[0]-p[0],q[1]-p[1])
        denominator=cross(direction,edge)
        if abs(denominator)<1e-14:
            continue
        delta=(p[0]-origin[0],p[1]-origin[1])
        radius=cross(delta,edge)/denominator
        along=cross(delta,direction)/denominator
        if radius>1e-7 and -1e-8<=along<=1+1e-8:
            candidates.append(radius)
    return min(candidates,default=None)

def widths(sign):
    rings=[]
    evidence=[]
    for x,y,z in zip(X,Y,Z):
        slices={name:sections(source,sign*x) for name,source in COMPONENTS.items()}
        ring=[]
        for i in range(RADIAL_COUNT):
            t=-2*pi*i/RADIAL_COUNT
            direction=(cos(t),sin(t))
            hit=sorted((r,k) for k,edges in slices.items() if (r:=ray((y,z),direction,edges)) is not None)
            measured,bone_id=hit[0] if hit else (None,None)
            # Anatomical axis controls are a soft boundary limit. The specimen
            # ray restricts the channel wherever cortical or annular tissue
            # lies closer. The upper/lower poles are recognized individually.
            soft=(1+.076*cos(3*t+.60)-.067*sin(t))/(((direction[0]/.0130)**2+(direction[1]/.0082)**2)**.5)
            radius=min(soft,measured-.00055) if measured else soft
            if radius<.0019:
                raise RuntimeError(f"Requested foramen overlaps actual tissue near {(x,y,z,t,measured)}")
            ring.append((radius,direction))
            evidence.append(dict(stationM=(sign*x,y,z),angleRadians=t,measuredNativeTissueRayM=measured,
                anatomicalSource=bone_id if measured and measured<soft+.00055 else
                    ("posterior-annulus-and-ligamentous-margin" if direction[1]>0 else "facet-capsuloligamentous-margin"),
                actualBoundaryRadiusM=radius,nativeClearanceM=measured-radius if measured else None))
        rings.append(ring)
    return rings,evidence

def make(sign):
    side="right" if sign>0 else "left"
    chart,evidence=widths(sign)
    rows=atlas.HEADER.copy()
    # Travel through the tissue profile around both natural mouths. Closed
    # meridional loop has an exterior wall, lips, and interior lumen surface.
    rings=[]
    web=((0,.55),(0,1),(.07,1),(.20,1),(.35,1),(.50,1),(.65,1),(.80,1),(.93,1),
          (1,1),(1,.55),(1,0),(.93,0),(.80,0),(.65,0),(.50,0),(.35,0),(.20,0),(.07,0),(0,0),(0,.55))
    def interpolate(u):
        pos=u*(len(X)-1)
        i=min(len(X)-2,int(pos))
        v=pos-i
        x=X[i]+(X[i+1]-X[i])*v
        y=Y[i]+(Y[i+1]-Y[i])*v
        z=Z[i]+(Z[i+1]-Z[i])*v
        return i,v,x,y,z
    for u,skin in web:
        i,v,x,y,z=interpolate(u)
        ring=[]
        for (a,(d1,d2)),(b,_) in zip(chart[i],chart[i+1]):
            radius=(1-v)*a+v*b+.0018*skin
            ring.append((sign*x,y+radius*d1,z+radius*d2))
        if sign<0:
            ring=ring[:1]+ring[:0:-1]
        rings.append(ring)
    name="foraminal_tissue_boundary"
    rows.append(atlas.invoke(name,"manifold.loft",
        '{sections:'+atlas.vibe_data(rings)+',interpolation:"linear",caps:false}'))
    sealed=atlas.seal_mesh(rows,name,side,TARGETS["exit"],48)
    path=HERE/("native-foramen-boundary-fitted-"+side)
    atlas.execute_vibe(path,atlas.source(rows,sealed),"regional-foramen-tissue.hmc")
    file=path/"export"/(side+"-section-source.10d")
    # Candidate section through the true medial aperture, not along the open pathway.
    plane=PORTAL_PLANE if sign>0 else (-PORTAL_PLANE[0],0,PORTAL_PLANE[2],PORTAL_PLANE[3])
    rows=atlas.HEADER.copy()
    outputs={}
    inputs=[]
    descriptor(rows,outputs,inputs,file,plane,"oblique-"+side+"-l2-l3-registered-foraminal-egress","sections")
    atlas.execute_vibe(path/"cut",atlas.source(rows,outputs,[(key,kind) for key,kind,_ in inputs]),"foraminal-oblique.hmc",inputs)
    atlas.save(path/"physical-registration.json",dict(side=side,anatomicalAnchors=[atlas.pin(p) for p in COMPONENTS.values()],
        fullSignedRegionalBoundary=atlas.pin(file),trueUnderlyingAnatomicalTerrestrialTrace=evidence,
        actualRefinedSectionABCD=plane,openMouthsM=[[sign*X[0],Y[0],Z[0]],[sign*X[-1],Y[-1],Z[-1]]],
        scope="Registered soft-tissue margin completion similarly to prior W63 pair for local optical depiction. The exact primary remains genuine open adjacent anatomy; only regions where modeled connective tissue is absent add estimated closure sectors."))

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(make,(-1,1)))
