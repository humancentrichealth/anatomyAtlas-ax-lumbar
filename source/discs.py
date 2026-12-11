# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact axial ray registration of modeled native soft discs against cortical endplates."""
from collections import defaultdict
from functools import lru_cache
from math import sin,cos,pi,floor
from author import atlas,HERE,ASSET,DISCS,bone_leaf,r5

PITCH=.002
CLEARANCE=.00066
DISC_IDS=[a+"-"+b for a,b in DISCS]
Y_CENTRES={}

@lru_cache(maxsize=None)
def ray_model(level):
    points,faces=atlas.decode_geometry(bone_leaf(level))
    tiles=defaultdict(list)
    for triangle in faces:
        p,q,r=[points[i] for i in triangle]
        u=[a-b for a,b in zip(q,p)]
        v=[a-b for a,b in zip(r,p)]
        det=u[0]*v[2]-u[2]*v[0]
        if abs(det)<1e-15:
            continue
        row=(p,u,v,det)
        for i in range(floor(min(p[0],q[0],r[0])/PITCH),floor(max(p[0],q[0],r[0])/PITCH)+1):
            for j in range(floor(min(p[2],q[2],r[2])/PITCH),floor(max(p[2],q[2],r[2])/PITCH)+1):
                tiles[i,j].append(row)
    return tiles

def vertical_extent(level,x,z):
    rows=ray_model(level)
    hits=[]
    for p,u,v,d in rows[floor(x/PITCH),floor(z/PITCH)]:
        dx=x-p[0]
        dz=z-p[2]
        s=(dx*v[2]-dz*v[0])/d
        t=(u[0]*dz-u[2]*dx)/d
        if s>=-1e-9 and t>=-1e-9 and s+t<=1+1e-9:
            hits.append(p[1]+s*u[1]+t*v[1])
    return (min(hits),max(hits)) if len(hits)>=2 else None

def radial_point(idx,radius,theta):
    upper,lower=DISCS[idx]
    xwid=(.0190,.0198,.0209,.0216,.0219)[idx]
    depth=(.0109,.0112,.0118,.0121,.0113)[idx]
    forward=(.0135+.5*(r5.PLACEMENT[upper][1]+(r5.PLACEMENT[lower][1] if lower!="s1" else -.006)))
    u=cos(theta)
    v=sin(theta)
    x=xwid*radius*u*(.92+.07*v+.04*cos(3*theta))
    z=forward+depth*radius*v+.0017*radius*(max(0.,-v)**5)
    return x,z

def disc_geometry(idx,core=False):
    upper,lower=DISCS[idx]
    chart=[]
    # Synchronized smooth radial endplates track the exact native bones.
    # Core is a distinct solid sample of the occupied radial stratum, and the
    # same triangles in reverse winding define the enucleated teaching view.
    control=((.10,0),(.26,0),(.45,0),(.68,.005),(.82,.015),(.92,.06),
            (.99,.17),(1.,.33),(1.,.66),(.99,.82),(.93,.94),(.85,.98),
            (.68,.995),(.48,1),(.27,1),(.10,1))
    asymptotic=[]
    for radius,s in control:
        ring=[]
        for j in range(64):
            theta=-2*pi*j/64
            x,z=radial_point(idx,radius*(.56 if core else 1),theta)
            a,b=vertical_extent(upper,x,z),vertical_extent(lower,x,z)
            if a is None or b is None:
                raise ValueError(f"Disc leaves a modeled endplate footprint {upper}-{lower} {x,z}")
            bottom=b[1]+CLEARANCE
            top=a[0]-CLEARANCE
            if top-bottom<.0010:
                raise ValueError(f"No genuine registered interbody clearance {upper}-{lower}: {x,z,bottom,top}")
            t=(.21+.58*s) if core else s
            y=bottom+(top-bottom)*t
            ring.append((x,y,z))
            asymptotic.append(top-bottom)
        chart.append(ring)
    return chart,min(asymptotic),max(asymptotic)

def native_disc(rows,idx,name,core=False,inward=False):
    rings,_,_=disc_geometry(idx,core)
    return atlas.loft(rows,name,rings,inside=inward)

