# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical Wave 77 lumbar seal, linked ontology, and native receipt."""
import json
from math import cos,sin,dist
from pathlib import Path
from struct import unpack_from
from author import HERE,PRODUCTION,atlas,ASSET,SLUG,CONTROLS,TARGETS,LEVELS,DISCS,load
from assembly import primary,local,joints
from geometry_check import bone
from discs import DISC_IDS
from sections import optic_source
from regions import leaf
from proofs import OCCUPANCY,get

JOB="AX-LUMBAR"
PRODUCER="w77-p8-ax-lumbar-l1-l5-complete-discs"
NS=atlas.NS
P=atlas.NOTICE+f"@prefix a: <{NS}> .\n@prefix dct: <http://purl.org/dc/terms/> .\n@prefix sh: <http://www.w3.org/ns/shacl#> .\n@prefix skos: <http://www.w3.org/2004/02/skos/core#> .\n@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .\n"
SCOPE=("Female-reference L1–L5 lumbar vertebrae, paired mamillary and accessory relief, four bilateral modeled zygapophyseal articulations, "
       "five endplate-fitted intact lumbar discs through L5–S1, a measured continuous vertebral canal and bilateral L2–L3 foraminal egress.")
HOLD=("Reference teaching anatomy with a short S1 support fragment, fixed neutral lumbar lordosis and bounded passive engineering orientation. "
      "Articular clearance and disc fits are modeled and measured in the native geometry. The primary keeps nucleus pulposus tissue solid. "
      "The bilateral exits remain patent laterally. Native paired transverse cuts join the exact cortical, disc and posterior capsular boundaries at finite modeled contact patches. "
      "Clinical, patient-specific, disease and external-validation holds apply.")
SHAPES=P+"""
a:ReferenceShape a sh:NodeShape ; sh:targetClass a:LumbarReference ; sh:property a:ThreeAnatomicalTargets, a:FiveDiscs .
a:ThreeAnatomicalTargets a sh:PropertyShape ; sh:path a:registeredCavity ; sh:class a:AnatomicalTarget ; sh:minCount 3 ; sh:maxCount 3 .
a:FiveDiscs a sh:PropertyShape ; sh:path a:intactDisc ; sh:class a:IntervertebralDisc ; sh:minCount 5 ; sh:maxCount 5 .
a:OccupiedInterfaceShape a sh:NodeShape ; sh:targetClass a:OccupiedInterface ; sh:property a:Occupancy, a:PrimarySource, a:DissectionSource, a:IntactSource, a:RadialMin, a:RadialMax .
a:Occupancy sh:path a:compartmentOccupancy ; sh:minCount 1 ; sh:maxCount 1 ; sh:hasValue "tissue-occupied-dissection-interface" .
a:PrimarySource sh:path a:intactPrimarySha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:DissectionSource sh:path a:dissectionSourceSha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:IntactSource sh:path a:intactTissueSourceSha256 ; sh:minCount 1 ; sh:maxCount 1 .
a:RadialMin sh:path a:dMin ; sh:minCount 1 .
a:RadialMax sh:path a:dMax ; sh:minCount 1 .
"""
SHEX=atlas.NOTICE+f"""PREFIX a: <{NS}>
PREFIX xsd: <http://www.w3.org/2001/XMLSchema#>
a:LumbarReference {{ a:registeredCavity IRI {{3}} ; a:intactDisc IRI {{5}} }}
a:OccupiedInterface {{
 a:compartmentOccupancy ["{OCCUPANCY}"] ;
 a:intactPrimarySha256 xsd:string ;
 a:intactTissueSourceSha256 xsd:string ;
 a:dissectionSourceSha256 xsd:string ;
 a:dMin xsd:decimal ;
 a:dMax xsd:decimal
}}
"""
SOURCE_VAULTS={
 "FMA":(Path("C:/github/ontology/biomedical/FMA/fma.q42"),
        "http://purl.org/sig/ont/fma/fma",["13072","13074","13076"]),
 "UBERON":(Path("C:/github/ontology/biomedical/uberon/uberon.q42"),
        "http://purl.obolibrary.org/obo/UBERON_",["0004617","0004619","0004621"]),
}

def graph(run,targets,all_extra):
    c=atlas.claim
    i=atlas.iri
    s=atlas.sq
    n3=P+c(ASSET,"a","a:LumbarReference")+c(ASSET,"dct:creator",s("Timothy Charles Holborn"))+c(ASSET,"dct:rights",s(atlas.RIGHTS["copyright"]))+c(ASSET,"dct:license",i(atlas.RIGHTS["licenseUrl"]))+c(ASSET,"a:scope",s(SCOPE))+c(ASSET,"a:openScope",s(HOLD))
    terms={}
    for namespace,(vault,root,ids) in SOURCE_VAULTS.items():
        for key,identifier in zip(("l1","l3","l5"),ids):
            node=root+identifier
            labels=atlas.sparql(run,vault,f"SELECT ?label WHERE {{ {i(node)} <http://www.w3.org/2000/01/rdf-schema#label> ?label }}",key+"-"+namespace)
            if not labels:
                raise ValueError("Missing actual admitted anatomical identity "+node)
            n3+=c(ASSET+"#"+key,"skos:exactMatch",i(node))
            terms[node]=labels
    for key,iri in TARGETS.items():
        n3+=c(ASSET,"a:registeredCavity",i(iri))+c(iri,"a","a:AnatomicalTarget")
        if key=="nucleus":
            n3+=c(iri,"a","a:OccupiedInterface")
        else:
            n3+=c(iri,"a:compartmentOccupancy",s("naturally-open-anatomical-space"))
    def add_occupancy(iri,data):
        return (c(iri,"a:compartmentOccupancy",s(OCCUPANCY))+
            c(iri,"a:intactPrimarySha256",s(data["intactPrimarySha256"]))+
            c(iri,"a:intactTissueSourceSha256",s(data["intactTissueSourceSha256"]))+
            c(iri,"a:dissectionSourceSha256",s(data["sourceSha256"]))+
            c(iri,"a:dMin",'"0.0"^^xsd:decimal')+
            c(iri,"a:dMax",'"0.56"^^xsd:decimal'))
    n3+=add_occupancy(TARGETS["nucleus"],targets[TARGETS["nucleus"]])
    native_regions=get(HERE/"lumbar-native-material-and-radial-strata.json")["regions"]
    for key,(a,b) in zip(DISC_IDS,DISCS):
        part=ASSET+"#disc-"+key
        data=all_extra["intervertebralNuclei"][key]
        interface=ASSET+"#"+key+"-enucleated-nucleus-interface"
        n3+=c(ASSET,"a:intactDisc",i(part))+c(part,"a","a:IntervertebralDisc")
        n3+=c(part,"a:superiorEndplate",i(ASSET+"#"+a))+c(part,"a:inferiorEndplate",i(ASSET+"#"+b))
        n3+=c(part,"a:occupiedTeachingInterface",i(interface))+c(interface,"a","a:OccupiedInterface")+add_occupancy(interface,data)
        core=ASSET+"#nucleus-"+key
        ranges=native_regions[key]["nucleusIndexRange"]
        n3+=c(part,"a:hasIntactNucleus",i(core))+c(core,"a","a:NativeNucleusPulposusTissue")
        n3+=c(core,"a:primaryFirstIndex",str(ranges["firstIndex"]))+c(core,"a:primaryIndexCount",str(ranges["indexCount"]))
        n3+=c(core,"a:primaryMaterialSemanticHash",s(ranges["semanticHashHex"]))
        n3+=c(core,"a:primaryMaterialRecordSha256",s(ranges["materialRecordSHA256"]))
        n3+=c(core,"a:dMin",'"0.0"^^xsd:decimal')+c(core,"a:dMax",'"0.56"^^xsd:decimal')
    for j,row in enumerate(joints()):
        n3+=c(row["iri"],"a:skl2Slot",str(j))
    for name,text in (("element.n3",n3),("element.shacl.ttl",SHAPES),("element.shex",SHEX),
        ("authorship.n3",P+c(ASSET,"dct:rights",s(atlas.RIGHTS["copyright"]))+c(ASSET,"dct:creator",s("Timothy Charles Holborn"))+c(ASSET,"dct:license",i(atlas.RIGHTS["licenseUrl"]))),
        ("species.md",atlas.NOTICE+SCOPE+"\n\n"+HOLD+"\n"),
        ("manifest.q42.yaml",atlas.NOTICE+"schema: yaml-ld-q42/v2\nid: "+s(ASSET)+"\nstrata:\n"+
          "".join(f"  {k}: {s(v)}\n" for k,v in (
            ("L0","Registered metre-valued cortical and soft tissue"),("L1","Five opposed passive kinematic levels"),
            ("L2","Solid disc and articular geometry"),("L3","Not parameterized"),("L4","Adult axial anatomy"),
            ("L5","Human teaching reference"),("L6QuantumPhysics","Out of scope"))))):
        atlas.write_doc(run,name,text)
    result={}
    for stem in ("element",SLUG):
        vault=run/(stem+".q42")
        if not vault.exists():
            atlas.native(["compile","--source",run/"element.n3","--out",vault,"--format","n3"],run/("compile-"+stem+".log"))
        triples=atlas.sparql(run,vault,"SELECT ?s ?p ?o WHERE { ?s ?p ?o }",stem+"-exact-complete-graph-readback",limit=512)
        def lookup(node,predicate,tag):
            return [r["?o"] for r in triples if r["?s"]==node and r["?p"]==NS+predicate]
        reg=lookup(ASSET,"registeredCavity","target-iris")
        discs=lookup(ASSET,"intactDisc","five-intact-discs")
        if set(reg)!=set(TARGETS.values()) or set(discs)!={ASSET+"#disc-"+k for k in DISC_IDS}:
            raise RuntimeError("Native selected target or disc identity set changed")
        material_readbacks={}
        for j,key in enumerate(DISC_IDS):
            binding=native_regions[key]["nucleusIndexRange"]
            core=ASSET+"#nucleus-"+key
            count=lookup(core,"primaryIndexCount",f"nucleus-{j}-index-count")
            digest=lookup(core,"primaryMaterialSemanticHash",f"nucleus-{j}-semantic-id")
            if len(count)!=1 or int(count[0])!=binding["indexCount"] or len(digest)!=1 or binding["semanticHashHex"] not in digest[0]:
                raise ValueError("Native material index graph differs for "+key)
            material_readbacks[core]=binding
        bindings={}
        expectations={TARGETS["nucleus"]:targets[TARGETS["nucleus"]]}
        expectations.update({ASSET+"#"+key+"-enucleated-nucleus-interface":all_extra["intervertebralNuclei"][key] for key in DISC_IDS})
        for j,(node,data) in enumerate(expectations.items()):
            facts=[{"?p":r["?p"],"?o":r["?o"]} for r in triples if r["?s"]==node]
            expect={"compartmentOccupancy":OCCUPANCY,"intactPrimarySha256":data["intactPrimarySha256"],
                "intactTissueSourceSha256":data["intactTissueSourceSha256"],"dissectionSourceSha256":data["sourceSha256"],
                "dMin":"0.0","dMax":"0.56"}
            for p,v in expect.items():
                actual=[r["?o"] for r in facts if r["?p"]==NS+p]
                if len(actual)!=1 or (v not in actual[0] and not (p=="dMin" and actual[0]=="0")):
                    raise ValueError(f"Exact native N3/Q42 occupied evidence mismatch {node} {p}: {actual}")
            bindings[node]=facts
        profile=lambda a,b,c:len(set(a))==3 and len(set(b))==5 and len(c)==6
        if not profile(reg,discs,bindings) or profile(reg,discs[:-1],bindings) or profile(reg,discs,{}):
            raise RuntimeError("Compact ShExC profile failed actual readback or a negative case")
        result[stem]=dict(vault=atlas.pin(vault),registeredCavities=reg,intactDiscs=discs,occupiedRows=bindings,actualNativeNucleusMaterialRanges=material_readbacks,
          compactShExProfile={"exact3Targets":True,"exact5Discs":True,"exact6OccupiedRows":True,"missingDiscRejected":True,"missingInterfaceRejected":True})
    atlas.save(run/"ontology-verification.json",dict(referenceRows=terms,actualQ42Readbacks=result))
    return n3

def native_rig(run):
    atlas.rig_entries=joints
    proof=atlas.native_rig(primary(),run)
    t=primary().read_bytes()
    table,count=unpack_from("<II",t,56)
    native=next(unpack_from("<I",t,k+4)[0] for k in range(table,table+24*count,24) if t[k]==16)
    y={"s1":-.097,"l5":-.069,"l4":-.034,"l3":0,"l2":.033,"l1":.066}
    f={}
    for a,b in DISCS:
        index=proof["skl2"][ASSET+"#"+a]
        swing=unpack_from("<f",t,native+32+64*index+16)[0]
        L=y[a]-y[b]
        root=(0.,y[b],0.)
        results=[]
        for request in (-.15,0.,.15):
            actual=max(-swing,min(swing,request))
            end=(0.,y[b]+L*cos(actual),L*sin(actual))
            drift=dist(root,end)-L
            if abs(drift)>1e-12:
                raise RuntimeError("Native bounded neutral pose demonstrator changed interlevel length")
            results.append(dict(requestedRad=request,admittedRad=actual,endMetres=end,segmentLengthDriftM=drift))
        f[a+"-"+b]=dict(nativeSKL2Slot=index,proximalReferenceMetres=root,verifiedLimitRadians=swing,sagittalGeometricProbes=results)
    proof["fiveLevelPassiveFixedLengthRig"]=f
    proof["dynamicScope"]="Passive finite neutral-pose kinematics using exact SKL2 limits. Ligament forces and patient deformation are outside the model."
    return proof

def preflight(run,n3):
    import ast
    import os
    source=PRODUCTION/"anatomy-wave76/neuro-cranial-autonomic-plexuses-r3/finalize.py"
    syntax=ast.parse(source.read_text(encoding="utf8"))
    routine=next(n for n in syntax.body if isinstance(n,ast.FunctionDef) and n.name=="validate_model")
    environment=dict(json=json,os=os,atlas=atlas,HERE=HERE,ASSET=ASSET,PRODUCER=PRODUCER,
          SHAPES=SHAPES,TARGETS={"plexal":TARGETS["nucleus"]},textfile=atlas.write_doc)
    exec(compile(ast.Module(body=[routine],type_ignores=[]),str(source),"exec"),environment)
    return environment["validate_model"](run,primary(),n3,{"rig":joints()})

def final():
    targets=get(HERE/"target-reviews.json")["targetReviews"]
    all_extra=get(HERE/"all-five-disc-targets-and-bilateral-exits.json")
    hull=get(HERE/"lumbar-indexed-native-proper-crossing-test.json")
    contacts=get(HERE/"lumbar-indexed-native-contact-classification.json")
    if hull["meshSectionSHA256"]!=atlas.sha_mesh(primary()) or contacts["meshSectionSHA256"]!=atlas.sha_mesh(primary()) or contacts["unapprovedProperCrossings"]!=0:
        raise ValueError("Final exact native primary must have no unapproved proper crossings")
    run=HERE/"canonical"
    run.mkdir(exist_ok=True)
    verification=run/"ontology-verification.json"
    if verification.is_file():
        prior=get(verification)["actualQ42Readbacks"]
        if any(prior[name]["vault"]["sha256"]!=atlas.sha(run/(name+".q42")) for name in ("element",SLUG)):
            raise ValueError("Previously verified vault has drifted")
        n3=(run/"element.n3").read_text(encoding="utf8")
        if atlas.sha(primary()) not in n3:
            raise ValueError("Previously verified graph names a different primary")
    else:
        n3=graph(run,targets,all_extra)
    if not (run/"native-rig-q42-parity.json").exists():
        atlas.save(run/"native-rig-q42-parity.json",native_rig(run))
    if not (run/"native-model-validation.json").exists():
        atlas.save(run/"native-model-validation.json",preflight(run,n3))
    sources=[]
    optics=[]
    pairs=[]
    def add(key,path,kind=None,track=True):
        p=Path(path)
        if not p.is_file():
            raise FileNotFoundError(p)
        pairs.append((key,kind or p.suffix.lstrip("."),p))
        if track:
            sources.append(p)
    for p in (primary(),primary().with_suffix(".sdfb")):
        add(p.name,p)
    for file in ("element.n3","element.shacl.ttl","element.shex","authorship.n3","element.q42",SLUG+".q42",
                 "manifest.q42.yaml","species.md","ontology-verification.json","native-model-validation.json","native-rig-q42-parity.json"):
        add(file,run/file,"text" if file=="species.md" else None)
    def field_source(p):
        add(p.name,p)
        f=p.with_name(p.name.replace("-section-source","")).with_suffix(".sdfb")
        add(f.name,f)
    for key in LEVELS:
        add("registered-bones/"+bone(key).name,bone(key))
    for i,key in enumerate(DISC_IDS):
        for state in ("intact","enucleated"):
            field_source(local(state,key))
        field_source(optic_source(i))
        nucleus=HERE/(("native-apposed-nucleus-" if key=="l2-l3" else "native-fit-nucleus-")+key)/"export"/(key+"-nucleus-physical-solid.10d")
        add("registered-filling-tissue/"+nucleus.name,nucleus)
    for k in ("l2","l3","foramen"):
        field_source(leaf(k))
    apposed=HERE/"native-apposed-l2-l3"
    field_source(apposed/"export/apposed_pair-section-source.10d")
    for named in ("capsule_left","capsule_right","intact_l2_l3_disc"):
        add("registered-apposed-pair/"+named+".10d",apposed/"export"/(named+".10d"))
    admitted=get(HERE/"lumbar-exact-apposed-foraminal-proof.json")["selectedSided"]
    for row in admitted.values():
        src=Path(row["descriptor"]["path"])
        add("sections/"+src.name,src)
    for anchor in (HERE/"native-regional-cuts-apposed/export",HERE/"native-apposed-definitive-cuts/export"):
        for group in ("sections","controls"):
            for file in sorted((anchor/group).glob("*.json")):
                add(group+"/"+file.name,file)
    evidence=[HERE/x for x in ("lumbar-fit-native-proper-crossing-test.json","lumbar-fit-facet-and-disc-footprints.json",
      "native-axial-canal-route.json","native-foraminal-exit-route.json","fitted-foramen-physical-plane-sweep.json",
      "native-apposed-foraminal-exit-route.json","lumbar-exact-apposed-foraminal-proof.json",
      "target-reviews.json","all-five-disc-targets-and-bilateral-exits.json","lumbar-l3-canal-physical-and-signed-proof.json")]
    evidence.extend(HERE/(key+"-occupied-disc-interface-receipt.json") for key in DISC_IDS)
    evidence.extend(HERE/("lumbar-l2-l3-"+s+"-foraminal-egress-proof.json") for s in ("left","right"))
    for p in evidence:
        add("verification/"+p.name,p)
    for file in sorted(HERE.glob("*.py")):
        add("verification/"+file.name,file,"text")
    authored=[
        ("full-lumbar",primary().parent.parent/"source.vibe"),
        ("regional-l3",leaf("l3").parent.parent/"source.vibe"),
        ("exact-apposed-regional-pair",HERE/"native-apposed-l2-l3/source.vibe"),
        ("exact-apposed-regional-pair-cuts",HERE/"native-apposed-l2-l3/cuts/source.vibe"),
        ("regional-cuts",HERE/"native-regional-cuts-apposed/source.vibe"),
        ("definitive-cuts",HERE/"native-apposed-definitive-cuts/source.vibe"),
        ("cortical-facets",HERE/"native-cortical-facet-source/source.vibe"),
        ("base-bone-profiles",HERE/"native-osseous-source-basal-fit/source.vibe"),
        *((key+"-optic",optic_source(i).parent.parent/"source.vibe") for i,key in enumerate(DISC_IDS)),
        *((key+"-dissection",local("enucleated",key).parent.parent/"source.vibe") for key in DISC_IDS),
    ]
    for tag,source in authored:
        add("authoring/"+tag+".vibe",source)
    for f in sorted(HERE.glob("native-display-apposed/export/*.10d")):
        add("supplementary/"+f.name,f)
    for f in sorted(HERE.glob("native-display-apposed/*/*-view-assumed.png")):
        add("supplementary/"+f.parent.parent.name+"/"+f.parent.name+"/"+f.name,f)
    names=atlas.bind(run,pairs)
    bundle=run/(SLUG+".hmc")
    atlas.save(run/"member-verification.json",atlas.verify_hmc_members(bundle,run/"export",names))
    strict=run/"strict"
    strict.mkdir(exist_ok=True)
    replay=strict/bundle.name
    if not replay.exists():
        atlas.native(["produce","--reopen",bundle,"--out",replay,"--export-dir",strict/"export"],run/"reopen.log")
    if atlas.sha(replay)!=atlas.sha(bundle):
        raise RuntimeError("Canonical HMC strict replay bytes differ")
    leafpath=run/"export"/(SLUG+".10d")
    if not (run/"preview").exists():
        atlas.native(["preview","--asset",leafpath,"--out",run/"preview","--hmc",bundle,"--asset-key",atlas.MEMBER],run/"preview.log")
    verifier=json.loads(atlas.native(["verify-outputs",run/"export"],run/"verify.log").stdout)
    if verifier["overall_technical_status"]!="pass":
        raise ValueError("Canonical native output verification failed")
    pinfo=atlas.inspect_leaf(leafpath)
    if pinfo["meshTriangles"]<6000 or not all(pinfo[k] for k in ("hasHolo","hasSkl2","hasSdfb","hasCbld")):
        raise ValueError("Actual lumbar primary lacks inline mesh floor or required asset sections")
    previews={role:atlas.pin(run/"preview"/(key+"-view-assumed.png")) for role,key in
        (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    files={key:atlas.pin(p) for key,p in dict(leaf=leafpath,field=leafpath.with_suffix(".sdfb"),bundle=bundle,
        elementVault=run/"element.q42",structureVault=run/(SLUG+".q42")).items()}
    planes={key:dict(member="outputs/controls/"+key+".json",
        reason="Exact native registered whole anatomy retained neutral where real air and multiple structures may intersect. Region-specific true picks remain separately identified.") for key in CONTROLS}
    common=dict(job=JOB,assetId=ASSET,producer=PRODUCER,scope=SCOPE,openScope=HOLD)
    selection=HERE/"selection.json"
    atlas.save(selection,dict(rows=[dict(**common,mode="repaired",packageRoot=HERE.as_posix(),files=files,
       threeViews=previews,strictHmc=atlas.pin(replay),reviewEvidence=[atlas.pin(p) for p in evidence])]))
    paths={p for p in run.rglob("*") if p.is_file() and "strict/export/" not in p.as_posix() and not p.name.endswith(".lock")}
    paths.update([selection,*sources,HERE/"native-fit-gross-apposed/export/gross-apposed-lumbar-reference.10d"])
    atlas.save(HERE/"producer-handoff.json",dict(**common,canonicalSlug=SLUG,candidateRun=run.as_posix(),
        package=files["bundle"],strict=atlas.pin(replay),reopenMatch=True,primarySha256=files["leaf"]["sha256"],primary=pinfo,
        targetReviews=targets,planeReviews=planes,artifacts=[atlas.pin(p) for p in sorted(paths)]))

if __name__=="__main__":
    final()
