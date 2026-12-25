import json,re,collections as C,concurrent.futures as F
exec(open("opentargets_query.py").read().split('if __name__')[0])
A,B="15_90466252_G_A","15_90494302_G_GTATT"
Q="""query($v:String!){variant(variantId:$v){id rsIds alleleFrequencies{populationName alleleFrequency} credibleSets(page:{index:0,size:500}){count rows{studyLocusId studyType finemappingMethod confidence beta pValueMantissa pValueExponent purityMinR2 credibleSetIndex variant{id} study{id traitFromSource nSamples target{approvedSymbol} biosample{biosampleName}}}}}}"""
P="""query($i:String!){credibleSet(studyLocusId:$i){locus(page:{index:0,size:500}){count rows{posteriorProbability variant{id}}}}}"""
S={}
for v in(A,B):
    d=gq(Q,{"v":v}); x=(d.get("data") or {}).get("variant")
    if not x: print(v,str(d)[:500]); continue
    print(v,x["rsIds"],"sets",x["credibleSets"]["count"],[(a["populationName"],round(a["alleleFrequency"],3)) for a in x["alleleFrequencies"] or []])
    for r in x["credibleSets"]["rows"]: S.setdefault(r["studyLocusId"],r).setdefault("has",[]).append(v)
R=[r for r in S.values() if r["studyType"]=="gwas" or (r["study"]["target"] or {}).get("approvedSymbol")=="IQGAP1"]
def go(r):
    L=((gq(P,{"i":r["studyLocusId"]}).get("data") or {}).get("credibleSet") or {}).get("locus") or {"count":None,"rows":[]}
    p={x["variant"]["id"]:x["posteriorProbability"] for x in L["rows"] if x["variant"]}; r["size"]=L["count"]; r["pA"]=p.get(A,0);r["pB"]=p.get(B,0);r["pip"]=p
with F.ThreadPoolExecutor(5) as ex: list(ex.map(go,R))
json.dump(R,open("fm.json","w"))
print("\nIQGAP1 QTL sets (either variant):")
for k in("sqtl","eqtl","tuqtl","sceqtl"):
    q=[r for r in R if r["studyType"]==k and "SuSiE" in(r["finemappingMethod"] or "")]
    if k=="sqtl":
        G={"variant junction":[r for r in q if re.search("90466091_902?|90466091_9046",r["study"]["id"])]}; G["other junctions"]=[r for r in q if r not in G["variant junction"]]
    else: G={k:q}
    for n,g in G.items():
        if not g: continue
        md=lambda z:sorted(z)[len(z)//2]
        print(f'  {k}/{n}: n {len(g)} | rs2074585 favoured {sum(r["pA"]>r["pB"] for r in g)}, rs59240733 favoured {sum(r["pB"]>r["pA"] for r in g)} | median PIP {md([r["pA"] for r in g]):.3f} vs {md([r["pB"] for r in g]):.3f} | PIP>0.9: {sum(r["pA"]>.9 for r in g)} vs {sum(r["pB"]>.9 for r in g)} | singletons {sum(r["size"]==1 for r in g)}')
print("\nVariant-junction sets:")
for r in sorted((r for r in R if r["studyType"]=="sqtl" and "90466091_9046" in r["study"]["id"]),key=lambda r:-r["pA"]): print("  ",r["study"]["id"][:75],(r["study"]["biosample"] or {}).get("biosampleName"),f'size {r["size"]} A {r["pA"]:.3f} B {r["pB"]:.3f} {r["pValueMantissa"]:.1f}e{r["pValueExponent"]}')
print("\nGWAS SuSiE sets:")
for r in sorted((r for r in R if r["studyType"]=="gwas" and "SuSiE" in r["finemappingMethod"]),key=lambda r:-r["pA"]): print("  ",r["study"]["id"],(r["study"]["traitFromSource"] or "")[:62],r["study"]["nSamples"],f'size {r["size"]} A {r["pA"]:.3f} B {r["pB"]:.3f} p {r["pValueMantissa"]:.1f}e{r["pValueExponent"]} b {r["beta"]} minR2 {r["purityMinR2"]} idx {r["credibleSetIndex"]}')
