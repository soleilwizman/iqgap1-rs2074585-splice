import json,sys,urllib.request as U,concurrent.futures as F,re
def gq(q,v={}):
    r=U.Request("https://api.platform.opentargets.org/api/v4/graphql",json.dumps({"query":q,"variables":v}).encode(),{"Content-Type":"application/json"})
    try: return json.load(U.urlopen(r,timeout=40))
    except U.HTTPError as e: return {"errors":e.read().decode()[:800]}
if __name__=="__main__":
    print(gq("{meta{dataVersion{year month}}}"))
    for t in("CredibleSet","Colocalisation","Variant"):
        d=gq('{__type(name:"%s"){fields{name args{name type{name kind ofType{name}}} type{name kind ofType{name}}}}}'%t)
        print(t,[(f["name"],[a["name"] for a in f["args"]],f["type"]["name"] or (f["type"]["ofType"] or {}).get("name")) for f in ((d.get("data") or {}).get("__type") or {}).get("fields",[])] or d)
    Q="""query($v:String!){variant(variantId:$v){id rsIds credibleSets(page:{index:0,size:500}){count rows{studyLocusId studyType finemappingMethod pValueMantissa pValueExponent study{id traitFromSource studyType nSamples target{approvedSymbol} biosample{biosampleName}}}}}}"""
    for v in("15_90466252_G_A","1_31698605_T_G"):
        d=gq(Q,{"v":v}); json.dump(d,open(v+".json","w"))
        try: C=d["data"]["variant"]["credibleSets"]
        except Exception: print(v,str(d)[:900]);continue
        print("\n##",v,d["data"]["variant"]["rsIds"],"credible sets",C["count"])
        for r in C["rows"]:
            s=r["study"]; print(r["studyType"],s["id"][:70],"|",(s["traitFromSource"] or "")[:60],"|",(s["target"] or {}).get("approvedSymbol"),"|",(s["biosample"] or {}).get("biosampleName"),"| %.1fe%s"%(r["pValueMantissa"],r["pValueExponent"]),r["finemappingMethod"])
