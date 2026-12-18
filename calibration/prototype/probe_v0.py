"""Probe a run's first reads: prefix diversity (amplicon => few shared prefixes) + 16S primer hits."""
import sys, json, zlib, urllib.request, re, collections, random, concurrent.futures as cf
PRIMERS={"515F":"GTG[CT]CAGC[AC]GCCGCGGTAA","806R":"GGACTAC[ACGT][ACG]GGGT[AT]TCTAAT","341F":"CCTACGGG[ACGT]GGC[AT]GCAG",
 "785R":"GACTAC[ACT][ACG]GGGTATCTAATCC","27F":"AGAGTTTGAT[AC][CT]TGGCTCAG","338R":"GCTGCCTCCCGTAGGAGT","V3-V5 926R":"CCGTCAATTC[AC]TTT[AG]AGT"}
PR={k:re.compile(v) for k,v in PRIMERS.items()}
def probe(run, url):
    req=urllib.request.Request("https://"+url, headers={"User-Agent":"curl/8","Range":"bytes=0-1500000"})
    raw=urllib.request.urlopen(req, timeout=120).read()
    txt=zlib.decompressobj(31).decompress(raw).decode(errors="ignore").split("\n")
    seqs=[txt[i] for i in range(1,len(txt)-2,4)][:3000]
    if not seqs: return {"run":run,"n":0}
    pre=collections.Counter(s[:20] for s in seqs)
    top10=sum(c for _,c in pre.most_common(10))/len(seqs)
    hits={k:sum(1 for s in seqs if p.search(s[:40])) for k,p in PR.items()}
    lens=sorted(len(s) for s in seqs)
    return {"run":run,"n":len(seqs),"len_med":lens[len(lens)//2],"top10prefix":round(top10,3),"primer":{k:round(v/len(seqs),3) for k,v in hits.items() if v},"uniq20":round(len(pre)/len(seqs),3)}
if __name__=="__main__":
    ena=json.load(open(sys.argv[1])); per=int(sys.argv[2]); random.seed(1)
    jobs=[]
    for acc, rs in ena.items():
        g=collections.defaultdict(list)
        for r in rs:
            if r["fastq_ftp"]: g[(r["library_strategy"],r["library_selection"],r["instrument_model"],r["scientific_name"])].append(r)
        for key, rr in g.items():
            for r in random.sample(rr, min(per,len(rr))): jobs.append((acc,key,r["run_accession"],r["fastq_ftp"].split(";")[0]))
    out=[]
    with cf.ThreadPoolExecutor(12) as ex:
        fs={ex.submit(probe,j[2],j[3]):j for j in jobs}
        for f in cf.as_completed(fs):
            acc,key,run,_=fs[f]
            try: res=f.result()
            except Exception as e: res={"run":run,"err":str(e)[:80]}
            out.append({"acc":acc,"key":key,**res})
    out.sort(key=lambda d:(d["acc"],d["key"]))
    json.dump(out,open(sys.argv[3],"w"),indent=0)
    for d in out: print(d["acc"],"|"," / ".join(d["key"]),"|",{k:v for k,v in d.items() if k not in("acc","key")})
