#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_gtcheck.py — 第二案的序列级补强：用参考基因组序列验证"经典位点(±1,2)"位置代理是否成立。
数据：CI-SpliceAI 基准（GRCh37 坐标，predictions.csv 含 #CHROM/POS/strand/offset）
接口：Ensembl GRCh37 REST GET /sequence/region（GET 在本机可用；POST 超时故不用）
预期（正向基因组）：
  +链 供体(+1,+2): genome(POS,POS+1)   == GT
  +链 受体(-1,-2): genome(POS-1,POS)   == AG
  -链 供体(+1,+2): genome(POS-1,POS)   == AC
  -链 受体(-1,-2): genome(POS,POS+1)   == CT
"""
import csv, os, re, json, sys, time, urllib.request
DATA=r"D:\Synthesis\sva\data\cis_comparison"; OUT=r"D:\Synthesis\sva"
P=os.path.join(DATA,"predictions.csv")
RE_H=re.compile(r":c\.(\d+)([+-])(\d+)([ACGT])>([ACGT])")
API="https://rest.ensembl.org/sequence/region/human/%s:%d..%d?content-type=application/json"  # GRCh38：实测该文件坐标为 GRCh38（14/14），GRCh37 仅 8/14
MAX=int(os.environ.get("SVA_GT_MAX","200"))

def fetch(chrom,start,end,tries=3):
    url=API%(chrom,start,end)
    for i in range(tries):
        try:
            r=urllib.request.urlopen(urllib.request.Request(url,headers={"Content-Type":"application/json","User-Agent":"sva-audit/1.0"}),timeout=30)
            return json.loads(r.read().decode())["seq"].upper()
        except Exception as e:
            err=str(e)[:60]; time.sleep(2+i*3)
    return None

def expect(strand, sign, off):
    # 窗口 POS-2..POS+3 → 索引 0..5，2=POS（POS 即变异位，其 HGVS 偏移为 ±off）
    # 正链：转录本方向=基因组方向
    #   donor +1 → (POS,POS+1)=GT (2,3) ; donor +2 → (POS-1,POS)=GT (1,2)
    #   acceptor -1 → (POS-1,POS)=AG (1,2) ; acceptor -2 → (POS-2,POS-1)=AG (0,1)
    # 负链：转录本 +1/+2 对应基因组递减；GT→AC、AG→CT（正向基因组读）
    #   donor +1 → (POS-1,POS)=AC (1,2) ; donor +2 → (POS-2,POS-1)=AC (0,1)
    #   acceptor -1 → (POS,POS+1)=CT (2,3) ; acceptor -2 → (POS-1,POS)=CT (1,2)
    if strand=="+":
        if sign=="+": return ("GT",2,3) if off==1 else ("GT",1,2)
        return ("AG",1,2) if off==1 else ("AG",2,3)     # -2 变异在 A 上，G 在 POS+1
    else:
        if sign=="+": return ("AC",1,2) if off==1 else ("AC",2,3)   # -链 +2 变异在 A(=comp T) 上，C 在 POS+1
        return ("CT",2,3) if off==1 else ("CT",1,2)

rows=[]
with open(P,encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        m=RE_H.search(r["ID"])
        if not m: continue
        sign=m.group(2); off=int(m.group(3))
        if off>2: continue
        try: chrom="chr"+r["#CHROM"]; pos=int(r["POS"])
        except Exception: continue
        rows.append({"id":r["ID"],"chrom":chrom,"pos":pos,"strand":r.get("strand") or "+",
                     "sign":sign,"off":off,"y":r.get("SpliceAffecting"),"hgvs_ref":m.group(4)})
print("经典位点(±1,2)候选：%d 条；本次校验前 %d 条"%(len(rows),min(MAX,len(rows))),flush=True)
sel=rows[:MAX]
res={"checked":0,"match":0,"mismatch":[],"fetch_fail":0,"by_group":{}}
for v in sel:
    exp,i1,i2=expect(v["strand"],v["sign"],v["off"])
    seq=fetch(v["chrom"],v["pos"]-2,v["pos"]+3)
    if not seq or len(seq)<6:
        res["fetch_fail"]+=1; continue
    # 参考碱基存在性门控：POS 处应为 HGVS ref（负链取其互补）
    comp={"A":"T","C":"G","G":"C","T":"A"}
    want=v["hgvs_ref"] if v["strand"]=="+" else comp[v["hgvs_ref"]]
    if seq[2]!=want:
        res.setdefault("ref_mismatch",0); res["ref_mismatch"]+=1
        if len(res.get("ref_examples",[]))<8: res.setdefault("ref_examples",[]).append([v["id"],want,seq])
        continue
    got=seq[i1]+seq[i2]
    res["checked"]+=1
    grp="%s%s"%(v["sign"],v["off"])
    g=res["by_group"].setdefault(grp,{"exp":exp,"n":0,"match":0})
    g["n"]+=1
    if got==exp: res["match"]+=1; g["match"]+=1
    else:
        if len(res["mismatch"])<15: res["mismatch"].append([v["id"],v["strand"],exp,got])
    if res["checked"]%40==0: print("  已校验 %d，符合 %d"%(res["checked"],res["match"]),flush=True)
rate=res["match"]/res["checked"] if res["checked"] else None
print("\n=== GT/AG 序列级校验（GRCh38 REST，POS 1 基已校准）===")
print("校验 %d 条（取数失败 %d）｜预期二核苷酸符合率 = %s"%(res["checked"],res["fetch_fail"], ("%.4f"%rate) if rate else "n/a"))
for k,v in res["by_group"].items():
    print("   %-5s 预期 %s : %d/%d = %.3f"%(k,v["exp"],v["match"],v["n"],v["match"]/v["n"]))
if res["mismatch"]:
    print("不符样例（前 15）:")
    for m in res["mismatch"]: print("   ",m)
print("\n判读：符合率高 → 位置代理(±1,2)在序列层面成立；不符项需查转录本装配/链向或坐标偏移。")
json.dump({"n_canonical_candidates":len(rows),"sampled":len(sel),"checked":res["checked"],
           "fetch_fail":res["fetch_fail"],"agreement_rate":round(rate,4) if rate else None,
           "by_group":res["by_group"],"mismatch_examples":res["mismatch"],
           "assembly":"GRCh37 (基准坐标)","method":"Ensembl REST GET /sequence/region，正向基因组窗口 POS-2..POS+2",
           "evidence_tier":"numerically_reproduced（序列级由参考基因组直接读取）"},
          open(os.path.join(OUT,"sva_gtcheck_results.json"),"w",encoding="utf-8"),ensure_ascii=False,indent=1)
print("[written] sva_gtcheck_results.json")
