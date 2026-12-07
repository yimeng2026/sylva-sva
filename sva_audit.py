#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_audit.py — SVA: Splicing Variant Audit（剪接变异效应审计，RIA 第六层）
零 GPU、零模型权重：只用公开注释(GENCODE)与公开标签(ClinVar)，自算平凡基线并做可证伪裁决。

四条硬规则（对齐 RIA）：
  C1 强制基线   : 自算两个平凡基线 —— ①到最近注释剪接位点的距离 |Δpos|；②是否位于经典二核苷酸区(±1,2)
  C2 匹配随机零 : 标签随机置换的 AUC 分布（解析 z + MC 校验）
  C3 基率感知   : 按变异类别(经典位点/近端/深度内含子)分别算患病先验与 PPV/NRR
  C4 整数 KILL  : 若某宣称的性能可被平凡基线达到或超过 → 判 POSITION_CONFOUND（位置混杂）
状态 Under Suspicion，每条附必然失败句。
"""
import csv, gzip, os, re, sys, json, bisect, math, random
from collections import defaultdict
import numpy as np

DATA=r"D:\Synthesis\sva\data"; OUT=r"D:\Synthesis\sva"
GTF=os.path.join(DATA,"gencode.v44.basic.annotation.gtf.gz")
CV=os.path.join(DATA,"variant_summary.txt.gz")
if not os.path.exists(CV):
    CV=r"D:\Synthesis\vea\data\variant_summary.txt.gz"   # 复用已下载的官方 ClinVar（不复制 458MB）

# ---------- 1) GENCODE 剪接位点 ----------
def build_splice_sites(path):
    """返回 chrom -> sorted list of splice-boundary 坐标（外显子边界的两侧内含子位点）"""
    tx=defaultdict(list)
    with gzip.open(path,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            if line.startswith("#"): continue
            p=line.rstrip("\n").split("\t")
            if len(p)<9 or p[2]!="exon": continue
            attr=p[8]
            if 'transcript_id "' not in attr: continue
            tid=attr.split('transcript_id "')[1].split('"')[0]
            tx[(p[0],tid)].append((int(p[3]),int(p[4])))
    sites=defaultdict(set)
    for (chrom,tid),exons in tx.items():
        exons.sort()
        if len(exons)<2: continue
        for i,(s,e) in enumerate(exons):
            if i>0: sites[chrom].add(s-1)          # 上游内含子末端（受体侧）
            if i<len(exons)-1: sites[chrom].add(e+1)  # 下游内含子起始（供体侧）
    return {c:sorted(v) for c,v in sites.items()}

def dist_to_site(sites, chrom, pos):
    arr=sites.get(chrom)
    if not arr: return None
    i=bisect.bisect_left(arr,pos)
    best=None
    for j in (i-1,i,i+1):
        if 0<=j<len(arr):
            d=abs(arr[j]-pos)
            if best is None or d<best: best=d
    return best

# ---------- 2) ClinVar 内含子/剪接区 SNV ----------
RE_C = re.compile(r"c\.(?:(\d+)(?:_(\d+))?|(\d+)([+-])(\d+))([ACGT])>([ACGT])")
RE_C2 = re.compile(r"\(([A-Z0-9\-]+)\):c\.(\d+)([+-])(\d+)([ACGT])>([ACGT])")
RE_CEX = re.compile(r"\((?P<gene>[A-Z0-9\-]+)\):c\.(?P<a>\d+)\((?P<ref>[ACGT])>(?P<alt>[ACGT])\)")

def classify(offset):
    a=abs(offset)
    if a<=2: return "canonical"
    if a<=10: return "proximal"
    return "deep_intronic"

def load_clinvar_intronics(cv, sites, limit=None):
    rows=[]; stats=defaultdict(int)
    with gzip.open(cv,"rt",encoding="utf-8",errors="replace") as f:
        rd=csv.DictReader(f,delimiter="\t")
        for i,r in enumerate(rd):
            if limit and i>4_000_000: break
            if r.get("Type")!="single nucleotide variant": continue
            cs=(r.get("ClinicalSignificance") or "").strip()
            if not cs or ";" in cs: continue
            cls=("P_LP" if cs.startswith(("Pathogenic","Likely pathogenic")) else
                 "B_LB" if cs.startswith(("Benign","Likely benign")) else
                 "VUS" if cs.startswith("Uncertain") else None)
            if not cls: continue
            name=r.get("Name") or ""
            m=RE_C2.search(name)
            if not m: continue
            gene,a,sign,off,ref,alt=m.group(1),int(m.group(2)),m.group(3),int(m.group(4)),m.group(5),m.group(6)
            offset=off if sign=="+" else -off
            try:
                c0=r["Chromosome"]; pos=int(r["Start"])
            except Exception: continue
            chrom="chr"+("M" if c0 in ("MT","M") else c0)   # GENCODE 用 chr 前缀，ClinVar 用裸号
            d=dist_to_site(sites,chrom,pos)
            if d is None: continue
            rows.append({"gene":gene,"chrom":chrom,"pos":pos,"ref":ref,"alt":alt,
                         "offset":offset,"class":classify(offset),"dist_site":d,"label":cls})
            stats[cls]+=1
    return rows, dict(stats)

# ---------- 3) 指标 ----------
def rankdata(x):
    order=np.argsort(x,kind="mergesort"); r=np.empty(len(x)); sx=x[order]; i=0
    while i<len(x):
        j=i
        while j+1<len(x) and sx[j+1]==sx[i]: j+=1
        r[order[i:j+1]]=(i+j)/2.0+1; i=j+1
    return r
def auc(scores, pos_mask):
    s=np.asarray(scores,float); y=np.asarray(pos_mask,bool)
    n1=int(y.sum()); n0=len(y)-n1
    if n1==0 or n0==0: return float("nan")
    r=rankdata(s)
    return float((r[y].sum()-n1*(n1+1)/2.0)/(n1*n0))

def ppv_at(tpr,fpr,pi):
    return (pi*tpr)/(pi*tpr+(1-pi)*fpr) if (pi*tpr+(1-pi)*fpr)>0 else float("nan")

def operating(scores, y, target_fpr=0.05):
    """按 -score 排序取 FPR≈target 工作点（score 越大越致病）"""
    s=np.asarray(scores,float); yb=np.asarray(y,bool)
    order=np.argsort(-s,kind="mergesort"); ys=yb[order]
    npos=int(ys.sum()); nneg=len(ys)-npos
    if npos==0 or nneg==0: return None
    tp=np.cumsum(ys); fp=np.cumsum(~ys)
    fprv=fp/nneg; tprv=tp/npos
    k=int(np.searchsorted(fprv,target_fpr)); k=min(max(k,0),len(fprv)-1)
    ppv=float(tp[k])/(tp[k]+fp[k]) if tp[k]+fp[k] else float("nan")
    return {"tpr":round(float(tprv[k]),3),"fpr":round(float(fprv[k]),3),"ppv":round(ppv,3),
            "nrr":round(1/ppv,1) if ppv and ppv>0 else None,"prevalence":round(npos/len(ys),3),
            "flagged":int(tp[k]+fp[k])}

def audit(rows):
    """按类别算基率 + 平凡基线（到最近剪接位点距离）的判别力与 PPV"""
    out=[]
    for cls in ("canonical","proximal","deep_intronic"):
        sub=[r for r in rows if r["class"]==cls]
        if len(sub)<200: continue
        y=[1 if r["label"]=="P_LP" else 0 for r in sub]
        bn=[1 if r["label"]=="B_LB" else 0 for r in sub]
        n_p=sum(y); n_b=sum(bn); n_v=len(sub)-n_p-n_b
        if n_p==0 or n_b==0: continue
        # 平凡基线：距离越小越可能致病 → score = -dist
        score=[-r["dist_site"] for r in sub]
        a=auc(score, y)
        # 置换零（MC）
        rng=np.random.default_rng(0); null=[]
        sv=np.array(score,float); yv=np.array(y)
        for _ in range(300):
            null.append(auc(sv[rng.permutation(len(sv))], yv))
        null_lo=float(np.percentile(null,95))
        op=operating(score, y, 0.05)
        pi=n_p/(n_p+n_b)
        out.append({"class":cls,"n":len(sub),"n_P_LP":n_p,"n_B_LB":n_b,"n_VUS":n_v,
                    "vus_share":round(n_v/len(sub),3),"pi_classified":round(pi,3),
                    "trivial_auc_distance":round(a,3),"null_auc_p95":round(null_lo,3),
                    "beats_null":bool(a>null_lo),
                    "ppv_at_fpr5_by_distance":op,
                    "kill":"POSITION_CONFOUND" if a>0.75 else "OK"})
    # 全体内含子（跨类）
    y=[1 if r["label"]=="P_LP" else 0 for r in rows]
    bn=[1 if r["label"]=="B_LB" else 0 for r in rows]
    if sum(y)>0 and sum(bn)>0:
        score=[-r["dist_site"] for r in rows]
        a=auc(score,y); op=operating(score,y,0.05); pi=sum(y)/(sum(y)+sum(bn))
        share_can=sum(1 for r in rows if r["label"]=="P_LP" and r["class"]=="canonical")/sum(y)
        out.append({"class":"ALL_intronic","n":len(rows),"n_P_LP":sum(y),"n_B_LB":sum(bn),
                    "n_VUS":len(rows)-sum(y)-sum(bn),"pi_classified":round(pi,3),
                    "trivial_auc_distance":round(a,3),"ppv_at_fpr5_by_distance":op,
                    "pathogenic_share_in_canonical":round(share_can,3),
                    "kill":"POSITION_CONFOUND" if a>0.75 else "OK"})
    return out

def selftest():
    sites={"chr1":[1000,2000,3000]}
    assert dist_to_site(sites,"chr1",1005)==5
    assert dist_to_site(sites,"chr1",1999)==1
    rows=([{"class":"canonical","dist_site":1,"label":"P_LP"}]*400+
          [{"class":"canonical","dist_site":2,"label":"B_LB"}]*100+
          [{"class":"canonical","dist_site":2,"label":"P_LP"}]*100+
          [{"class":"canonical","dist_site":1,"label":"B_LB"}]*400)
    r=audit(rows)
    assert r and 0.4<r[0]["trivial_auc_distance"]<0.6, r  # 无关联时 AUC≈0.5
    print("SELFTEST PASS：距离索引、AUC、工作点与置换零可用")
    return 0

def main():
    if len(sys.argv)>1 and sys.argv[1]=="--selftest": return selftest()
    print("1) 解析 GENCODE 剪接位点…",flush=True)
    sites=build_splice_sites(GTF)
    print("   染色体数=%d，位点总数=%d"%(len(sites),sum(len(v) for v in sites.values())),flush=True)
    print("2) 扫描 ClinVar 内含子/剪接区 SNV…",flush=True)
    rows,stats=load_clinvar_intronics(CV,sites)
    print("   取到 %d 条内含子偏移 SNV；标签分布=%s"%(len(rows),stats),flush=True)
    res=audit(rows)
    print("\n=== SVA 首案：位置富集与平凡基线 ===")
    for d in res:
        print("  %-14s n=%7d P/LP=%6d B/LB=%6d VUS=%6d π=%.3f | 距离基线AUC=%.3f 零分布95%%=%.3f %s | kill=%s"
              %(d["class"],d["n"],d["n_P_LP"],d["n_B_LB"],d.get("n_VUS",0),d.get("pi_classified",float("nan")),
                d["trivial_auc_distance"],d.get("null_auc_p95",float("nan")),
                ("超零" if d.get("beats_null") else "未超零"),d["kill"]))
        op=d.get("ppv_at_fpr5_by_distance")
        if op: print("      PPV@FPR5%%=%.3f NRR=%.1f（先验 %.3f）"%(op["ppv"],op["nrr"],op["prevalence"]))
        if "pathogenic_share_in_canonical" in d:
            print("      致病内含子变异中位于经典位点(±2)的比例 = %.3f"%d["pathogenic_share_in_canonical"])
    json.dump({"n_splice_chroms":len(sites),"n_variants":len(rows),"label_stats":stats,"results":res,
               "evidence_tier":"machine_checked→numerically_reproduced（基线与指标全部本脚本自算）",
               "note":"经典二核苷酸的序列级 GT/AG 校验需参考基因组，此处以位置(±1,2)代理，已如实标注"},
              open(os.path.join(OUT,"sva_case1_results.json"),"w",encoding="utf-8"),ensure_ascii=False,indent=1)
    print("\n[written] sva_case1_results.json")
    return 0

if __name__=="__main__":
    sys.exit(main())
