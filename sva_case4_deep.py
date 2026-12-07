#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_case4_deep.py — SVA 第四案：深度内含子精选集上的"DL vs 位置基线"决定性对照
数据：Barbosa 补充材料 s005（CC-BY，作者发布变体级分数）
      pathogenic.vcf.gz（深度内含子剪接致病，n≈242） vs benign.vcf.gz（gnomAD 常见对照，n≈242）
分类/基线：从 CSQ 的 HGVS c.+/-N 提取偏移 → B1 = -|offset|（位置基线，作者分数之外我们自算）
指标：AUC（含并列值秩）、配对 bootstrap 1000 次 ΔAUC 95%CI
不运行任何模型权重。
"""
import gzip, os, re, json, sys
import numpy as np
X=r"D:\Synthesis\sva\data\plos\x"
P=os.path.join(X,r"s005\Barbosa_data\splicing_pathogenic_manual_curation\pathogenic.vcf.gz")
B=os.path.join(X,r"s005\Barbosa_data\splicing_pathogenic_manual_curation\benign.vcf.gz")
RE_HG=re.compile(r":c\.\d+([+-])(\d+)")

def parse(path, label):
    recs=[]
    with gzip.open(path,"rt",encoding="utf-8",errors="replace") as f:
        for line in f:
            if line.startswith("#"): continue
            p=line.rstrip("\n").split("\t")
            if len(p)<8: continue
            info=p[7].split(";")
            feats={}; off=None
            for kv in info:
                if "=" not in kv: continue
                k,v=kv.split("=",1)
                if k=="CSQ":
                    m=RE_HG.search(v)
                    if m: off=int(m.group(2))
                    continue
                # 数值化：支持 '|' 与 ',' 分隔；只取带小数点的 token
                # （SpliceAI 族格式 A|GENE|AL|DL|AG|DG|pos...|，其中位置是整数，须排除）
                toks=re.split(r"[|,]", v)
                vals=[]
                for x in toks:
                    x=x.strip()
                    if re.fullmatch(r"-?\d+\.\d+(e[-+]?\d+)?", x, re.I):
                        try: vals.append(float(x))
                        except Exception: pass
                    elif re.fullmatch(r"-?\d+", x) and k not in (
                            "SpliceAI","SpliceAI_ind","SpliceAI_custom","CI-SpliceAI"):
                        try: vals.append(float(x))
                        except Exception: pass
                if vals: feats[k]=max(vals)
            if off is None: continue
            feats["_offset"]=off
            feats["_y"]=label
            recs.append(feats)
    return recs

def rankdata(x):
    order=np.argsort(x,kind="mergesort"); r=np.empty(len(x)); sx=x[order]; i=0
    while i<len(x):
        j=i
        while j+1<len(x) and sx[j+1]==sx[i]: j+=1
        r[order[i:j+1]]=(i+j)/2.0+1; i=j+1
    return r
def auc(s,y):
    s=np.asarray(s,float); y=np.asarray(y,bool)
    n1=int(y.sum()); n0=len(y)-n1
    if n1==0 or n0==0 or np.all(s==s[0]): return None
    r=rankdata(s)
    a=(r[y].sum()-n1*(n1+1)/2.0)/(n1*n0)
    return float(a) if a==a else None

pos=parse(P,1); neg=parse(B,0)
print("pathogenic 解析=%d | benign 解析=%d"%(len(pos),len(neg)),flush=True)
keys=sorted({k for r in pos+neg for k in r if not k.startswith("_")})
y=np.array([1]*len(pos)+[0]*len(neg))
rows=[]
for k in keys:
    sv=[]; ok=True
    for r in pos: sv.append(r.get(k, np.nan))
    for r in neg: sv.append(r.get(k, np.nan))
    sv=np.array(sv,float)
    m=~np.isnan(sv)
    if m.sum()<40 or y[m].sum()==0 or y[m].sum()==m.sum(): continue
    a=auc(sv[m], y[m])
    if a is None: continue
    rows.append({"predictor":k,"n":int(m.sum()),"auc":round(a,4)})
# 位置基线
b1s=np.array([-r["_offset"] for r in pos]+[-r["_offset"] for r in neg],float)
a_b1=auc(b1s,y)
rows.append({"predictor":"B1_position(-|offset|)","n":len(y),"auc":round(a_b1,4)})
rows.sort(key=lambda d:-d["auc"])

# 与 B1 的配对 bootstrap（对可用预测器）
def boot_diff(sv,y,reps=1000,seed=0):
    rng=np.random.default_rng(seed); m=len(sv); obs=auc(sv,y)-a_b1; ds=[]
    for _ in range(reps):
        idx=rng.integers(0,m,m)
        x=auc(sv[idx],y[idx]); z=auc(b1s[idx],y[idx])
        if x is None or z is None: continue
        ds.append(x-z)
    if not ds: return None
    ds=np.array(ds)
    return {"delta":round(float(obs),4),"ci95":[round(float(np.percentile(ds,2.5)),4),round(float(np.percentile(ds,97.5)),4)],
            "p_one_sided":round(float((np.sum(ds<=0)+1)/(len(ds)+1)),4)}
print("\n=== 深度内含子集：AUC 排行（含位置基线）===")
top=rows[:14]
for d in top:
    extra=""
    if d["predictor"]!="B1_position(-|offset|)":
        sv=[]
        for r in pos: sv.append(r.get(d["predictor"],np.nan))
        for r in neg: sv.append(r.get(d["predictor"],np.nan))
        sv=np.array(sv,float); m=~np.isnan(sv)
        bd=boot_diff(sv[m],y[m])
        if bd: extra="  Δvs B1=%+0.4f CI=%s p=%.4f"%(bd["delta"],bd["ci95"],bd["p_one_sided"])
    print("  %-22s n=%4d AUC=%.3f%s"%(d["predictor"],d["n"],d["auc"],extra))
print("\n  位置基线 B1 AUC=%.3f（n=%d）"%(a_b1,len(y)))
offsets=np.array([r["_offset"] for r in pos]+[r["_offset"] for r in neg])
print("  偏移范围 %d–%d（本集按设计均为深度内含子 >10）"%(offsets.min(),offsets.max()))
json.dump({"n_path":len(pos),"n_benign":len(neg),"auc_table":rows,"B1_auc":round(a_b1,4),
           "evidence_tier":"numerically_reproduced（AUC/CI 由本审计自作者发布的变体级分数重算）",
           "source":"Barbosa 补充材料 s005（pathogenic/benign VCF，含 35+ 预测器 INFO 分数）"},
          open(r"D:\Synthesis\sva\sva_case4_deep_results.json","w",encoding="utf-8"),ensure_ascii=False,indent=1)
print("\n[written] sva_case4_deep_results.json")
