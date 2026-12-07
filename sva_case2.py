#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_case2.py — SVA 第二案：剔除经典位点后，DL 剪接预测器的优势还剩多少？
输入：YStrauch/CI-SpliceAI__Comparison 的 predictions.csv（1,316 变异，CC-BY 4.0）
分类：直接解析 ID 中 HGVS c. 偏移（避开 GRCh37/38 坐标不一致的坑）
基线：B1 = -|offset|（越靠近剪接位点越可能影响剪接）——纯位置，零模型
输出：整体/分类/剔除经典位点后的 AUC、SpliceAI 与 B1 之差及 bootstrap 95%CI、
      按类别先验的 PPV/NRR；判废规则 POSITION_CONFOUND / NO-SIGNAL
"""
import csv, os, re, json, math, sys
import numpy as np
from statistics import mean

DATA=r"D:\Synthesis\sva\data\cis_comparison"
P=os.path.join(DATA,"predictions.csv")
RE_H=re.compile(r":c\.(?:(\d+)([+-])(\d+))?([ACGT])>([ACGT])")
RE_H2=re.compile(r":c\.(\d+)([+-])(\d+)([ACGT])>([ACGT])")

def classify(idstr):
    m=RE_H2.search(idstr)
    if m:
        off=int(m.group(3))
        if off<=2: return "canonical", off
        if off<=10: return "proximal", off
        return "deep_intronic", off
    return "exonic_or_other", None

def rankdata(x):
    order=np.argsort(x,kind="mergesort"); r=np.empty(len(x)); sx=x[order]; i=0
    while i<len(x):
        j=i
        while j+1<len(x) and sx[j+1]==sx[i]: j+=1
        r[order[i:j+1]]=(i+j)/2.0+1; i=j+1
    return r
def auc(score,y):
    s=np.asarray(score,float); yv=np.asarray(y,bool)
    n1=int(yv.sum()); n0=len(yv)-n1
    if n1==0 or n0==0: return float("nan")
    r=rankdata(s)
    return float((r[yv].sum()-n1*(n1+1)/2.0)/(n1*n0))
def boot_ci(a,b,y,scores,n=1000,seed=0):
    """返回 AUC(a)-AUC(b) 的 95% 百分位 CI 与单侧 p（a 优于 b）"""
    rng=np.random.default_rng(seed); m=len(y)
    ya=np.asarray(y,bool); sa=np.asarray(scores[a],float); sb=np.asarray(scores[b],float)
    obs=auc(sa,ya)-auc(sb,ya); ds=np.empty(n)
    for i in range(n):
        idx=rng.integers(0,m,m)
        ds[i]=auc(sa[idx],ya[idx])-auc(sb[idx],ya[idx])
    lo=float(np.percentile(ds,2.5)); hi=float(np.percentile(ds,97.5))
    p=float((np.sum(ds<=0)+1)/(n+1))
    return round(obs,4), (round(lo,4),round(hi,4)), round(p,4)
def ppv_op(score,y,target=0.05):
    s=np.asarray(score,float); yv=np.asarray(y,bool)
    order=np.argsort(-s,kind="mergesort"); ys=yv[order]
    npos=int(ys.sum()); nneg=len(ys)-npos
    if npos==0 or nneg==0: return None
    tp=np.cumsum(ys); fp=np.cumsum(~ys); fpr=fp/nneg; tpr=tp/npos
    k=min(int(np.searchsorted(fpr,target)),len(fpr)-1)
    ppv=float(tp[k])/(tp[k]+fp[k]) if tp[k]+fp[k] else float("nan")
    return {"tpr":round(float(tpr[k]),3),"fpr":round(float(fpr[k]),3),"ppv":round(ppv,3),
            "nrr":round(1/ppv,1) if ppv>0 else None,"prevalence":round(npos/len(ys),3)}

rows=[]
with open(P,encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        cls,off=classify(r["ID"])
        try: lab=int(r["SpliceAffecting"])
        except Exception: continue
        def num(x):
            try: return float(x)
            except Exception: return float("nan")
        # 注意：SpliceAI_AG/_AL/_DG/_DL 是 delta 位置(DP)，不是分数；分数在主列
        rec={"id":r["ID"],"class":cls,"offset":off,"y":lab,
             "SpliceAI":num(r.get("SpliceAI")),"CI-SpliceAI":num(r.get("CI-SpliceAI")),
             "SQUIRLS":num(r.get("SQUIRLS")),"MMSplice_Path":num(r.get("MMSplice (Pathogenicity)")),
             "MES_VEP":num(r.get("MES (VEP)")),"MES_Sliding":num(r.get("MES (Sliding)"))}
        rec["B1_position"]= -off if off is not None else float("nan")   # 越近越可能致病
        rows.append(rec)

PRED=["SpliceAI","CI-SpliceAI","SQUIRLS","MMSplice_Path","MES_VEP","MES_Sliding","B1_position"]
def sub(sel):
    return [r for r in rows if r["class"] in sel]
def evalset(rs, preds=PRED):
    y=[r["y"] for r in rs]
    out={}
    for p in preds:
        s=[r[p] for r in rs if r[p]==r[p]]
        yy=[r["y"] for r in rs if r[p]==r[p]]
        out[p]={"n":len(s),"auc":round(auc(s,yy),4),"ppv":ppv_op(s,yy)} if len(s)>=30 else {"n":len(s)}
    return out

res={"n_total":len(rows),"class_counts":{c:sum(1 for r in rows if r["class"]==c) for c in
       ["canonical","proximal","deep_intronic","exonic_or_other"]}}
res["ALL"]=evalset(rows)
res["EXCL_canonical"]=evalset(sub(["proximal","deep_intronic","exonic_or_other"]))
res["canonical"]=evalset(sub(["canonical"]))
res["proximal"]=evalset(sub(["proximal"]))
res["deep_intronic"]=evalset(sub(["deep_intronic"]))

# 关键对比：剔除经典位点后，SpliceAI vs 位置基线 B1
rs=sub(["proximal","deep_intronic","exonic_or_other"])
keep=[r for r in rs if r["SpliceAI"]==r["SpliceAI"] and r["B1_position"]==r["B1_position"]]
y=[r["y"] for r in keep]
sc={"SpliceAI":[r["SpliceAI"] for r in keep],"B1_position":[r["B1_position"] for r in keep],
    "CI-SpliceAI":[r["CI-SpliceAI"] for r in keep]}
res["diff_SpliceAI_minus_B1_noncanonical"]=boot_ci("SpliceAI","B1_position",y,sc)
res["diff_CISpliceAI_minus_B1_noncanonical"]=boot_ci("CI-SpliceAI","B1_position",y,sc)
res["n_noncanonical_pairs"]=len(keep)

print("== SVA 第二案（CI-SpliceAI 基准 1,316 变异，CC-BY 4.0）==")
print("类别构成:",res["class_counts"])
for tag in ["ALL","canonical","proximal","deep_intronic","EXCL_canonical"]:
    e=res[tag]; print("\n[%s]"%tag)
    for p,v in e.items():
        if "auc" in v:
            print("   %-14s n=%4d AUC=%.3f  PPV@FPR5%%=%s NRR=%s (先验 %.3f)"
                  %(p,v["n"],v["auc"],v["ppv"]["ppv"],v["ppv"]["nrr"],v["ppv"]["prevalence"]))
print("\n剔除经典位点后 ΔAUC(95%CI, 单侧p)：")
print("   SpliceAI − B1位置基线 :",res["diff_SpliceAI_minus_B1_noncanonical"],"n=",res["n_noncanonical_pairs"])
print("   CI-SpliceAI − B1位置基线:",res["diff_CISpliceAI_minus_B1_noncanonical"])
json.dump(res, open(r"D:\Synthesis\sva\sva_case2_results.json","w",encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n[written] sva_case2_results.json")
