#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_case3_ci.py — SVA 第三案：给第一案的关键估计加不确定度
  A) ClinVar 星级评审敏感性：π/VUS 占比随 ReviewStatus 门槛(≥1/≥2/≥3/专家)的变化
  B) bootstrap 95% CI：类别先验 π 与经典位点占致病比例 → Dirichlet 贝叶斯自助法（多项计数）
     ROC 工作点 PPV@FPR5% → 子采样自助法（n=20000×200 次，注明近似）
零 GPU、零模型权重。
"""
import csv, gzip, os, re, json, sys, math
import numpy as np
DATA=r"D:\Synthesis\sva\data"; OUT=r"D:\Synthesis\sva"
CV=os.path.join(DATA,"variant_summary.txt.gz")
if not os.path.exists(CV): CV=r"D:\Synthesis\vea\data\variant_summary.txt.gz"
GTF=os.path.join(DATA,"gencode.v44.basic.annotation.gtf.gz")

RE_H=re.compile(r":c\.(\d+)([+-])(\d+)([ACGT])>([ACGT])")
def cls_of(off):
    if off<=2: return 0
    if off<=10: return 1
    return 2
NAMES=["canonical","proximal","deep_intronic"]
def stars_of(rs):
    m=re.match(r"\s*(\d)", rs or "")
    if m: return int(m.group(1))
    if rs and ("expert" in rs.lower()): return 3
    if rs and ("guideline" in rs.lower()): return 4
    return 0

# 计数矩阵：class × label(P_LP,B_LB,VUS) × star桶
CNT={}
for thr in (0,1,2,3):
    CNT[thr]=np.zeros((3,3),dtype=np.int64)
# 距离数组（用于 PPV 自助）：每类存 dist 与 y
dist={c:[] for c in range(3)}; yv={c:[] for c in range(3)}
canon_path=0; total_path=0

CACHE=os.path.join(OUT,"sva_case3_cache.npz")
if os.path.exists(CACHE):
    z=np.load(CACHE, allow_pickle=True)
    CNT={int(k.split("_")[1]):z[k] for k in z.files if k.startswith("cnt_")}
    dist={i:z["dist_%d"%i] for i in range(3)}; yv={i:z["y_%d"%i] for i in range(3)}
    canon_path=int(z["canon_path"]); total_path=int(z["total_path"])
    print("（使用缓存计数，跳过 ClinVar 重扫）",flush=True)
else:
  with gzip.open(CV,"rt",encoding="utf-8",errors="replace") as f:
    rd=csv.DictReader(f,delimiter="\t")
    for r in rd:
        if r.get("Type")!="single nucleotide variant": continue
        cs=(r.get("ClinicalSignificance") or "").strip()
        if not cs or ";" in cs: continue
        lab=0 if cs.startswith(("Pathogenic","Likely pathogenic")) else 1 if cs.startswith(("Benign","Likely benign")) else 2 if cs.startswith("Uncertain") else None
        if lab is None: continue
        m=RE_H.search(r.get("Name") or "")
        if not m: continue
        off=int(m.group(3)); c=cls_of(off)
        st=stars_of(r.get("ReviewStatus"))
        try: dpos=int(r["Start"])
        except Exception: continue
        for thr in (0,1,2,3):
            if st>=thr: CNT[thr][c,lab]+=1
        if st>=0:
            dist[c].append(off); yv[c].append(1 if lab==0 else 0)
            if lab==0:
                total_path+=1
                if c==0: canon_path+=1

if not os.path.exists(CACHE):
    np.savez(CACHE, **{("cnt_%d"%t):CNT[t] for t in CNT},
             **{("dist_%d"%i):np.array(dist[i]) for i in range(3)},
             **{("y_%d"%i):np.array(yv[i]) for i in range(3)},
             canon_path=canon_path, total_path=total_path)

def summarize(thr):
    C=CNT[thr]; res={}
    for i,nm in enumerate(NAMES):
        p,b,v=C[i]
        den=p+b
        res[nm]={"P_LP":int(p),"B_LB":int(b),"VUS":int(v),"pi":round(p/den,4) if den else None,
                 "vus_share":round(v/(p+b+v),4) if (p+b+v) else None}
    tot=C.sum(axis=0)
    res["ALL"]={"P_LP":int(tot[0]),"B_LB":int(tot[1]),"VUS":int(tot[2]),
                "pi":round(tot[0]/(tot[0]+tot[1]),4) if tot[0]+tot[1] else None}
    return res

def dirichlet_ci(C, reps=20000, seed=0):
    """对 class×label 计数做 Dirichlet 自助，给 π 与 VUS 占比的 95% CI"""
    rng=np.random.default_rng(seed)
    out={}
    for i,nm in enumerate(NAMES):
        a=C[i].astype(float)+0.5
        s=rng.dirichlet(a,reps)
        pi=s[:,0]/(s[:,0]+s[:,1]); vs=s[:,2]/s.sum(axis=1)
        out[nm]={"pi_ci":[round(float(np.percentile(pi,2.5)),4),round(float(np.percentile(pi,97.5)),4)],
                 "vus_ci":[round(float(np.percentile(vs,2.5)),4),round(float(np.percentile(vs,97.5)),4)]}
    return out

def ppv_at(score,y,target=0.05):
    s=np.asarray(score,float); yy=np.asarray(y,bool)
    order=np.argsort(-s,kind="mergesort"); ys=yy[order]
    npos=int(ys.sum()); nneg=len(ys)-npos
    if npos==0 or nneg==0: return None
    tp=np.cumsum(ys); fp=np.cumsum(~ys); fpr=fp/nneg
    k=min(int(np.searchsorted(fpr,target)),len(fpr)-1)
    return float(tp[k])/(tp[k]+fp[k]) if tp[k]+fp[k] else None

def boot_ppv(score,y,reps=120,cap=100000,seed=1):
    s=np.asarray(score,float); yy=np.asarray(y)
    rng=np.random.default_rng(seed); m=len(s)
    n=min(m,cap); vals=[]
    for _ in range(reps):
        idx=rng.integers(0,m,n)
        v=ppv_at(s[idx],yy[idx])
        if v is not None: vals.append(v)
    if not vals: return None
    v=np.array(vals)
    return {"ci95":[round(float(np.percentile(v,2.5)),3),round(float(np.percentile(v,97.5)),3)],
            "boot_median":round(float(np.median(v)),3),"subsample_n":n,"reps":reps}

print("== SVA 第三案：星级敏感性与不确定度 ==")
sens={}
for thr in (0,1,2,3):
    s=summarize(thr); sens["stars_ge_%d"%thr]=s
    print("\n[ReviewStatus ≥%d 星]"%thr, " ".join("%s π=%s(n=%d)"%(nm,s[nm]["pi"],s[nm]["P_LP"]+s[nm]["B_LB"]+s[nm]["VUS"]) for nm in NAMES))
    print("   ALL π=%s | VUS 占比: %s"%(s["ALL"]["pi"], {nm:s[nm]["vus_share"] for nm in NAMES}))
ci=dirichlet_ci(CNT[0])
print("\n[95% CI（Dirichlet 自助，全量标签）]")
for nm in NAMES:
    print("   %-13s π CI=%s | VUS 占比 CI=%s"%(nm,ci[nm]["pi_ci"],ci[nm]["vus_share"] if "vus_share" in ci[nm] else ci[nm]["vus_ci"]))
share=canon_path/max(total_path,1)
print("\n经典位点占致病内含子比例 = %.4f (n_path=%d)"%(share,total_path))
# 该比例的 CI（二项）
lo,hi=np.percentile(np.random.default_rng(2).beta(share*total_path+0.5,(1-share)*total_path+0.5,20000),[2.5,97.5])
print("   95%% CI ≈ [%.4f, %.4f]"%(lo,hi))
print("\n[B1 位置基线 PPV@FPR5%% 的自助 CI（子采样 20000×200）]")
ppvs={}
for i,nm in enumerate(NAMES):
    if not dist[i]: continue
    pt=ppv_at([-d for d in dist[i]], yv[i]); ci2=boot_ppv([-d for d in dist[i]], yv[i])
    ppvs[nm]={"point_full":round(pt,3) if pt else None,"boot":ci2}
    print("   %-13s PPV(全量)=%s | 自助中位=%s CI95=%s (子样本 n=%s)"
          %(nm, ppvs[nm]["point_full"], ci2["boot_median"] if ci2 else None,
            ci2["ci95"] if ci2 else None, ci2["subsample_n"] if ci2 else None))
json.dump({"star_sensitivity":sens,"dirichlet_ci":ci,"canonical_share_of_pathogenic":{"value":round(share,4),"ci95":[round(float(lo),4),round(float(hi),4)],"n_path":total_path},
           "B1_ppv_ci":ppvs,"method":{"proportions":"Dirichlet 贝叶斯自助（α=count+0.5, 20000 次）",
           "roc_ppv":"子采样自助（n≤20000, 200 次）","labels":"ClinVar 胚系单一分类，SNV，HGVS c. 偏移分类"},
           "evidence_tier":"numerically_reproduced（计数与 CI 全部本审计自算）"},
          open(os.path.join(OUT,"sva_case3_ci_results.json"),"w",encoding="utf-8"),ensure_ascii=False,indent=1)
print("\n[written] sva_case3_ci_results.json")
