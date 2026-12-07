#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sva_case5_spip.py — SVA 现审 #5：SPiP 实验标注大基准（n=99,616，π≈1.93%）
数据：Leman et al. SPiP 基准（Nat Genet 2023, 10.1038/s41588-023-01405-0）
      补充表 HUMU-43-2308-s003.csv（CC-BY 4.0），含 spliceAI_score / SQUIRLS / prob_RF / DistSS
本审计自算：位置基线 B1=-|DistSS|；AUC（秩和，含并列）；配对 bootstrap ΔAUC 95%CI；
             0.2 阈值工作点 PPV/NRR；按 |DistSS| 分档的基率感知分析。
不运行任何模型权重。标签=作者体外 RNA 实验标注 class_splice。
"""
import tarfile, csv, os, io, json
import numpy as np

D = r"D:\Synthesis\sva\data\plos\x\s004\Analyzing-the-performance-of-deep-learning-splice-prediction-algorithms-main\SPiP Benchmark"
OUT = r"D:\Synthesis\sva\sva_case5_spip_results.json"
LOG = io.open(r"C:\Users\一梦\AppData\Local\Temp\qwenwork\case5.log", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a); LOG.write(s + "\n"); LOG.flush(); print(s, flush=True)

t = tarfile.open(os.path.join(D, "HUMU-43-2308-s003.csv.tar.gz"), "r:gz")
lines = t.extractfile(t.getmembers()[0]).read().decode("utf-8", "replace").split("\n")
hi = next(i for i, l in enumerate(lines) if l.startswith("variant\t"))
cols = [c.strip() for c in lines[hi].split("\t")]
ix = {c: i for i, c in enumerate(cols)}
rows = [r for r in csv.reader(lines[hi+1:], delimiter="\t") if r and r[0].strip() and not r[0].startswith("#")]
nc = len(cols); rows = [r + [""]*(nc-len(r)) for r in rows]
N = len(rows); P("rows", N)

def num(x):
    try:
        v = float(x)
        return v if v == v else np.nan
    except Exception:
        return np.nan

y   = np.array([0 if r[ix["class_splice"]].strip() == "0" else 1 for r in rows], dtype=bool)
dss = np.array([num(r[ix["DistSS"]]) for r in rows])
sai = np.array([num(r[ix["spliceAI_score"]]) for r in rows])
squ = np.array([num(r[ix["SQUIRLS"]]) for r in rows])
prf = np.array([num(r[ix["prob_RF"]]) for r in rows])
reg = np.array([r[ix["RegType"]].strip() for r in rows])
vtd = np.array([r[ix["variant"]].strip() for r in rows])
thr = np.array([r[ix["spliceai_0.2"]].strip() for r in rows])
ok = ~np.isnan(dss)
P("DistSS 可用 %d/%d | π=%.5f (pos=%d)" % (ok.sum(), N, y[ok].mean(), int(y[ok].sum())))

def rankdata(x):
    o = np.argsort(x, kind="mergesort"); r = np.empty(len(x)); sx = x[o]; i = 0
    while i < len(x):
        j = i
        while j+1 < len(x) and sx[j+1] == sx[i]: j += 1
        r[o[i:j+1]] = (i+j)/2.0 + 1; i = j+1
    return r
def auc(s, yy):
    m = ~np.isnan(s)
    s = s[m]; yy = yy[m]
    n1 = int(yy.sum()); n0 = len(yy)-n1
    if n1 < 2 or n0 < 2: return None
    r = rankdata(s)
    a = (r[yy].sum() - n1*(n1+1)/2.0)/(n1*n0)
    return float(a) if a == a else None

B1 = -np.abs(dss)                      # 位置基线：离最近剪接位点越近越可能致效
REP = 300; rng = np.random.default_rng(20261207)

def analyze(mask, tag):
    sub = {k: v[mask] for k, v in {"y": y, "B1": B1, "SpliceAI": sai, "SQUIRLS": squ, "prob_RF": prf}.items()}
    yy = sub["y"]
    P("\n===== %s  n=%d  π=%.5f  pos=%d" % (tag, mask.sum(), yy.mean(), int(yy.sum())))
    a_b1 = auc(sub["B1"], yy)
    P("  B1 位置基线 AUC = %s" % (round(a_b1,4) if a_b1 else "—"))
    res = {"n": int(mask.sum()), "pi": round(float(yy.mean()),6), "B1_auc": round(a_b1,4) if a_b1 else None, "preds": {}}
    for k in ["SpliceAI", "SQUIRLS", "prob_RF"]:
        a = auc(sub[k], yy)
        if a is None: continue
        # 配对 bootstrap ΔAUC
        ds = []
        idx = np.arange(mask.sum())
        for _ in range(REP):
            b = rng.integers(0, mask.sum(), mask.sum())
            x = auc(sub[k][b], yy[b]); z = auc(sub["B1"][b], yy[b])
            if x is None or z is None: continue
            ds.append(x-z)
        ds = np.array(ds)
        ci = [round(float(np.percentile(ds,2.5)),4), round(float(np.percentile(ds,97.5)),4)]
        p = float((np.sum(ds <= 0)+1)/(len(ds)+1))
        res["preds"][k] = {"auc": round(a,4), "delta_vs_B1": round(float(a-a_b1),4),
                           "ci95": ci, "p_one_sided": round(p,4), "boot_reps": int(len(ds))}
        verdict = "显著优于位置基线" if p < 0.05 and a-a_b1 > 0 else ("无显著增益" if p > 0.05 else "显著劣于基线")
        P("  %-9s AUC=%.4f  Δvs B1=%+0.4f CI=[%s] p=%.4f → %s" % (
            k, a, a-a_b1, ",".join("%.4f"%c for c in ci), p, verdict))
    return res

R = {}
R["overall"] = analyze(ok, "全体（实验标注大基准）")

# 按 |DistSS| 分档
bins = [(0,2,"canonical ±1–2"), (3,10,"近端 3–10"), (11,50,"中间 11–50"), (51,200,"较深 51–200"), (201,10**9,"深区 >200")]
R["by_dist"] = {}
for lo, hi2, name in bins:
    m = ok & (np.abs(dss) >= lo) & (np.abs(dss) <= hi2)
    P("\n---- 分档 %s ----" % name)
    R["by_dist"][name] = analyze(m, name)

# DeepIntron RegType 单独
m = ok & (reg == "DeepIntron")
P("\n---- RegType=DeepIntron ----")
R["DeepIntron_regtype"] = analyze(m, "RegType DeepIntron")

# 0.2 阈值工作点（作者推荐阈值）+ 基率外推
def wp(score, mask, thr_v=0.2):
    s = score[mask]; yy = y[mask]
    m = ~np.isnan(s)
    s = s[m]; yy = yy[m]
    pred = s >= thr_v
    tp = int((pred & yy).sum()); fp = int((pred & ~yy).sum())
    fn = int((~pred & yy).sum()); tn = int((~pred & ~yy).sum())
    ppv = tp/(tp+fp) if tp+fp else float("nan")
    sens = tp/(tp+fn) if tp+fn else float("nan")
    spec = tn/(tn+fp) if tn+fp else float("nan")
    pop = yy.mean()
    nrr = (ppv/pop) if pop else float("nan")
    return {"flagged": tp+fp, "TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "PPV": round(float(ppv),4), "sensitivity": round(float(sens),4),
            "specificity": round(float(spec),4), "prior_in_set": round(float(pop),5),
            "NRR": round(float(nrr),3)}
P("\n===== SpliceAI 阈值 0.2 工作点 =====")
R["threshold_02"] = {"overall": wp(sai, ok)}
for nm, ex in [("仅经典位点外 (|d|>2)", ok & (np.abs(dss) > 2)),
               ("深区 (|d|>50)", ok & (np.abs(dss) > 50)),
               ("DeepIntron", m)]:
    R["threshold_02"][nm] = wp(sai, ex)
for k, v in R["threshold_02"].items():
    P("  %-22s flagged=%6d TP=%4d FP=%5d PPV=%.4f sens=%.4f spec=%.5f π=%.5f NRR=%.2f" % (
        k, v["flagged"], v["TP"], v["FP"], v["PPV"], v["sensitivity"], v["specificity"],
        v["prior_in_set"], v["NRR"]))

# 用 NRR 把 PPV 外推到真实临床先验
P("\n===== 先验外推（PPV = NRR×π，取全体 NRR）=====")
nrr = R["threshold_02"]["overall"]["NRR"]
R["ppv_at_priors"] = {}
for pi in [0.001, 0.004, 0.02, 0.1]:
    R["ppv_at_priors"][("%.3f" % pi)] = round(min(1.0, nrr*pi), 4)
    P("  π=%.3f → PPV≈%.4f" % (pi, min(1.0, nrr*pi)))

# 对照构成披露
R["control_composition"] = {"snp_common": int((vtd == "snp").sum()), "var_rna": int((vtd == "var").sum())}
P("\n对照构成: 常见 SNP(MAF>5%%)=%d | 体外 RNA 研究的 var=%d" % (
    R["control_composition"]["snp_common"], R["control_composition"]["var_rna"]))
R["source"] = "SPiP benchmark supplementary HUMU-43-2308-s003.csv (CC-BY 4.0); Leman et al. Nat Genet 2023"
R["evidence_tier"] = "numerically_reproduced（AUC/CI/PPV 由本审计自作者发布的变体级分数重算）"
R["note"] = "不运行模型权重；标签为作者体外 RNA 实验标注 class_splice；DistSS 符号约定经数据核实为 donor→正/acceptor→负，故基线用 |DistSS|"
json.dump(R, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
P("\n[written] " + OUT)
LOG.close()
