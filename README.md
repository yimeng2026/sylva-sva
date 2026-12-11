# SVA — Splicing Variant Audit（剪接变异效应审计）

RIA（研究诚信评估）家族**第六层**：对剪接变异效应预测器（SpliceAI / CI-SpliceAI / SQUIRLS / MMSplice / MaxEntScan 等）做**独立、可复算、预设判废标准**的第三方审计。**不运行任何模型权重**，只用公开注释(GENCODE)、公开标签(ClinVar)与作者发布的变体级分数（CC-BY 4.0），执行 RIA 核心四硬规则。

## 已出结论（Under Suspicion，可翻案）
| # | 宣称 | 裁决 |
|---|---|---|
| 1 | 剪接基准高性能≈临床效用 | **OVERCLAIM_ASCERTAINMENT**：91.1% 致病内含子变异位于经典位点±2；类别先验 0.994→0.023→0.004；PPV@FPR5% 0.917→0.050→0.006（NRR 1.1→19.9→158.3） |
| 2 | 默认阈值 0.5 可用于临床筛查 | **OVERCLAIM_CLASS_DEPENDENT**：深度内含子最佳阈值低一个数量级；根源=类别先验差两个数量级 |
| 3 | DL 优势只是位置富集 | **REJECTED（被本审计否证）**：剔除经典位点后 SpliceAI−位置基线 ΔAUC=+0.182（95%CI 0.136–0.229，p=0.001）；位置单独已达 0.768 |
| 4 | 基准 AUC/PPV 可代表临床 | **OVERCLAIM_BASE_RATE_MISMATCH**：基准先验 0.223(深)/0.518(全) vs 真实 0.004/0.098 → SpliceAI 深度内含子 PPV 0.806→0.055（NRR≈18） |
| 5 | 逐类 AUC 可跨类比较 | **BENCHMARK_LIMITATION**：canonical 类 π=0.986 时 SQUIRLS AUC 0.358（低于随机），类内 AUC 塌缩 |

## 运行（零 GPU）
```bash
python sva_audit.py --selftest   # 判据台自检
python sva_audit.py              # 第一案：GENCODE × ClinVar 先验与位置基线
python sva_case2.py              # 第二案：变体级分数自算 AUC/ROC/bootstrap
python sva_case3_ci.py           # 第三案：星级评审敏感性 + bootstrap 95%CI
```
## 数据（一手公开，见 DATA_MANIFEST.md）
GENCODE v44（527,765 剪接位点）· ClinVar variant_summary（1,104,528 内含子偏移 SNV）· YStrauch/CI-SpliceAI__Comparison（1,316 变异变体级分数，CC-BY 4.0）
## 证据档与边界
`numerically_reproduced`（指标/CI 全部本审计重算）＋ `machine_checked`（引用作者阈值结论）。
经典二核苷酸以 HGVS 偏移 ±1–2 代理，序列级 GT/AG 校验待参考基因组；未运行模型推理，不声称复现模型输出。**不构成临床建议。**
## 合规
Apache-2.0（本审计代码/文档）；第三方按各自条款署名；SpliceAI 权重/预计算分数限非商业——本审计不使用权重。


| #4 | 深度内含子 curated 集：DL vs 位置基线 | SpliceAI 0.961 vs B1 0.602（Δ+0.359, p=0.001）；GERP/phyloP/SiPhy/DANN/CAPICE/SPiP 无增益，phastCons 显著劣于基线 | numerically_reproduced |

## 发布

本报告已存档于 Zenodo：concept DOI **10.5281/zenodo.24940147**（version 10.5281/zenodo.24940148），页面 https://zenodo.org/records/24940148（Report, CC-BY-4.0, 2026-12-07）。

| #5 | SPiP 大基准 n=99,616（π=1.93%） | 位置基线 \|DistSS\| AUC 0.9712 > SpliceAI 0.9520（Δ−0.019）；分层后 DL 有真实增量；prob_RF 样本外无泄漏 | numerically_reproduced |

## 🔗 关联项目（千界花园）

| 项目 | 关系 |
|---|---|
| [TOE-SYLVA](https://github.com/yimeng2026/TOE-SYLVA) | 母工程 |
| [evidence-schema](https://github.com/yimeng2026/evidence-schema) | 证据格式 |

**完整目录**：[garden-index](https://github.com/yimeng2026/garden-index)

---

**跨线连接层**：[映射表](https://github.com/yimeng2026/garden-crosswalk) · [领域模板](https://github.com/yimeng2026/garden-templates) · [端到端演示](https://github.com/yimeng2026/garden-demo) · [总索引](https://github.com/yimeng2026/garden-index)
