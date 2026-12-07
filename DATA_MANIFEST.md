# 数据清单
- GENCODE v44 basic annotation GTF: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz (29,570,410 B)
- ClinVar variant_summary.txt.gz: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz (458,604,222 B)
- CI-SpliceAI__Comparison: https://github.com/YStrauch/CI-SpliceAI__Comparison (predictions.csv 385,768 B; variants.csv 165,602 B; CC-BY 4.0)
- 结果：sva_case1_results.json / sva_case2_results.json / sva_case3_ci_results.json


## 现审 #4（s005 Barbosa curated 深区集）
- `splicing_pathogenic_manual_curation/pathogenic.vcf.gz` + `benign.vcf.gz`：作者发布变体级分数（含 SpliceAI/CI-SpliceAI/PDIVAS/SQUIRLS/TraP 等 35+ 键）
- 来源：PLoS ONE 10.1371/journal.pone.0348885 补充材料 s005（CC-BY 4.0）
- 解析：pathogenic 240 / benign 242；偏移 12–1402（均为深区）
- 脚本 `sva_case4_deep.py` → `results/sva_case4_deep_results.json`
