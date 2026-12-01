# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# =====================================================================
# 02_候选基因集构建.R
# 用途：按 V2 大纲定义候选空间 = MitoCarta3.0 ∩ HAGR（CellAge ∪ GenAge）。
# 产出：03_基因集/ 下的 mitocarta_genes.csv、hagr_genes.csv、
#        candidate_mito_senescence_genes.csv。
# =====================================================================

# ---------- 0. 参数 ----------
mitocarta_xls <- file.path(PROJECT_ROOT, "03_gene_sets/Human.MitoCarta3.0.xls")
gene_dir <- file.path(PROJECT_ROOT, "03_gene_sets")
dir.create(gene_dir, showWarnings = FALSE, recursive = TRUE)

library(readxl)

# ---------- 1. MitoCarta3.0 全量基因 ----------
message("[1/3] 读取 MitoCarta3.0 ...")
sheets <- excel_sheets(mitocarta_xls)
main_sheet <- sheets[grepl("Human", sheets, ignore.case = TRUE)][1]
mito_tab <- read_excel(mitocarta_xls, sheet = main_sheet)
# 符号列可能是 Symbol / Gene Symbol / HGNC
sym_col <- head(intersect(c("Symbol", "Gene Symbol", "HGNC", "Symbol(HGNC)"), colnames(mito_tab)), 1)
if (length(sym_col) == 0) stop("未找到基因符号列，实际列名: ", paste(colnames(mito_tab), collapse = ", "))
mitocarta_genes <- sort(unique(toupper(trimws(mito_tab[[sym_col]]))))
mitocarta_genes <- mitocarta_genes[mitocarta_genes != "" & !is.na(mitocarta_genes)]
message("MitoCarta3.0 基因数: ", length(mitocarta_genes))
write.csv(data.frame(gene = mitocarta_genes), file.path(gene_dir, "mitocarta_genes.csv"), row.names = FALSE)

# ---------- 2. HAGR（CellAge ∪ GenAge） ----------
# 说明：HAGR 基因列表若已存在本地 CSV 则直接读取；否则停止并提示。
hagr_file <- file.path(gene_dir, "hagr_genes.csv")
if (!file.exists(hagr_file)) {
  stop("缺少 HAGR 列表文件: ", hagr_file, "。请先提供 CellAge/GenAge 基因列表。")
}
hagr_genes <- sort(unique(toupper(trimws(read.csv(hagr_file)$gene))))
message("HAGR(CellAge∪GenAge) 基因数: ", length(hagr_genes))

# ---------- 3. 交集候选 ----------
candidate <- sort(intersect(mitocarta_genes, hagr_genes))
message("[3/3] MitoCarta3.0 ∩ HAGR 候选数: ", length(candidate))
print(candidate)
write.csv(data.frame(gene = candidate), file.path(gene_dir, "candidate_mito_senescence_genes.csv"), row.names = FALSE)
message("=== 完成。候选基因集: ", file.path(gene_dir, "candidate_mito_senescence_genes.csv"), " ===")
