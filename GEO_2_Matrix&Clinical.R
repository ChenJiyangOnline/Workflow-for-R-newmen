##======================##
#program: GEO数据整理为 matrix.Rds + clinical.Rds（gene-level表达矩阵 + 临床表）
##======================##

suppressPackageStartupMessages({
  library(GEOquery)
  library(tidyverse)
})

#===== 0) 参数 ====# 
root_path  <- "D:/"
data_dir   <- file.path(root_path, "07.Data")
gse_number <- ""   # TODO: e.g. "GSEXXXX"
gpl_symbol_col_candidates <- c("GENE_SYMBOL", "Gene Symbol", "Gene symbol", "SYMBOL", "Symbol")

#===== 1) 下载并提取 eSet / exp / pd ====# 
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
gse_list <- getGEO(gse_number, destdir = data_dir, getGPL = FALSE)
eSet <- gse_list[[1]]

exp_raw <- exprs(eSet)
exp <- log2(exp_raw + 1)

pd <- pData(eSet)
gpl_number <- annotation(eSet)

#===== 2) 生成 clinical（samples + disease）===# 
# 你可以在这里替换成你真正用于分组的列或规则
# 示例：pd$`clinical phenotype:ch1` 包含 "healthy" / 其它
disease_from_pd <- function(pd) {
  if (!"clinical phenotype:ch1" %in% colnames(pd)) stop("pd中找不到列：clinical phenotype:ch1，请修改 disease_from_pd()")
  ifelse(str_detect(pd$`clinical phenotype:ch1`, regex("healthy", ignore_case = TRUE)),
         "control", "osteoporosis")
}

clinical <- tibble(
  samples = rownames(pd),
  disease = disease_from_pd(pd)
) %>% as.data.frame()

#===== 3) 对齐 exp 列顺序到 clinical$samples ====# 
exp <- exp[, match(clinical$samples, colnames(exp)), drop = FALSE]

#===== 4) 下载 GPL 注释并抽取 probe_id - symbol ====# 
gpl <- getGEO(gpl_number, destdir = data_dir)
gpl_tbl <- gpl@dataTable@table %>% as_tibble()

probe_col <- "ID"
symbol_col <- intersect(gpl_symbol_col_candidates, colnames(gpl_tbl))[1]
if (is.na(symbol_col)) stop("GPL注释表中未找到常见的 symbol 列名，请查看 colnames(gpl@dataTable@table) 后手动指定")

ids <- gpl_tbl %>%
  transmute(
    probe_id = .data[[probe_col]] %>% as.character(),
    symbol   = .data[[symbol_col]] %>% as.character()
  ) %>%
  filter(!is.na(symbol), symbol != "", !str_detect(symbol, "///"))

#===== 5) probe-level -> gene-level（多探针同symbol取均值）===# 
exp_df <- exp %>%
  as.data.frame() %>%
  rownames_to_column("probe_id") %>%
  mutate(probe_id = as.character(probe_id)) %>%
  inner_join(ids, by = "probe_id") %>%
  select(symbol, all_of(clinical$samples))

matrix_df <- exp_df %>%
  group_by(symbol) %>%
  summarise(across(all_of(clinical$samples), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  as.data.frame()

rownames(matrix_df) <- matrix_df$symbol
matrix_df$symbol <- NULL

#===== 6) 最终校验顺序并保存 ====# 
matrix_df <- matrix_df[, clinical$samples, drop = FALSE]

saveRDS(matrix_df, file.path(data_dir, "matrix.Rds"))
saveRDS(clinical,  file.path(data_dir, "clinical.Rds"))
