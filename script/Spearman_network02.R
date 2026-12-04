#!/usr/bin/env Rscript

# 关闭警告信息
options(warn = -1)

# 设置清华源
site <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
options(repos = c(CRAN = site))

# 解析命令行参数
if (!suppressWarnings(suppressMessages(require("optparse", character.only = TRUE)))) {
  install.packages("optparse", repos = site)
  require("optparse", character.only = TRUE)
}

option_list <- list(
  make_option(c("-i", "--input"), type = "character",
              default = "result/tax/otutab_amplicon.txt",
              help = "OTU/ASV table [default %default]"),
  make_option(c("-g", "--group"), type = "character",
              default = "result/tax/sample_amplicon.txt",
              help = "Group information [default %default]"),
  make_option(c("-t", "--tax"), type = "character",
              default = "result/tax/taxonomy_amplicon.txt",
              help = "Taxonomy information [default %default]"),
  make_option(c("-o", "--output"), type = "character",
              default = "result/tax/",
              help = "Output directory [default %default]"),
  make_option(c("-w", "--width"), type = "numeric",
              default = 120 * 1.5,
              help = "Figure width (mm) [default %default]"),
  make_option(c("-e", "--height"), type = "numeric",
              default = 80 * 1.5,
              help = "Figure height (mm) [default %default]")
)

opts <- parse_args(OptionParser(option_list = option_list))
if (opts$output == "") opts$output <- opts$input

# ============================================================
# 1. 安装并加载所需 R 包
# ============================================================

cran_packages <- c("BiocManager", "dplyr", "ggplot2", "forcats",
                   "conflicted", "ggstar", "ggrepel", "igraph",
                   "tidyverse", "ggClusterNet")

for (p in cran_packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "ggClusterNet") {
      if (!requireNamespace("remotes", quietly = TRUE)) {
        install.packages("remotes")
      }
      remotes::install_github("taowenmicro/ggClusterNet")
    } else {
      install.packages(p)
    }
  }
  library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
}

bioc_packages <- c("MicrobiotaProcess", "phyloseq", "ggtree", "ggtreeExtra")

for (p in bioc_packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
  library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
}

conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")
conflict_prefer("tax_table", "phyloseq")

# ============================================================
# 2. 导入数据并构建 phyloseq 对象
# ============================================================

OTU <- read.table(opts$input, check.names = FALSE, row.names = 1,
                  header = TRUE, sep = "\t")
sample <- read.table(opts$group, check.names = FALSE, row.names = 1,
                     header = TRUE, sep = "\t")
Tax <- read.table(opts$tax, check.names = FALSE, row.names = 1,
                  header = TRUE, sep = "\t")

ps <- phyloseq(
  sample_data(sample),
  otu_table(as.matrix(OTU), taxa_are_rows = TRUE),
  tax_table(as.matrix(Tax))
)

# ============================================================
# 3. 输出目录
# ============================================================

netpath <- paste0(opts$output, "/network.new/")
dir.create(netpath, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 4. 计算相关矩阵，并截断负值以避免 igraph 模块度报错
# ============================================================

# 使用 corMicro 单独计算 Spearman 相关矩阵
# 参数与原 network.pip 调用保持一致
cor_result <- corMicro(
  ps = ps,
  N = 500,
  r.threshold = 0.6,
  p.threshold = 0.05,
  method = "spearman"
)

cortab <- cor_result[[1]]

# 关键修复：将负相关截断为 0，消除 igraph 模块度计算中的负权重
cortab[cortab < 0] <- 0

saveRDS(cortab, paste0(netpath, "cor.matrix.pos.rds"))

# ============================================================
# 5. 基于正相关矩阵进行模块划分和布局
# ============================================================

# 使用 model_maptree2 完成模块化布局
# 不再经过 network.pip()，从而绕过其内部的模块度计算
layout_result <- model_maptree2(
  cor = cortab,
  method = "cluster_fast_greedy"
)

node <- layout_result[[1]]
module <- layout_result[[2]]

# 构建 igraph 对象以计算节点属性
ig <- make_igraph(cortab)

# 将 igraph 属性合并到节点表
node$igraph.degree <- igraph::degree(ig)[match(node$ID, igraph::V(ig)$name)]

# 合并分类学信息（Phylum）
tax_df <- as.data.frame(Tax)
tax_df$ID <- rownames(tax_df)

if ("Phylum" %in% colnames(tax_df)) {
  node <- merge(node, tax_df[, c("ID", "Phylum")], by = "ID", all.x = TRUE)
} else {
  # 若无 Phylum 列，尝试使用 Kingdom 或第一个分类列
  first_tax_col <- colnames(tax_df)[1]
  node <- merge(node, tax_df[, c("ID", first_tax_col)], by = "ID", all.x = TRUE)
  colnames(node)[ncol(node)] <- "Phylum"
}

# ============================================================
# 6. 提取边数据用于可视化
# ============================================================

# 从正相关矩阵中提取上三角非零元素作为边
edge <- data.frame(
  X1 = character(0),
  X2 = character(0),
  cor = numeric(0)
)

for (i in 1:(nrow(cortab) - 1)) {
  for (j in (i + 1):ncol(cortab)) {
    if (cortab[i, j] != 0) {
      edge <- rbind(edge, data.frame(
        X1 = rownames(cortab)[i],
        X2 = colnames(cortab)[j],
        cor = cortab[i, j],
        stringsAsFactors = FALSE
      ))
    }
  }
}

# 为边添加坐标（从节点表中匹配）
node_coords <- node[, c("ID", "X1", "X2")]
colnames(node_coords) <- c("ID", "x", "y")

edge <- merge(edge, node_coords, by.x = "X1", by.y = "ID", all.x = TRUE)
colnames(edge)[colnames(edge) == "x"] <- "X1_x"
colnames(edge)[colnames(edge) == "y"] <- "X1_y"

edge <- merge(edge, node_coords, by.x = "X2", by.y = "ID", all.x = TRUE)
colnames(edge)[colnames(edge) == "x"] <- "X2_x"
colnames(edge)[colnames(edge) == "y"] <- "X2_y"

# ============================================================
# 7. 绘制网络图
# ============================================================

# 图1：基础网络图（使用 ggClusterNet 的默认风格，若有对应绘图对象可直接使用）
# 此处直接使用自定义 ggplot 绘制，兼容原有第二个图的风格

p <- ggplot() +
  geom_segment(
    aes(x = X1_x, y = X1_y, xend = X2_x, yend = X2_y, color = cor),
    data = edge,
    linewidth = 0.2,
    alpha = 0.7
  ) +
  geom_point(
    aes(x, y, fill = Phylum, size = igraph.degree),
    pch = 21,
    data = node,
    color = "white"
  ) +
  scale_colour_gradient(low = "#66c2a4", high = "#BC80BD") +
  scale_size(range = c(0.6, 3.5)) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  theme(
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.background = element_rect(colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  )

ggsave(paste0(opts$output, "Spearman_network_pos.pdf"),
       plot = p, width = 10, height = 6, dpi = 600)

# 保存节点和边数据，便于后续检查
write.table(node, paste0(netpath, "node_pos.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(edge, paste0(netpath, "edge_pos.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("网络分析完成。\n")
cat("相关矩阵（负值已截断）:", paste0(netpath, "cor.matrix.pos.rds"), "\n")
cat("网络图:", paste0(opts$output, "Spearman_network_pos.pdf"), "\n")

