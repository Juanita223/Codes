library(pheatmap)

inputFile = "heatmap.txt"
groupFile = "group.txt"
outFile = "heatmap.pdf"

rt = read.table(
  inputFile,
  header = T,
  sep = "\t",
  row.names = 1,
  check.names = F
)
ann = read.table(
  groupFile,
  header = T,
  sep = "\t",
  row.names = 1,
  check.names = F
)

bk <- c(seq(0.2, 0.7, by = 0.01), seq(0.75, 0.9, by = 0.03))

#绘制
pdf(file = outFile,
    width = 6,
    height = 3)
pheatmap(
  rt,
  annotation = ann,
  cluster_cols = F,
  color = colorRampPalette(c("blue", "white", "red"))(90),
  show_colnames = F,
  scale = "none",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6,
  cutree_row = 4,
  breaks = bk,
  legend_breaks = seq(0.2, 0.8, 0.2)
)
dev.off()
