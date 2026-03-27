remotes::install_github('cailab-tamu/scTenifoldKnk')

library(Seurat)
library(scTenifoldKnk)
library(igraph)
library(ggrepel)
library(dplyr) 

load('../孙伟/10.黑色素瘤/hssl_tref.rds')
sc <- scRNA[,scRNA$cell_type %in% c('endothelial cells','Endothelial cells','Follicular cells')]
expr_matrix <- sc@assays$RNA@data
dim(expr_matrix)

# 提取前1000个高变基因（根据方差排序）
variable_genes <- VariableFeatures(sc)[1:3000]
# 基于细胞类型和高变基因创建子集
cell_subset <- subset(sc,                       
                      features = variable_genes)# 确认子集中的细胞类型
table(sc$cell_type4)# 随机采样细胞 ----# 设置随机种子确保结果可重复（使用2026年作为种子）

set.seed(2026)# 从子集中随机抽取1000个细胞（避免计算量过大）
sampled_cells <- sample(1:ncol(cell_subset), 1000, replace = FALSE)
cell_subset <- cell_subset[, sampled_cells]# 提取表达矩阵 ----# 获取原始计数矩阵（counts layer）
expression_matrix <- LayerData(cell_subset,                                              
                               assay = "RNA",                                             
                               layer = 'counts')

target_gene <- 'TTN'  # 要模拟敲除的基因# 检查目标基因是否存在表达矩阵中
gene_presence <- target_gene %in% rownames(expression_matrix)
print(paste("目标基因", target_gene, "存在于表达矩阵中:", gene_presence))

set.seed(2026)
perturbation_results <- scTenifoldKnk(# 输入参数  
  countMatrix = expression_matrix, # 表达矩阵  
  gKO = target_gene,                # 要敲除的目标基因  
  # 质量控制参数  
  qc = TRUE,                        # 是否进行质量控制  
  qc_mtThreshold = 0.1,             # 线粒体基因表达阈值  
  qc_minLSize = 1000,               # 最小文库大小  
  # 网络构建参数  
  nc_lambda = 0,                    # 正则化参数  
  nc_nNet = 10,                     # 构建的网络数量  
  nc_nCells = 250,                  # 每个网络的细胞数量  
  nc_nComp = 3,                     # 主成分数量  
  nc_scaleScores = TRUE,            # 是否缩放分数  
  nc_symmetric = FALSE,             # 是否构建对称网络  
  nc_q = 0.9,                       # 分位数阈值  
  # 张量分解参数  
  td_K = 3,                         # 张量分解的秩  
  td_maxIter = 1000,                # 最大迭代次数  
  td_maxError = 1e-05,              # 收敛误差阈值  
  td_nDecimal = 3,                  # 小数位数  
  # 流形对齐参数  
  ma_nDim = 2,                      # 流形对齐维度  
  # 并行计算设置  
  nCores =6   # 使用所有可用的CPU核心 parallel::detectCores()
)

#网络图
plotKO(perturbation_results,
       gKO = target_gene,
       annotate = FALSE,# 设置TRUE容易因为网络问题报错
       q = 0.99)

head(perturbation_results[["manifoldAlignment"]])
result[["manifoldAlignment"]][c("X_CCL20","X_NEAT1","X_AOC1"), ]

#
significant_threshold <- 0.05# 提取差异调控基因 ----
differential_genes <- perturbation_results$diffRegulation %>%  # 计算log2倍数变化  
  mutate(log_fold_change = log2(FC)) %>%  # 排除目标基因本身  
  filter(gene != target_gene) %>%  # 筛选显著差异基因  
  filter(p.value < significant_threshold)# 转换数值列类型（确保数据类型正确）
numeric_columns <- 2:7
differential_genes[, numeric_columns] <- sapply(differential_genes[, numeric_columns], as.numeric)# 保存结果到Excel文件
output_filename <- paste0('1_', target_gene, "_虚拟扰动结果.csv")
write.csv(perturbation_results$diffRegulation, output_filename,quote = F)# 预览结果
head(differential_genes)


top_n_genes <- 20# 选择绝对值最大的前20个基因
differential_genes_top <- differential_genes %>%  
  mutate(abs_logfc = abs(log_fold_change)) %>%  
  arrange(desc(abs_logfc)) %>%  
  slice_head(n = top_n_genes)# 创建条形图
ggplot(differential_genes_top,        
       aes(x = reorder(gene, log_fold_change),            
           y = log_fold_change,           
           fill = '#5A9BD4')) +  
  geom_bar(stat = 'identity', alpha = 0.8,fill = '#5A9BD4') +  # 添加数值标签  
  geom_text(aes(label = sprintf("%.2f", log_fold_change)),            
            hjust = ifelse(differential_genes_top$log_fold_change > 0, -0.2, 1.2),            
            size = 3,            
            color = "black") +  
  coord_flip() +  
  labs(title = paste("Top", top_n_genes, "Differentially Regulated Genes"),       
       subtitle = paste("KO gene:", target_gene),       
       x = "Gene",        
       y = "log2(FC)") +
  theme_classic() +  
  theme(    axis.text = element_text(size = 10, color = "black"),    
            axis.title = element_text(size = 12, face = "bold"),    
            plot.title = element_text(size = 14, face = "bold", hjust = 0.5),    
            plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),    
            panel.grid.major = element_blank(),    
            panel.grid.minor = element_blank(),    
            legend.position = "none"  ) +  
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  # 为标签留出空间# 保存图形


volcano_data <- perturbation_results$diffRegulation %>%  
  mutate(    # 标记显著差异基因（排除目标基因）    
    significant = p.value < significant_threshold & gene != target_gene,    # 标记前10个扰动最显著的基因用于标签    
    gene_label = ifelse(gene %in% head(arrange(differential_genes, desc(log_fold_change))$gene, 10), gene, NA),    # 计算-log10(p值)    
    neg_log_pval = -log10(p.value),    # 根据扰动程度分类    
    perturbation_magnitude = case_when(      
      log2(FC) > 4 & significant ~ "High",      
      log2(FC) > 3 & significant ~ "Medium",      
      significant ~ "Low",      
      TRUE ~ "Not significant"    )  )

ggplot(volcano_data,        
       aes(x = log2(FC), y = neg_log_pval)) +  
  geom_point(aes(color = perturbation_magnitude, size = neg_log_pval),              
             alpha = 0.7, shape = 16) +  # 设置颜色映射  
  scale_color_manual(values = c(    
    "High" = "#E74C3C",     
    "Medium" = "#F39C12",     
    "Low" = "#3498DB",    
    "Not significant" = "gray70")) +  # 添加显著性阈值线  
  geom_hline(yintercept = -log10(significant_threshold),              
             linetype = "dashed", color = "blue", alpha = 0.7) +  # 添加扰动程度阈值线  
  geom_vline(xintercept = 1,              
             linetype = "dashed", color = "green", alpha = 0.5) +  # 添加基因标签
  geom_text_repel(    
    data = subset(volcano_data, !is.na(gene_label)),    
    aes(label = gene_label),    
    size = 3,    
    max.overlaps = 20,    
    box.padding = 0.5,    
    segment.color = "gray50",    
    segment.alpha = 0.5  ) +  
  labs(    
    title = "Virtual Gene Perturbation Analysis",    
    subtitle = paste("KO gene:", target_gene),    
    x = "log2(Perturbation Magnitude)",     
    y = "-log10(p-value)",    
    caption = paste("Significance threshold: p <", significant_threshold),    
    color = "Perturbation\nMagnitude"  ) +  
  theme_bw() +  
  theme(    
    legend.position = "right",    
    axis.text = element_text(size = 11),    
    axis.title = element_text(size = 12, face = "bold"),    
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),    
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)  ) +  
  guides(size = "none")

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

df_name=bitr(differential_genes$gene, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb="org.Hs.eg.db")

KEGG <- enrichKEGG(gene = unique(df_name$ENTREZID),
                   organism = "hsa",
                   pvalueCutoff =1,
                   qvalueCutoff = 1)

dotplot(KEGG)

GO <- enrichGO(gene = unique(df_name$ENTREZID),
               OrgDb = org.Hs.eg.db,
               pvalueCutoff =1,
               ont="all",
               readable =T,
               qvalueCutoff = 1)

dotplot(GO,showCategory = 6)

cnetplot(KEGG, circular = TRUE, colorEdge = TRUE,showCategory = 4)
KEGG <- setReadable(KEGG, OrgDb = org.Mm.eg.db, keyType="ENTREZID")
cnetplot(GO, circular = TRUE, colorEdge = TRUE,showCategory = 4)

a <- perturbation_results$diffRegulation %>%  # 计算log2倍数变化  
  mutate(log_fold_change = log2(FC))

eg <- bitr(geneID = a$gene,
           fromType = 'SYMBOL',
           toType = 'ENTREZID',
           OrgDb = org.Hs.eg.db)
# 这四行代码就是将我们基因名转换为分析需要的entrez id
rownames(a) <- a$gene
eg$logFC <- a[match(eg$SYMBOL,rownames(a)),7] #这里需要看看allDEG的第二列是不是logFC
eg <- na.omit(eg[order(eg$logFC,decreasing = T),]) #eg根据logFC的值从大到小排序，GSEA算法要求的，然后去除空???

# 下面开始准备GSEA分析需要文???
genelist <- eg$logFC
names(genelist) <- eg$ENTREZID
GSEA <- gseKEGG(genelist,organism = 'hsa',pvalueCutoff = 1) #GSEA分析

gseaplot2(GSEA,geneSetID = 1:3)

library('GseaVis')
gseaNb(object = GSEA,
       geneSetID = 'hsa04650',
       addPval = T,subPlot = 2,
       pvalX = 0.65,pvalY = 0.75,
       pCol = 'black',
       pHjust = 0)
