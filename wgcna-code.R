# ================================
# STEP 0: Load libraries
# ================================
library(WGCNA)
library(readxl)

options(stringsAsFactors = FALSE)

# ================================
# LIST OF TISSUES
# ================================
tissues <- c("AD", "SK", "OO", "EN", "GN")

# ================================
# LOOP OVER TISSUES
# ================================
for (tissue in tissues) {
  
  cat("\n===========================\n")
  cat("Running for tissue:", tissue, "\n")
  cat("===========================\n")
  
  # ================================
  # STEP 1: Load data
  # ================================
  filePath <- paste0("data/", tissue, "_norm.xlsx")
  
  if (!file.exists(filePath)) {
    cat("❌ File not found:", filePath, "\n")
    next
  }
  
  data <- read_excel(filePath)
  
  # ================================
  # STEP 2: Keep required columns
  # ================================
  expr <- data[, c("gene_symbol", grep("C|P", colnames(data), value = TRUE))]
  
  if (ncol(expr) <= 1) {
    cat("❌ No valid sample columns for", tissue, "\n")
    next
  }
  
  # ================================
  # STEP 3: Remove duplicate genes
  # ================================
  expr <- expr[!duplicated(expr$gene_symbol), ]
  
  # ================================
  # STEP 4: Extract gene names
  # ================================
  geneNames <- expr$gene_symbol
  
  # ================================
  # STEP 5: Remove gene column
  # ================================
  expr$gene_symbol <- NULL
  
  # ================================
  # STEP 6: Convert to numeric
  # ================================
  expr <- as.data.frame(lapply(expr, as.numeric))
  
  # ================================
  # STEP 7: Log transform
  # ================================
  expr <- log2(expr + 1)
  
  # ================================
  # STEP 8: Convert to matrix
  # ================================
  expr <- as.matrix(expr)
  rownames(expr) <- geneNames
  
  # ================================
  # STEP 9: Transpose
  # ================================
  expr <- t(expr)
  
  cat("✔ Data dimensions:", dim(expr), "\n")
  
  # ================================
  # STEP 10: Filter bad genes/samples
  # ================================
  gsg <- goodSamplesGenes(expr, verbose = 3)
  
  if (!gsg$allOK) {
    expr <- expr[gsg$goodSamples, gsg$goodGenes]
  }
  
  if (ncol(expr) < 50) {
    cat("⚠ Too few genes after filtering for", tissue, "\n")
    next
  }
  
  # ================================
  # STEP 11: Choose soft threshold
  # ================================
  powers <- 1:20
  sft <- pickSoftThreshold(expr, powerVector = powers, verbose = 5)
  
  softPower <- sft$powerEstimate
  if (is.na(softPower)) softPower <- 6
  
  cat("✔ Soft power for", tissue, ":", softPower, "\n")
  
  # ================================
  # STEP 12: Build network
  # ================================
  net <- blockwiseModules(expr,
                          power = softPower,
                          TOMType = "unsigned",
                          minModuleSize = 30,
                          mergeCutHeight = 0.25,
                          numericLabels = TRUE,
                          verbose = 3)
  
  # ================================
  # STEP 13: Extract modules
  # ================================
  moduleColors <- labels2colors(net$colors)
  MEs <- net$MEs
  
  cat("✔ Modules found:\n")
  print(table(moduleColors))
  
  # ================================
  # STEP 14: Create trait
  # ================================
  samples <- rownames(expr)
  
  trait <- data.frame(
    PCOS = ifelse(grepl("^P", samples), 1, 0)
  )
  rownames(trait) <- samples
  
  # ================================
  # STEP 15: Correlation
  # ================================
  moduleTraitCor <- cor(MEs, trait$PCOS, use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples = nrow(expr))
  
  cat("✔ Module-trait correlation:\n")
  print(moduleTraitCor)
  
  # ================================
  # STEP 16: Save results
  # ================================
  dir.create("results", showWarnings = FALSE)
  dir.create(paste0("results/", tissue), showWarnings = FALSE)
  
  write.csv(moduleTraitCor,
            paste0("results/", tissue, "/module_trait_correlation.csv"),
            row.names = TRUE)
  
  write.csv(moduleTraitPvalue,
            paste0("results/", tissue, "/module_trait_pvalues.csv"),
            row.names = TRUE)
  
  # ================================
  # STEP 17: Save genes
  # ================================
  names(moduleColors) <- colnames(expr)
  
  for (mod in unique(moduleColors)) {
    
    genes <- names(moduleColors[moduleColors == mod])
    
    if (length(genes) > 0) {
      
      write.csv(data.frame(Gene = genes),
                paste0("results/", tissue, "/genes_", mod, ".csv"),
                row.names = FALSE)
      
      cat("✔ Saved", length(genes), "genes for", mod, "in", tissue, "\n")
    }
  }
  
  cat("✅ Completed:", tissue, "\n")
}