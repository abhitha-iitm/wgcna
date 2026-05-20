library(gprofiler2)
library(WGCNA)

options(timeout = 300)

tissues <- c("AD", "SK", "OO", "EN", "GN")

for (tissue in tissues) {
  
  cat("\n===========================\n")
  cat("Processing:", tissue, "\n")
  cat("===========================\n")
  
  path <- paste0("results/", tissue)
  
  if (!dir.exists(path)) {
    cat("Folder not found:", path, "\n")
    next
  }
  
  # ================================
  # STEP 1: CREATE MODULE SUMMARY
  # ================================
  
  cor_file <- paste0(path, "/module_trait_correlation.csv")
  
  if (file.exists(cor_file)) {
    
    moduleTraitCor <- read.csv(cor_file, row.names = 1)
    
    module_summary <- data.frame(
      Module = rownames(moduleTraitCor),
      Correlation = moduleTraitCor[,1]
    )
    
    moduleNames <- gsub("ME", "", module_summary$Module)
    
    module_summary$Color <- labels2colors(as.numeric(moduleNames))
    
    module_summary$Regulation <- ifelse(module_summary$Correlation > 0,
                                        "Up",
                                        "Down")
    
    write.csv(module_summary,
              paste0(path, "/module_summary.csv"),
              row.names = FALSE)
    
    cat("Saved module summary for", tissue, "\n")
    
  } else {
    cat("Correlation file not found for", tissue, "\n")
  }
  
  # ================================
  # STEP 2: ENRICHMENT ANALYSIS
  # ================================
  
  files <- list.files(path, pattern = "^genes_.*\\.csv$", full.names = TRUE)
  
  for (file in files) {
    
    mod <- sub("\\.csv$", "", basename(file))
    
    cat("Running:", mod, "\n")
    
    genes <- read.csv(file)$Gene
    genes <- unique(na.omit(genes))
    
    if (length(genes) < 5) {
      cat("Too few genes, skipping\n")
      next
    }
    
    gost_res <- tryCatch({
      gost(genes, organism = "hsapiens")
    }, error = function(e) {
      cat("Error in", mod, "\n")
      return(NULL)
    })
    
    if (is.null(gost_res)) next
    
    res <- gost_res$result
    
    if (is.null(res) || nrow(res) == 0) {
      cat("No enrichment for", mod, "\n")
      next
    }
    
    # Fix list columns
    res[] <- lapply(res, function(x) {
      if (is.list(x)) {
        sapply(x, paste, collapse = ";")
      } else {
        x
      }
    })
    
    # Save full results
    write.csv(res,
              paste0(path, "/", mod, "_gprofiler.csv"),
              row.names = FALSE)
    
    # Save TOP 5
    res <- res[order(res$p_value), ]
    
    top_terms <- res[1:min(5, nrow(res)),
                     c("term_name", "source", "p_value")]
    
    write.csv(top_terms,
              paste0(path, "/", mod, "_TOP_TERMS.csv"),
              row.names = FALSE)
    
    cat("Saved:", mod, "\n")
  }
}