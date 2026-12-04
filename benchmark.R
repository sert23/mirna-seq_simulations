#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(limma)})
root <- '.'
source_file <- 'benchmark_10_replicates_by_imbalance.R'
needed <- c('method_order','rpm','make_result','run_methods')
for (e in parse(source_file)) if (is.call(e) && identical(e[[1]],as.name('<-')) && is.symbol(e[[2]]) && as.character(e[[2]]) %in% needed) eval(e)
manifest <- read.delim(file.path(root,'results','manifest.tsv'))
worker <- as.integer(Sys.getenv('DE_WORKER','1')); workers <- as.integer(Sys.getenv('DE_WORKERS','1'))
test_mode <- identical(Sys.getenv('DE_TEST'),'1')
stopifnot(worker>=1,worker<=workers)
pairs <- t(combn(c(0L,20L,40L,60L,80L,100L),2)); pairs <- data.frame(low=pairs[,1],high=pairs[,2]); pairs <- pairs[order(-(pairs$high-pairs$low),pairs$low),]
if (test_mode) pairs <- pairs[1,,drop=FALSE]
for (i in seq_len(nrow(manifest))) {
 if ((i-1L) %% workers != worker-1L) next
 if (test_mode && i != worker) next
 row <- manifest[i,]
 folder <- file.path(root,'results',row$tissue,sprintf('affected_%03d',row$n_affected),sprintf('up_%03d_down_%03d',row$n_up,row$n_down),sprintf('replicate_%02d',row$replicate),sprintf('share_%02d',row$share_pct))
 stopifnot(file.exists(file.path(folder,'COMPLETE')))
 dest_root <- if (test_mode) file.path(root,'test_DE') else file.path(root,'DE_results')
 output <- file.path(dest_root,row$tissue,sprintf('affected_%03d',row$n_affected),sprintf('up_%03d_down_%03d',row$n_up,row$n_down),sprintf('replicate_%02d',row$replicate),sprintf('share_%02d',row$share_pct))
 dir.create(output,recursive=TRUE,showWarnings=FALSE)
 x <- read.delim(file.path(folder,'simulated_counts.tsv'),check.names=FALSE); counts <- as.matrix(x[,-1]); rownames(counts) <- x[[1]]
 meta <- read.delim(file.path(folder,'simulated_metadata.tsv'),check.names=FALSE)
 truth <- read.delim(file.path(folder,'truth.tsv'),check.names=FALSE)
 stopifnot(identical(rownames(counts),truth$miRNA), identical(colnames(counts),meta$sample))
 eligible <- truth$eligible_over_100_RPM; positive <- truth$true_status=='positive'
 for (j in seq_len(nrow(pairs))) {
  pair <- pairs[j,]; label <- paste0(pair$low,'A_vs_',pair$high,'A'); dest <- file.path(output,label)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  if (file.exists(file.path(dest,'COMPLETE'))) next
  keep <- meta$altered_pct %in% c(pair$low,pair$high)
  group <- factor(paste0(meta$altered_pct[keep],'A'),levels=paste0(c(pair$low,pair$high),'A'))
  results <- run_methods(counts[,meta$sample[keep],drop=FALSE],group,label)
  low <- (1-pair$low/100)*truth$mean_baseline_probability+pair$low/100*truth$mean_altered_probability
  high <- (1-pair$high/100)*truth$mean_baseline_probability+pair$high/100*truth$mean_altered_probability
  expected_sign <- sign(high-low); auc_rows <- list()
  for (method in method_order) {
   z <- results[[method]]
   write.table(z,file.path(dest,paste0(method,'_all_features.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
   ix <- match(truth$miRNA[eligible],z$miRNA); stopifnot(!anyNA(ix))
   z <- z[ix,,drop=FALSE]; pos <- positive[eligible]; sig <- expected_sign[eligible]
   correct <- pos & is.finite(z$log2FC) & sign(z$log2FC)==sig
   pv <- pmin(pmax(replace(z$pval,!is.finite(z$pval),1),0),1); thresholds <- sort(unique(pv))
   if (sum(pos)==0 || sum(!pos)==0) value <- NA_real_ else {
    fpr <- c(0,vapply(thresholds,function(v) sum(!pos & pv<=v)/sum(!pos),numeric(1)))
    tpr <- c(0,vapply(thresholds,function(v) sum(correct & pv<=v)/sum(pos),numeric(1)))
    value <- sum(diff(fpr)*(head(tpr,-1)+tail(tpr,-1))/2)
   }
   z$true_status <- ifelse(pos,'positive','null'); z$expected_direction <- sig; z$direction_correct <- correct
   write.table(z,file.path(dest,paste0(method,'_eligible.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
   called <- !is.na(z$padj) & z$padj <= .05
   n_calls <- sum(called); n_correct <- sum(called & correct); n_wrong <- sum(called & pos & !correct); n_false <- sum(called & !pos)
   expected_fc <- log2(high/low)[eligible]
   auc_rows[[method]] <- data.frame(n_calls=n_calls,n_correct=n_correct,n_wrong=n_wrong,n_false=n_false,recall=if(sum(pos)>0)n_correct/sum(pos) else NA_real_,precision=if(n_calls>0)n_correct/n_calls else NA_real_,false_positive_rate=if(sum(!pos)>0)n_false/sum(!pos) else NA_real_,median_abs_up=median(abs(expected_fc[pos & sig>0]),na.rm=TRUE),median_abs_down=median(abs(expected_fc[pos & sig<0]),na.rm=TRUE),tissue=row$tissue,n_affected=row$n_affected,n_up=row$n_up,n_down=row$n_down,replicate=row$replicate,share_pct=row$share_pct,comparison=label,Method=method,AUC=value,n_positive=sum(pos),n_null=sum(!pos))
  }
  write.table(do.call(rbind,auc_rows),file.path(dest,'AUC.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  writeLines('complete',file.path(dest,'COMPLETE'))
  message('Completed dataset ',i,'/',nrow(manifest),' ',label)
 }
}
message('Worker ',worker,' complete')
