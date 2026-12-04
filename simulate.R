#!/usr/bin/env Rscript
project <- Sys.getenv('MIRNA_PROJECT', unset='.')
old <- 'simulate_10_replicates_direction_balance.R'
for (e in parse(old)) if (is.call(e) && identical(e[[1]],as.name('<-')) && is.symbol(e[[2]]) && as.character(e[[2]]) %in% c('estimate_kappa','draw_dm_probability')) eval(e)
out <- Sys.getenv('SIM_OUTPUT', './results')
test_mode <- identical(Sys.getenv('SIM_TEST'), '1')
counts_file <- file.path(project,'input_data','mature_sense_minExpr0_RCadj.mat')
input <- read.delim(counts_file,check.names=FALSE)
all_counts <- as.matrix(input[,-1]); storage.mode(all_counts) <- 'integer'; rownames(all_counts) <- input[[1]]
colnames(all_counts) <- sub('_R1|grp1','',colnames(all_counts),fixed=TRUE)
manifest <- expand.grid(tissue=c('liver','spleen'), n_affected=c(20L,60L,100L,150L), up_fraction=c(.5,.4,.25,.1,.05), replicate=1:5, share_pct=c(10L,40L,70L), stringsAsFactors=FALSE)
manifest$n_up <- floor(manifest$n_affected * manifest$up_fraction + .5)
manifest$n_down <- manifest$n_affected-manifest$n_up
manifest <- manifest[order(manifest$tissue,manifest$n_affected,manifest$up_fraction,manifest$replicate,manifest$share_pct),]
manifest$id <- seq_len(nrow(manifest))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261204L)
effect_keys <- unique(manifest[,c('tissue','n_affected','up_fraction','replicate')])
effect_keys$key <- do.call(paste,c(effect_keys,sep='_'))
manifest$key <- do.call(paste,c(manifest[,c('tissue','n_affected','up_fraction','replicate')],sep='_'))
streams <- vector('list',nrow(effect_keys)+nrow(manifest)); streams[[1]] <- .Random.seed
for (z in 2:length(streams)) streams[[z]] <- parallel::nextRNGStream(streams[[z-1]])
manifest$effect_stream <- match(manifest$key,effect_keys$key)
manifest$sample_stream <- nrow(effect_keys)+seq_len(nrow(manifest))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(streams,file.path(out,'rng_streams.rds'))
write.table(manifest,file.path(out,'manifest.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
if (test_mode) manifest <- manifest[manifest$n_affected==150 & manifest$up_fraction==.05 & manifest$replicate==1 & manifest$share_pct %in% c(10,70),,drop=FALSE]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i,]; tissue <- row$tissue; k <- row$n_affected; n_up <- row$n_up; n_down <- row$n_down
  folder <- file.path(out,tissue,sprintf('affected_%03d',k),sprintf('up_%03d_down_%03d',n_up,n_down),sprintf('replicate_%02d',row$replicate),sprintf('share_%02d',row$share_pct))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  if (file.exists(file.path(folder,'COMPLETE'))) next
  .Random.seed <- streams[[row$effect_stream]]
  mice <- paste0(1:5,if(tissue=='liver') 'L' else 'S')
  observed <- all_counts[,mice,drop=FALSE]; base <- sweep(observed,2,colSums(observed),'/')
  meanp <- rowMeans(base); ranked <- order(-meanp,rownames(base)); selected <- ranked[seq_len(k)]
  original_share <- colSums(base[selected,,drop=FALSE])
  base[selected,] <- sweep(base[selected,,drop=FALSE],2,original_share,'/')*row$share_pct/100
  base[-selected,] <- sweep(base[-selected,,drop=FALSE],2,1-original_share,'/')*(1-row$share_pct/100)
  up <- seq_len(n_up); down <- (n_up+1L):k
  stopifnot(all(base[selected,,drop=FALSE]>0))
  kappa <- estimate_kappa(observed)$kappa
  effects <- -sample(seq(.5,1,length.out=20),n_down,replace=TRUE); weights <- runif(n_up,.8,1.2)
  altered <- base; applied <- matrix(0,k,5,dimnames=list(rownames(base)[selected],mice))
  for (j in seq_along(mice)) {
    p <- base[selected,j]; released <- sum(p[down]*(1-2^effects))
    applied[down,j] <- effects; applied[up,j] <- log2(1+released*weights/sum(p[up]*weights))
    altered[selected,j] <- p*2^applied[,j]
  }
  stopifnot(all(abs(colSums(altered)-1)<1e-10),all(abs(colSums(altered[selected,,drop=FALSE])-colSums(base[selected,,drop=FALSE]))<1e-10),all(applied[up,,drop=FALSE]>0),all(applied[down,,drop=FALSE]<0),identical(altered[-selected,,drop=FALSE],base[-selected,,drop=FALSE]))
  members <- data.frame(rank=seq_len(k),miRNA=rownames(base)[selected],mean_baseline_RPM=meanp[selected]*1e6,direction=c(rep('up',n_up),rep('down',n_down)),applied,check.names=FALSE)
  write.table(members,file.path(folder,'membership_and_effects.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  .Random.seed <- streams[[row$sample_stream]]
  write.table(data.frame(miRNA=rownames(base),base,check.names=FALSE),file.path(folder,'q0.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  write.table(data.frame(miRNA=rownames(altered),altered,check.names=FALSE),file.path(folder,'q1.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  yy <- list(); meta <- list(); z <- 0L
  for (pct in c(0L,20L,40L,60L,80L,100L)) for (j in seq_along(mice)) {
    p0 <- draw_dm_probability(base[,j],kappa); p1 <- draw_dm_probability(altered[,j],kappa)
    p <- (1-pct/100)*p0+pct/100*p1; z <- z+1L; nm <- paste0('A',pct,'_',mice[j])
    yy[[z]] <- as.vector(rmultinom(1,size=sum(observed[,j]),prob=p)); names(yy)[z] <- nm
    meta[[z]] <- data.frame(sample=nm,altered_pct=pct,source_mouse=mice[j])
  }
  counts <- do.call(cbind,yy); rownames(counts) <- rownames(base); metadata <- do.call(rbind,meta)
  stopifnot(ncol(counts)==30L,all(colSums(counts)==rep(colSums(observed),6)))
  mean_rpm <- rowMeans(sweep(counts,2,colSums(counts),'/')*1e6)
  truth <- data.frame(miRNA=rownames(base),true_status=ifelse(seq_len(nrow(base)) %in% selected,'positive','null'),mean_RPM_all_30=mean_rpm,eligible_over_100_RPM=mean_rpm>100,mean_baseline_probability=rowMeans(base),mean_altered_probability=rowMeans(altered))
  write.table(data.frame(miRNA=rownames(counts),counts,check.names=FALSE),file.path(folder,'simulated_counts.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  write.table(metadata,file.path(folder,'simulated_metadata.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  write.table(truth,file.path(folder,'truth.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  row$original_read_share_pct <- sum(meanp[selected])*100; row$actual_up_fraction <- n_up/k; row$original_share_by_mouse <- paste(signif(original_share*100,8),collapse=','); row$read_share_pct <- row$share_pct; row$kappa <- kappa
  write.table(row,file.path(folder,'summary.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  writeLines('complete',file.path(folder,'COMPLETE'))
  message('Completed ',i,'/',nrow(manifest),' ',folder)
}
message('Run complete')
