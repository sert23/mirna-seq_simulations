suppressPackageStartupMessages(library(ggplot2))
root <- '.'
manifest <- read.delim(file.path(root,'results','manifest.tsv'))
all <- vector('list',nrow(manifest))
for (i in seq_len(nrow(manifest))) {
 r <- manifest[i,]
 dir <- file.path(root,'results',r$tissue,sprintf('affected_%03d',r$n_affected),sprintf('up_%03d_down_%03d',r$n_up,r$n_down),sprintf('replicate_%02d',r$replicate),sprintf('share_%02d',r$share_pct))
 stopifnot(file.exists(file.path(dir,'COMPLETE')))
 t <- read.delim(file.path(dir,'truth.tsv'))
 changed <- t[t$true_status=='positive',]
 stopifnot(nrow(changed)==r$n_affected, all(changed$mean_baseline_probability>0),all(changed$mean_altered_probability>0))
 all[[i]] <- data.frame(tissue=r$tissue,K=r$n_affected,n_up=r$n_up,n_down=r$n_down,up_fraction=r$up_fraction,share=r$share_pct,repeat_id=r$replicate,miRNA=changed$miRNA,log2FC=log2(changed$mean_altered_probability/changed$mean_baseline_probability))
}
d <- do.call(rbind,all)
write.table(d,file.path(root,'model_log2fc_selected.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
# Share settings are matched by repeat; check that each feature's model effect agrees.
wide <- reshape(d,idvar=c('tissue','K','n_up','n_down','up_fraction','repeat_id','miRNA'),timevar='share',direction='wide')
difference <- max(abs(wide$log2FC.10-wide$log2FC.40),abs(wide$log2FC.10-wide$log2FC.70))
stopifnot(is.finite(difference),difference<1e-10)
d$imbalance <- factor(paste0(round(100*d$up_fraction),'% up'),levels=c('50% up','40% up','25% up','10% up','5% up'))
d$K <- factor(d$K,levels=c(20,60,100,150),labels=paste(c(20,60,100,150),'DE miRNAs'))
d$share <- factor(d$share,levels=c(10,40,70),labels=c('10% reads','40% reads','70% reads'))
# The three shares coincide to numerical precision. Plot them in separate rows to keep all visible.
for (tissue in c('liver','spleen')) {
 x <- d[d$tissue==tissue,]
 x$panel <- factor(paste(x$K,x$share,sep=' — '),levels=as.vector(t(outer(levels(d$K),levels(d$share),paste,sep=' — '))))
 labels <- unique(x[,c('panel','imbalance','n_up','n_down')])
 labels$label <- paste0(labels$n_up,' up / ',labels$n_down,' down')
 g <- ggplot(x,aes(log2FC)) + geom_histogram(binwidth=.1,boundary=0,fill='#287a91',colour='white',linewidth=.15) +
   geom_vline(xintercept=0,linetype=2,colour='grey40') + geom_text(data=labels,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.1,vjust=1.2,size=2.5) + facet_grid(panel~imbalance,scales='free_y') +
   theme_bw(base_size=9) + theme(strip.text=element_text(size=8),panel.grid.minor=element_blank()) +
   labs(title=paste('Model log2 fold changes —',tissue),subtitle='Selected DE miRNAs, mouse-averaged probabilities; five simulations pooled',x='log2(altered / unaltered probability)',y='Count across five simulations')
 g_full <- g + scale_x_continuous(breaks=seq(-1.5,1.5,.5)) + coord_cartesian(xlim=c(-1.6,1.6))
 g_limited <- g + scale_x_continuous(breaks=seq(-1,1,.25)) + coord_cartesian(xlim=c(-1,1)) +
   labs(subtitle='Selected DE miRNAs, mouse-averaged probabilities; five simulations pooled; values outside [-1, 1] are outside this view')
 ggsave(file.path(root,paste0('model_log2fc_histogram_',tissue,'_symmetric_full.png')),g_full,width=18,height=21,dpi=180,limitsize=FALSE)
 ggsave(file.path(root,paste0('model_log2fc_histogram_',tissue,'_symmetric_minus1_plus1.png')),g_limited,width=18,height=21,dpi=180,limitsize=FALSE)
}
cat('Rows:',nrow(d),'maximum share difference:',difference,'\n')
