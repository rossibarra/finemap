#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
library(mgcv)
root <- args[1]; out <- args[2]
if(file.exists(out))stop('Output directory must be new')
conditions <- c('same_hotspot50','same_hotspot95')
colors <- c('#0072B2','#C54032')
all_data <- lapply(conditions,function(condition) {
 files <- sort(list.files(file.path(root,condition),pattern='_profile.tsv$',full.names=TRUE))
 stopifnot(length(files)>=3)
 d <- do.call(rbind,lapply(files,read.delim))
 stopifnot(nrow(d)==50*length(files),length(unique(d$replicate))==length(files),all(d$condition==condition),all(d$genes==200))
 d$distance_kb <- d$distance_bp/1000
 d
})
set.seed(20261109)
models <- lapply(all_data,function(d) {
 fit <- gam(pi_synonymous~s(distance_kb,bs='cr',k=10),data=d,method='REML')
 grid <- data.frame(distance_kb=seq(.05,4.95,length.out=250))
 pred <- as.numeric(predict(fit,grid))
 boot <- replicate(500,{
  ids <- sample(unique(d$replicate),length(unique(d$replicate)),replace=TRUE)
  bd <- do.call(rbind,lapply(ids,function(i)d[d$replicate==i,]))
  bf <- gam(pi_synonymous~s(distance_kb,bs='cr',k=10),data=bd,method='REML')
  as.numeric(predict(bf,grid))
 })
 grid$fit <- pred
 grid$lower <- apply(boot,1,quantile,probs=.025)
 grid$upper <- apply(boot,1,quantile,probs=.975)
 list(fit=fit,grid=grid,boot=boot,mean=aggregate(pi_synonymous~distance_kb,d,mean))
})
yrange <- range(.02,unlist(lapply(all_data,function(d)d$pi_synonymous)),unlist(lapply(models,function(m)c(m$grid$lower,m$grid$upper))))
pad <- diff(yrange)*.12
yrange <- yrange+c(-pad,pad)
draw <- function() {
 par(mfrow=c(1,2),mar=c(4.5,5,3,.8),oma=c(4,0,3,0),mgp=c(2.8,.7,0),las=1)
 for(i in 1:2) {
  d <- all_data[[i]]; m <- models[[i]]; g <- m$grid
  plot(NA,xlim=c(0,5),ylim=yrange,xlab="Distance from gene 5' end (kb)",ylab=if(i==1)expression(pi[syn])else'',bty='l',main=c('50% gene hotspots (5 replicates)','95% gene hotspots (3 replicates)')[i])
  abline(h=axTicks(2),col='#EEEEEE',lwd=.7)
  polygon(c(g$distance_kb,rev(g$distance_kb)),c(g$lower,rev(g$upper)),col=adjustcolor(colors[i],alpha.f=.2),border=NA)
  points(d$distance_kb,d$pi_synonymous,pch=16,cex=.65,col=adjustcolor(colors[i],alpha.f=.22))
  points(m$mean$distance_kb,m$mean$pi_synonymous,pch=16,cex=.55,col='#333333')
  lines(g$distance_kb,g$fit,col=colors[i],lwd=2.5)
  abline(h=.02,lty=3,col='#666666')
  legend('topright',legend=expression(theta[0]==0.02),lty=3,col='#666666',bty='n',cex=.85)
 }
 mtext('Synonymous diversity along genes: moderate selection',side=3,outer=TRUE,line=1.2,cex=1.2)
 mtext('200 genes per replicate; 100 bp bins; mean s = -0.01; h = 0.25',side=1,outer=TRUE,line=1.7,cex=.9)
 mtext('Faint points: replicate means. Black points: pooled means. Curves: GAM; bands: 95% replicate-bootstrap intervals.',side=1,outer=TRUE,line=3,cex=.78)
}
dir.create(out,recursive=TRUE)
prefix <- file.path(out,'synonymous_diversity_gene_start_gam')
png(paste0(prefix,'.png'),width=2800,height=1450,res=220,type='quartz');draw();dev.off()
pdf(paste0(prefix,'.pdf'),width=12.73,height=6.59,useDingbats=FALSE);draw();dev.off()
write.table(do.call(rbind,lapply(seq_along(conditions),function(i)cbind(condition=conditions[i],models[[i]]$grid))),paste0(prefix,'_curves.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(models=models,data=all_data,conditions=conditions,bootstrap_replicates=500,session=sessionInfo()),paste0(prefix,'_models.rds'))
for(i in 1:2){cat('\n',conditions[i],'\n');print(summary(models[[i]]$fit))}
