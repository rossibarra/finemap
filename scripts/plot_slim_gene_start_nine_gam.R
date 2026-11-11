#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
library(mgcv)
root <- args[1]; out <- args[2]
if(file.exists(out))stop('Output directory must be new')
strengths <- c('weak','same','strong'); maps <- c('broad','hotspot50','hotspot95')
conditions <- unlist(lapply(maps,function(m)paste(strengths,m,sep='_')))
all_data <- setNames(lapply(conditions,function(condition) {
 files <- sort(list.files(file.path(root,condition),pattern='_profile.tsv$',full.names=TRUE))
 stopifnot(length(files)==6)
 d <- do.call(rbind,lapply(files,read.delim))
 stopifnot(nrow(d)==300,length(unique(d$replicate))==6,all(d$condition==condition),all(d$genes==200))
 d$distance_kb <- d$distance_bp/1000
 d
}),conditions)
set.seed(20261110)
models <- lapply(all_data,function(d) {
 fit <- gam(pi_synonymous~s(distance_kb,bs='cr',k=10),data=d,method='REML')
 grid <- data.frame(distance_kb=seq(.05,4.95,length.out=250))
 grid$fit <- as.numeric(predict(fit,grid))
 boot <- replicate(500,{
  ids <- sample(unique(d$replicate),6,replace=TRUE)
  bd <- do.call(rbind,lapply(ids,function(i)d[d$replicate==i,]))
  bf <- gam(pi_synonymous~s(distance_kb,bs='cr',k=10),data=bd,method='REML')
  as.numeric(predict(bf,grid))
 })
 grid$lower <- apply(boot,1,quantile,probs=.025)
 grid$upper <- apply(boot,1,quantile,probs=.975)
 list(fit=fit,grid=grid,boot=boot,mean=aggregate(pi_synonymous~distance_kb,d,mean))
})
yrange <- range(.02,unlist(lapply(all_data,function(d)d$pi_synonymous)),unlist(lapply(models,function(m)c(m$grid$lower,m$grid$upper))))
yrange <- yrange+c(-1,1)*diff(yrange)*.08
color <- '#0072B2'
draw <- function() {
 par(mfrow=c(3,3),mar=c(3,4.6,2.3,.7),oma=c(5,3,4,1),mgp=c(3.1,.65,0),las=1,cex=.85)
 for(row in 1:3)for(col in 1:3){
  condition <- paste(strengths[col],maps[row],sep='_')
  d <- all_data[[condition]]; m <- models[[condition]]; g <- m$grid
  plot(NA,xlim=c(0,5),ylim=yrange,xlab='',ylab=if(col==1)expression(pi[syn])else'',bty='l',main=if(row==1)c('3x weaker selection','Original selection','3x stronger selection')[col]else'')
  abline(h=axTicks(2),col='#EEEEEE',lwd=.6)
  polygon(c(g$distance_kb,rev(g$distance_kb)),c(g$lower,rev(g$upper)),col=adjustcolor(color,alpha.f=.2),border=NA)
  points(d$distance_kb,d$pi_synonymous,pch=16,cex=.55,col=adjustcolor(color,alpha.f=.2))
  points(m$mean$distance_kb,m$mean$pi_synonymous,pch=16,cex=.45,col='#333333')
  lines(g$distance_kb,g$fit,col=color,lwd=2.2)
  abline(h=.02,lty=3,col='#666666',lwd=1.2)
  mtext(paste('runs',paste(sort(unique(d$replicate)),collapse=', ')),side=3,line=.15,adj=1,cex=.62,col='#555555')
 }
 mtext('Synonymous diversity along genes: six replicates per scenario',side=3,outer=TRUE,line=2,cex=1.2)
 mtext('200 genes per replicate; 100 bp bins; identical gene positions; h = 0.25',side=3,outer=TRUE,line=.65,cex=.9)
 mtext(c('Diffuse recombination','50% gene hotspots','95% gene hotspots'),side=2,outer=TRUE,at=c(5/6,.5,1/6),line=1.4,las=0,font=2,cex=.95)
 mtext("Distance from gene 5' end (kb)",side=1,outer=TRUE,line=.3,cex=.95)
 mtext('Faint points: replicate means. Black points: pooled means. Blue curves: GAM; bands: 95% replicate-bootstrap intervals.',side=1,outer=TRUE,line=1.8,cex=.78)
 mtext(expression('Dotted line: '~theta[0]==4*N*mu==0.02),side=1,outer=TRUE,line=3.1,cex=.85)
}
dir.create(out,recursive=TRUE)
prefix <- file.path(out,'synonymous_gene_start_nine_scenarios_gam')
png(paste0(prefix,'.png'),width=3000,height=2800,res=220,type='quartz');draw();dev.off()
pdf(paste0(prefix,'.pdf'),width=13.64,height=12.73,useDingbats=FALSE);draw();dev.off()
write.table(do.call(rbind,lapply(conditions,function(c)cbind(condition=c,models[[c]]$grid))),paste0(prefix,'_curves.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,lapply(conditions,function(c)data.frame(condition=c,replicate=sort(unique(all_data[[c]]$replicate))))),paste0(prefix,'_replicates.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(models=models,data=all_data,conditions=conditions,bootstrap_replicates=500,session=sessionInfo()),paste0(prefix,'_models.rds'))
cat('Saved 9-panel GAM figure with six replicates per scenario.\n')
