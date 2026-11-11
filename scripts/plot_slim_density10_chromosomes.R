#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
root <- args[1]; prefix <- args[2]
strengths <- c('weak','same','strong')
maps <- c('broad','hotspot50','hotspot95')
draw <- function() {
 par(mfrow=c(3,3),mar=c(3,4.5,2.5,.7),oma=c(4.5,3,4,1),mgp=c(2.8,.65,0),las=1,cex=.85)
 for(row in 1:3) for(col in 1:3) {
  folder <- file.path(root,paste(strengths[col],maps[row],sep='_'))
  g <- read.table(file.path(folder,'genes.bed'))
  r <- read.table(file.path(folder,'recombination.bed'))
  stopifnot(nrow(g)==200,all(r$V3>0))
  plot(NA,xlim=c(0,10),ylim=c(-2.2,4.6),xaxs='i',yaxs='i',axes=FALSE,xlab='',ylab='',
       main=if(row==1)c('3x weaker selection','Same selection','3x stronger selection')[col]else'')
  abline(v=0:10,col='#EEEEEE',lwd=.7)
  segments(0,-1,0,4.4,col='#555555')
  axis(2,at=-1:4,labels=c('0.1','1','10','100','1,000','10,000'))
  if(col==1)mtext('Local recombination (cM/Mb; log scale)',side=2,line=3.1,las=0,cex=.8)
  x <- as.vector(rbind(r$V1,r$V2))/1e6
  y <- rep(log10(r$V3*1e8),each=2)
  lines(x,y,col='#B44B40',lwd=.9)
  rect(0,-1.75,10,-1.5,col='#E1E5E8',border='#9BA4AC',lwd=.6)
  rect(g$V1/1e6,-1.83,g$V2/1e6,-1.42,col='#253F58',border='#253F58',lwd=.6)
  axis(1,at=seq(0,10,2),pos=-1.95,labels=seq(0,10,2),lwd=.7)
 }
 mtext('Chromosome architecture and local recombination',side=3,outer=TRUE,line=2,cex=1.25)
 mtext('Actual simulation maps; 200 genes of 5 kb; gene positions and maps shared across selection strengths',side=3,outer=TRUE,line=.65,cex=.87)
 mtext(c('Diffuse recombination','50% gene hotspots','95% gene hotspots'),side=2,outer=TRUE,at=c(5/6,.5,1/6),line=1.4,las=0,font=2,cex=.95)
 mtext('Chromosome position (Mb)',side=1,outer=TRUE,line=.3,cex=.95)
 mtext('Genes per Mb: 40, 30, 18, 8, 4, 4, 8, 18, 30, 40. Hotspots: 500 bp immediately upstream of genes.',side=1,outer=TRUE,line=1.65,cex=.8)
 mtext('Red: local recombination rate (not 10 kb averages). Blue marks: genes; thin features enhanced for visibility.',side=1,outer=TRUE,line=2.8,cex=.8)
}
pdf(paste0(prefix,'.pdf'),width=13.64,height=12.73,useDingbats=FALSE)
draw();dev.off()
png(paste0(prefix,'.png'),width=3000,height=2800,res=220,type='quartz')
draw();dev.off()
