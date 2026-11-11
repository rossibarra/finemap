#!/usr/bin/env Rscript
# One-page 3x3 preliminary comparison, exactly three completed replicates per treatment.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
root <- args[1]; out <- args[2]
if(file.exists(out)) stop("Output directory must be new")
strengths <- c("weak","same","strong")
maps <- c("broad","hotspot50","hotspot95")
classes <- c("synonymous","intergenic","nonsynonymous")
colors <- c(synonymous="#0072B2",intergenic="#009E73",nonsynonymous="#D55E00")
conditions <- unlist(lapply(maps,function(m)paste(strengths,m,sep="_")))
data <- list(); selected <- list()
for(condition in conditions) {
  files <- sort(list.files(file.path(root,condition),pattern="^replicate_[0-9]+[.]tsv$",full.names=TRUE))
  stopifnot(length(files)==3)
  blocks <- lapply(files,function(f) {
    d <- read.delim(f)
    stopifnot(nrow(d)==1000,all(d$scenario==condition),length(unique(d$replicate))==1,
              file.exists(sub("[.]tsv$",".qc.json",f)))
    d
  })
  data[[condition]] <- do.call(rbind,blocks)
  selected[[condition]] <- data.frame(condition=condition,replicate=sort(unique(data[[condition]]$replicate)))
}
# Reuse the exact approved least-squares fitting function, without executing its CLI.
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- dirname(sub("^--file=","",script_arg))
for(expr in parse(file.path(script_dir,"plot_slim_final.R"))) {
  if(is.call(expr) && identical(expr[[1]],as.name("<-")) && identical(expr[[2]],as.name("fit_class"))) eval(expr)
}
stopifnot(exists("fit_class"))
models <- lapply(data,function(d) setNames(lapply(classes,function(c)fit_class(d,c)),classes))
xrange <- range(unlist(lapply(data,function(d)d$recombination_rate*1e8)))
yrange <- c(0,0.03)
draw <- function() {
  par(mfrow=c(3,3),mar=c(2.8,4.6,2.1,.7),oma=c(5,3,4,1),
      mgp=c(3.3,.6,0),las=1,cex=.85)
  column_titles <- c("3x weaker selection","Same selection","3x stronger selection")
  for(row in 1:3) for(col in 1:3) {
    condition <- paste(strengths[col],maps[row],sep="_")
    m <- models[[condition]]
    plot(NA,NA,log="x",xlim=xrange,ylim=yrange,yaxs="i",xlab="",ylab=if(col==1)expression(pi~"per class opportunity")else"",
         xaxt="n",bty="l",main=if(row==1)column_titles[col]else"")
    axis(1,at=10^(-2:3),labels=c("0.01","0.1","1","10","100","1000"))
    abline(h=axTicks(2),col="#EEEEEE",lwd=.6)
    for(category in c("intergenic","synonymous","nonsynonymous")) {
      d <- m[[category]]$data
      points(d$r,d$pi,pch=16,cex=.42,col=adjustcolor(colors[[category]],alpha.f=.10))
    }
    abline(h=.02,col="#444444",lwd=1.4,lty=3)
    for(category in classes) {
      grid <- m[[category]]$grid
      lines(grid$r,grid$pi,col=colors[[category]],lwd=1.9)
    }
    clipped <- vapply(m,function(z)sum(z$data$pi > 0.03),integer(1))
    legend("topleft",legend=paste0("Above 0.03 (S / I / N): ",paste(clipped,collapse=" / ")),bty="n",cex=.62)
    mtext(paste("runs",paste(selected[[condition]]$replicate,collapse=", ")),
          side=3,line=.15,adj=1,cex=.65,col="#555555")
  }
  mtext("Preliminary comparison: three completed replicates per treatment",side=3,outer=TRUE,line=2,cex=1.2)
  mtext("200 genes; 10-fold gene density / 100-fold broad recombination; h = 0.25; 10 kb windows",side=3,outer=TRUE,line=.65,cex=.9)
  mtext(c("Diffuse recombination","50% gene hotspots","95% gene hotspots"),
        side=2,outer=TRUE,at=c(5/6,.5,1/6),line=1.4,las=0,font=2,cex=.95)
  mtext("Recombination rate (cM/Mb)",side=1,outer=TRUE,line=.55,cex=.95)
  par(fig=c(0,1,0,1),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0),xpd=NA)
  plot.new()
  legend("bottom",inset=.012,horiz=TRUE,bty="n",cex=.82,
         col=c(colors,"#333333","#444444"),lwd=c(1.9,1.9,1.9,1.9,1.4),lty=c(1,1,1,1,3),
         legend=c("Synonymous","Intergenic","Nonsynonymous",
                  expression(hat(pi)(r)==hat(theta)[0]*e^{-hat(u)/r}),
                  expression(theta[0]==4*N*mu~"="~0.02)))
}
dir.create(out,recursive=TRUE)
prefix <- file.path(out,"factorial_three_replicates")
png(paste0(prefix,".png"),width=3000,height=2800,res=220,
    type=if(Sys.info()[["sysname"]]=="Darwin")"quartz"else"cairo")
draw();dev.off()
pdf(paste0(prefix,".pdf"),width=13.64,height=12.73,useDingbats=FALSE)
draw();dev.off()
fits <- do.call(rbind,lapply(conditions,function(c)do.call(rbind,lapply(classes,function(k)
  cbind(condition=c,models[[c]][[k]]$summary)))))
write.table(fits,paste0(prefix,"_fits.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,selected),paste0(prefix,"_replicates.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
saveRDS(list(models=models,selected=selected,session=sessionInfo()),paste0(prefix,"_models.rds"))
print(fits)
clipped_table <- do.call(rbind,lapply(conditions,function(c)do.call(rbind,lapply(classes,function(k)data.frame(condition=c,class=k,n_windows=nrow(models[[c]][[k]]$data),above_0.03=sum(models[[c]][[k]]$data$pi>0.03))))))
write.table(clipped_table,paste0(prefix,"_clipped.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(clipped_table)
