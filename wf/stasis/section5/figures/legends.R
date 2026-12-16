#!/usr/bin/env Rscript
# Print figure legends as a separate document. Figure PDFs contain only the plots.
xx <- readLines("Legends.md")
blocks <- split(xx,cumsum(startsWith(xx,"## ")))
blocks <- blocks[names(blocks)!="0"]
stopifnot(length(blocks)==12)
cairo_pdf("Legends.pdf",width=183/25.4,height=231/25.4,onefile=TRUE,pointsize=10,family="sans")
par(mar=rep(0,4),xaxs="i",yaxs="i")
page <- 0
newPage <- function(){
 plot.new();plot.window(c(0,183),c(231,0))
 page <<- page+1
 text(7,6,"Kap København     /     Figure legends",cex=.8,adj=0,col="#535957")
 text(176,6,page,cex=.8,adj=1)
 segments(7,9,176,9,col="#929A99",lwd=.55)
}
newPage(); y <- 17
flow <- function(line,cex,font){
 words <- strsplit(line," ",fixed=TRUE)[[1]]
 ans <- character(); s <- ""
 for(w in words){
   candidate <- trimws(paste(s,w))
   if(strwidth(candidate,cex=cex,font=font)>168){ans <- c(ans,s);s <- w} else s <- candidate
 }
 c(ans,s)
}
for(i in seq_along(blocks)){
 b <- blocks[[i]]
 if(i%in%c(3,6,9,12)){newPage(); y <- 17}
 head <- flow(sub("^## ","",b[1]),1.01,2)
 pp <- lapply(b[-1][nzchar(b[-1])],function(p)flow(gsub("**","",p,fixed=TRUE),.88,1))
 h <- 5.15*length(head)+1.4+sum(lengths(pp))*4.08+length(pp)*2

 stopifnot(y+h<226)
 for(s in head){text(7,y,s,font=2,adj=0,cex=1.01);y <- y+5.15}
 y <- y+1.4
 for(p in pp){
   for(s in p){text(7,y,s,cex=.88,adj=0,col="#262928");y <- y+4.08}
   y <- y+2
 }
 y <- y+5.5
}
invisible(dev.off())
