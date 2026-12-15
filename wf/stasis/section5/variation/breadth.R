#!/usr/bin/env Rscript
# Rscript screen.R /path/to/Modern-ecology/audit.zip
zip <- commandArgs(TRUE)[1]
tab <- function(n) read.delim(paste0("inputs/",n,".tsv"),check.names=FALSE)
mark <- tab("markers-polished")
eco <- tab("ecology")
base <- subset(tab("base-audit"),type!="extra")
stopifnot(identical(base$main_pos,mark$Opos),all(base$polished_alt==mark[["119_50_short"]]))
ref <- readLines("inputs/local-candidates.fa")
ref <- ref[!startsWith(ref,">")]
stopifnot(identical(nchar(ref),c(337L,332L)))
pos <- list(mark$Opos-19116,mark$piecepos-324)
km <- function(k) {
  i <- pos[[k]]
  stopifnot(all(substring(ref[k],i,i)==mark[[3+k]]))
  w <- substring(ref[k],pmax(1,i-10),i+10)
  w[nchar(w)!=21 | grepl("[^ACGT]",w)] <- NA
  w
}
w <- cbind(A=km(1),B=km(2))
eligible <- which(complete.cases(w))
motifs <- as.vector(w[eligible,])
revcomp <- function(x) vapply(strsplit(chartr("ACGT","TGCA",x),""),function(y)paste(rev(y),collapse=""),"")
keys <- c(motifs,revcomp(motifs))
stopifnot(!anyDuplicated(keys))
dictionary <- data.frame(word=keys,marker=rep(eligible,4),path=rep(c("A","B"),each=length(eligible),times=2),strand=rep(c("+","-"),each=length(motifs)))
dictionary$tv <- base$type[dictionary$marker]=="transversion"
write.table(dictionary,"dictionary.tsv",sep="\t",row.names=FALSE,quote=FALSE)
cat("Shared callable markers",length(eligible),"including",sum(base$type[eligible]=="transversion"),"transversions\n")
scan <- function(run) {
  f <- unz(zip,paste0(run,"/hits.fq"),open="rb")
  l <- strsplit(rawToChar(readBin(f,"raw",n=5e6)),"\n",fixed=TRUE)[[1]]
  stopifnot(length(readBin(f,"raw",n=1))==0)
  close(f)
  stopifnot(length(l)%%4==0)
  rr <- l[seq(2,length(l),4)]
  qq <- l[seq(4,length(l),4)]
  names <- sub("/[12]$","",sub("^@","",l[seq(1,length(l),4)]))
  stopifnot(all(nchar(rr)==nchar(qq)))
  hits <- do.call(rbind,lapply(seq_along(rr),function(i) {
    if(nchar(rr[i])<21) return(NULL)
    x <- seq_len(nchar(rr[i])-20)
    j <- match(substring(rr[i],x,x+20),keys)
    ok <- !is.na(j) & (utf8ToInt(qq[i])[x+10]>=63)
    if(!any(ok)) return(NULL)
    h <- dictionary[j[ok],]
    h$spot <- names[i]
    h$end <- i
    h$offset <- ifelse(h$strand=="+",x[ok],nchar(rr[i])-x[ok]-19)
    h
  }))
  a <- data.frame()
  if(!is.null(hits)) {
    a <- do.call(rbind,lapply(split(hits,hits$spot),function(v){
      sep <- any(vapply(split(v,v$end),function(q)any(abs(outer(q$offset,q$offset,"-"))>=21 & outer(q$tv,q$tv,"|")),logical(1)))
      data.frame(spot=v$spot[1],path=if(length(unique(v$path))>1)"mixed" else v$path[1],
                 n=length(unique(v$marker)),tv=sum(unique(v$marker[v$tv])>0),separated=sep)
    }))
  }
  do.call(rbind,lapply(c("A","B","mixed"),function(k){
    z <- a[a$path==k & a$n>=2,,drop=FALSE]
    data.frame(run=run,path=k,two=nrow(z),with_tv=sum(z$tv>0),separated=sum(z$separated),
               median_markers=if(any(z$tv>0))median(z$n[z$tv>0]) else NA,
               low=if(any(z$tv>0))min(z$n[z$tv>0]) else NA,
               high=if(any(z$tv>0))max(z$n[z$tv>0]) else NA,
               sites=if(nrow(z))length(unique(hits$marker[hits$spot %in% z$spot[z$tv>0]])) else 0)
  }))
}
r <- do.call(rbind,lapply(c("Chersky",as.character(eco$run)),scan))
original <- read.delim("counts.tsv")
stopifnot(isTRUE(all.equal(original,r[,names(original)],check.attributes=FALSE)))
write.table(r,"marker-breadth.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(subset(r,two>0),row.names=FALSE)
