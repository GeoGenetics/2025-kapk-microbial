#!/usr/bin/env Rscript
# Rscript validate.R [selection directory]
args <- commandArgs(TRUE)
if(length(args)) setwd(args[1])
tab <- function(n) read.delim(file.path("tables",paste0(n,".tsv")),check.names=FALSE)
fasta <- function(n) {
  lines <- readLines(file.path("sequences",paste0(n,".fa")))
  starts <- grepl("^>",lines)
  id <- sub("^>(\\S+).*","\\1",lines[starts])
  stopifnot(!anyDuplicated(id))
  seqs <- split(lines[!starts],cumsum(starts)[!starts])
  stopifnot(length(seqs)==length(id))
  setNames(vapply(seqs,paste0,collapse="",FUN.VALUE=character(1)),id)
}
x <- fasta("Uboth")
stopifnot(length(x)==20,all(nchar(x)==293676))
pair <- strsplit(x[c("original","long_unmerged")],"")
stopifnot(all(unlist(pair) %in% c("A","T","G","C")),sum(pair[[1]]!=pair[[2]])==318)
g <- tab("genomes")
for(k in 1:2) {
  b <- c("O","U")[k]
  seqs <- fasta(paste0(b,".callable"))
  stopifnot(g$bin[k]==c("bin_32","bin_93")[k],length(seqs)==g$contigs[k],
            sum(nchar(seqs))==g$length[k],sum(nchar(gsub("[^N]","",seqs)))==g$masked[k])
}
cat("Two polished genomes. 20 tips, 293676 columns, 318 focal differences.\n")
d <- tab("dating")
h <- tab("chains")
e <- tab("models-verified")
# Four starting configurations per model and mode, each with two external seeds.
runs <- read.delim("explorer/chains.tsv")
seeds <- as.integer(sub(".*-","",e$case))
i <- match(seeds,runs$seed)
stopifnot(nrow(runs)==64,!anyDuplicated(seeds),!anyDuplicated(runs$seed),
          !anyNA(i),all(table(runs$model,runs$mode)==8),all(table(e$xml_sha)==2))
for(j in split(seq_along(i),interaction(runs$model[i],runs$mode[i]))){
  stopifnot(length(unique(e$xml_sha[j]))==4,all(table(e$xml_sha[j])==2),
            length(unique(runs$p_younger[i[j]]))>1)
}
cat("64 distinct seeds matched to 32 pairs of identical starting XMLs.\n")
stopifnot(nrow(e)==64,!anyDuplicated(e$case),
          nrow(d)==8,all(table(d$model,d$mode)==1),all(h$chains==8),
          sum(h$chains)==64,all(h$max_Rhat<1.01),all(h$min_bulk_ESS>=400),
          all(h$min_tail_ESS>=400),all(d$low_gap<=0 & d$high_gap>=0),all(d$MCSE<.01))
ord <- read.delim("explorer/order.tsv")
ct <- read.delim("explorer/summary.tsv")
for(i in seq_len(nrow(d))){
 f <- d[i,]
 q <- subset(ord,model==f$model & mode==f$mode)
 st <- subset(ct,model==f$model & mode==f$mode)
 v <- st[match(c("O_age","U_age","O_minus_U_age"),st$variable),]
 stopifnot(nrow(q)==1,abs(q$probability-f$prob_younger)<1e-10,
           max(abs(v$median-c(f$bin32,f$bin93,f$age_gap)))<1e-10,
           max(abs(v$low-c(f$low32,f$low93,f$low_gap)))<1e-10,
           max(abs(v$high-c(f$high32,f$high93,f$high_gap)))<1e-10)
}
cat("All four prior and posterior clock summaries agree with the interactive export.\n")
a <- tab("position-summary")
key <- function(u) paste(u$library,u$stream_end)
first <- subset(a,band=="first")
inside <- subset(a,band=="interior")
stopifnot(nrow(first)==8,!anyDuplicated(key(first)),setequal(key(first),key(inside)),
          all(first$rate>inside$rate[match(key(first),key(inside))]),
          all(abs(first$rate-first$hits/first$opp)<1e-10))
z <- tab("DNA-links")
stopifnot(nrow(z)==8,all(table(z$library,z$pattern)==1),all(z$links_5==47),all(z$min_support>=5))
m <- subset(tab("matched-robustness"),omit=="all")
p <- subset(tab("callable"),subset=="all")
stopifnot(nrow(m)==1,m$pairs==34,m$lower==31,m$tied==1,m$low<0,m$high>0,
          nrow(p)==1,p$codons==69893,p$synonymous==157,p$replacements==64)
r <- subset(tab("RNA-habitat"),time=="all")
r <- r[match(c("WS","Tuss"),r$soil),]
stopifnot(all(r$n==6),all(r$libraries_positive==c(6,1)),all(r$marker_pairs==c(75,2)),
          all(r$sequenced_pairs==c(162766553,158769687)))
cat("Terminal profiles, linked marker support, matched coding results and modern RNA counts agree.\n")
