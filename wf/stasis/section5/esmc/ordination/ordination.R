suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(uwot))
options(stringsAsFactors=FALSE)
rd <- function(f) read.delim(f,check.names=FALSE,quote="",comment.char="")
wr <- function(x,f) write.table(x,f,sep="\t",quote=FALSE,row.names=FALSE,na="")
m <- rd("metadata.tsv")
m$matched <- as.logical(m$matched)
m <- m[order(m$protein,m$tip),]
h <- readLines("hashes.txt")
tr <- as.matrix(read.delim("patristic.tsv",row.names=1,check.names=FALSE))
stopifnot(nrow(m)>100,length(h)==36,nrow(tr)==19)
read_mat <- function(n){
 x <- as.matrix(read.table(paste0(n,".tsv"),header=FALSE,sep="\t"))
 rownames(x)<-h
 stopifnot(all(abs(rowSums(x*x)-1)<1e-8))
 x
}
# Preserve Euclidean distances exactly, including all nonzero PC axes.
axes <- function(x){
 x <- scale(x,scale=FALSE)
 a <- eigen(tcrossprod(x),symmetric=TRUE)
 ok <- a$values>max(a$values)*1e-10
 out <- sweep(a$vectors[,ok,drop=FALSE],2,sqrt(a$values[ok]),"*")
 stopifnot(max(abs(dist(x)-dist(out)))<1e-6)
 out
}
# Enumerate each distinct arrangement of labels once, starting with the observation.
arrangements <- function(label,blocks){
 n <- length(label);w <- matrix(seq_len(n),1,n)
 for (ix in split(seq_len(n),blocks)) {
  lab <- unique(label[ix])
  if(length(lab)<2) next
  stopifnot(length(lab)==2)
  a <- ix[label[ix]==lab[1]]; b <- setdiff(ix,a)
  pp <- combn(ix,length(a),simplify=FALSE)
  w <- do.call(rbind,lapply(pp,function(sub){
   z <- w
   z[,sub] <- w[,a,drop=FALSE]
   z[,setdiff(ix,sub)] <- w[,b,drop=FALSE]
   z
  }))
 }
 key <- apply(w,1,function(ix)paste(label[ix],collapse="/"))
 obs <- paste(label,collapse="/")
 stopifnot(!anyDuplicated(key),sum(key==obs)==1)
 w[key!=obs,,drop=FALSE]
}
score <- function(X,Y) {
 X <- scale(X,scale=FALSE);Y <- scale(Y,scale=FALSE)
 if(sum(X^2)<1e-22 || sum(Y^2)<1e-22) return(NA_real_)
 sum(svd(crossprod(X,Y),nu=0,nv=0)$d)/sqrt(sum(X^2)*sum(Y^2))
}
test <- function(x,d,method,name,which) {
 if(which=="Barrow incubation") {
  take <- d$site=="Barrow"
  lab <- d$context0[take];block <- rep("all",sum(take))
 } else {
  take <- rep(TRUE,nrow(d)); lab <- d$region;block <- d$context0
 }
 d <- d[take,]; x <- x[take,,drop=FALSE]
 w <- arrangements(lab,block)
 out <- data.frame(method=method,protein=name,test=which,n=nrow(x),profiles=nrow(unique(x)),arrangements=nrow(w)+1,r=NA,p=NA,tree_r=NA,partial_r=NA,partial_p=NA)
 if(nrow(unique(x))<2 || length(unique(lab))<2 || !nrow(w)) return(out)
 x <- axes(x)
 y <- axes(model.matrix(~factor(lab)-1))
 # The two configurations may have different dimensionalities.
 if(ncol(x)<ncol(y)) x <- cbind(x,matrix(0,nrow(x),ncol(y)-ncol(x)))
 f <- vegan::protest(x,y,permutations=w)
 out$r <- f$t0;out$p <- f$signif
 stopifnot(abs(out$r-score(x,y))<1e-7)
 # Descriptive sensitivity controlling the first two axes of shared tree distances.
 trsub <- tr[d$tip,d$tip]
 pc <- cmdscale(as.dist(sqrt(trsub)),k=2)
 q <- qr(cbind(1,pc))
 out$tree_r <- score(x,pc)
 xp <- qr.resid(q,x)
 stat <- function(i)score(xp,qr.resid(q,y[i,,drop=FALSE]))
 out$partial_r <- stat(seq_len(nrow(y)))
 null <- apply(w,1,stat)
 if(all(is.finite(c(null,out$partial_r))))out$partial_p <- (1+sum(null>=out$partial_r-1e-8))/(1+length(null))
 out
}
results <- list();loc <- list()
for(method in c('SAE','ESMC','binary')){
 z <- read_mat(method)
 M <- m[m$matched,]
 groups <- split(M,M$protein)
 common <- sort(Reduce(intersect,lapply(groups,function(t)t$tip)))
 stopifnot(length(common)==7)
 joint <- do.call(cbind,lapply(groups,function(t)z[t$hash[match(common,t$tip)],,drop=FALSE]))
 for(name in c(names(groups),"all nine")){
  if(name=="all nine"){
   d <- M[match(common,M$tip),]; x <- joint
  }else{
   d <- groups[[name]];x <- z[d$hash,,drop=FALSE]
  }
  for(what in c("region","Barrow incubation"))results[[length(results)+1]]<-test(x,d,method,name,what)
 }
 if(method=="SAE"){
  id <- m[match(h,m$hash),]
  ratios <- numeric()
  for(seed in c(17,29,101,271,503)) {
   set.seed(seed)
   u <- uwot::umap(axes(z),n_neighbors=6,min_dist=.25,metric='euclidean',n_threads=1,n_sgd_threads=1,init="random",verbose=FALSE)
   distu <- as.matrix(dist(u));diag(distu)<-Inf
   for(i in seq_along(h))loc[[length(loc)+1]]<-data.frame(seed=seed,hash=h[i],protein=id$protein[i],x=u[i,1],y=u[i,2],same_family=id$protein[i]==id$protein[which.min(distu[i,])])
  }
 }
}
out <- do.call(rbind,results)
out$q <- ave(out$p,out$method,FUN=function(p)p.adjust(p,"BH",n=sum(!is.na(p))))
wr(out,'procrustes.tsv')
u <- do.call(rbind,loc);wr(u,'umap.tsv')
print(aggregate(same_family~seed,data=u,FUN=sum))
print(out[out$method=='SAE',c('protein','test','n','profiles','arrangements','r','p','q','partial_p')],digits=3,row.names=FALSE)
print(aggregate(cbind(p,q)~method,out,min))
writeLines(capture.output(sessionInfo()),"R-session.txt")
