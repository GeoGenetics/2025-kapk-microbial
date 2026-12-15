read <- function(n) read.delim(paste0("inputs/",n,".tsv"),check.names=FALSE)
source("distances.R")
v <- read("differences")
o <- m[,"original"]; u <-m[,"long_unmerged"]
iv <- which(o!=u)
stopifnot(nrow(v)==318,identical(as.integer(iv),v$joint_column),all(o[iv]==v$aligned32),all(u[iv]==v$aligned93))
# Net mismatch contrasts only arise at positions where the two sediment calls differ.
vs <- do.call(rbind,lapply(setdiff(key,c("original","long_unmerged")),function(k){
 good <- m[,k]!="N"; ok <- good[iv]
 dx <- as.numeric(m[iv,k]!=u[iv])-as.numeric(m[iv,k]!=o[iv])
 dif <- function(q)sum(dx[ok & q])
 Z <- sum(m[good,k]!=u[good]);O <- sum(m[good,k]!=o[good])
 stopifnot(Z-O==dif(TRUE))
 leave <- vapply(unique(v$contig32),function(ct)dif(v$contig32!=ct),numeric(1))
 data.frame(tip=k,sites=sum(good),O=O,U=Z,contrast=Z-O,within=sum(o[good]!=u[good]),
    transversion=dif(v$transversion==1),without_72789=dif(v$contig32!="k141_72789"),
    tv_without_72789=dif(v$transversion==1 & v$contig32!="k141_72789"),
    multi_library=dif(v$U_libraries>1),drop_min=min(leave),drop_max=max(leave))
}))
write.table(vs,"modern.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(vs[,c(1,5,7:11)],row.names=FALSE)
print(rowSums(sapply(vs[,7:12],function(w)c(sum(w>0),sum(w==0),sum(w<0)))))
print(sapply(vs[,7:12],function(w)c(sum(w>0),sum(w==0),sum(w<0))))
print(table(v$U_libraries))
