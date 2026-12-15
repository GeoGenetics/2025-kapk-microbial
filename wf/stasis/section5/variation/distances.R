f <- readLines("inputs/Uboth.fa")
ix <- startsWith(f,">")
a <- split(f[!ix],cumsum(ix)[!ix])
m <- do.call(cbind,strsplit(vapply(a,paste0,collapse="",FUN.VALUE=character(1)),""))
colnames(m) <- substring(f[ix],2)
stopifnot(nrow(m)==293676, ncol(m)==20,all(m%in%c("A","T","C","G","N")))
m <- m[,!startsWith(colnames(m),"outgroup_")]
stopifnot(!any(m[,c("original","long_unmerged")]=="N"))
key <- colnames(m)
pairs <- combn(key,2,simplify=FALSE)
d <- do.call(rbind,lapply(pairs,function(z) {
  mask <- m[,z[1]]!="N" & m[,z[2]]!="N"
  x <- m[mask,z[1]]; y <- m[mask,z[2]]
  data.frame(a=z[1],b=z[2],sites=sum(mask),diff=sum(x!=y),perkb=1000*mean(x!=y),
             sed_diff=sum(m[mask,"original"]!=m[mask,"long_unmerged"]))
}))
write.table(d,"differences.tsv",sep="\t",quote=FALSE,row.names=FALSE)
mm <- subset(d,!a%in%c("original","long_unmerged") & !b%in%c("original","long_unmerged"))
print(c(among=nrow(mm),below=sum(mm$diff<mm$sed_diff),tied=sum(mm$diff==mm$sed_diff)))
print(summary(d$perkb));print(range(d$sites));print(head(d[order(d$perkb),],7))
for (who in c("original","long_unmerged")){
 a <- subset(d,a==who | b==who);a <- a[order(a$perkb),]
 print(a[1:4,]);print(a[18,])
}
