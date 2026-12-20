dest=getwd()
ab=new.env()
for(f in c("A.R","B.R","C.R","accessible.R"))sys.source(f,envir=ab)
source("common.R")
tag=function(x,y,t)Tt(x,y,t,"black",0,2,2)
glyph=function(x,y,t,col=ink,a=.5,s=.94,b=1,...)Tt(x,y,t,col,a,s,b,...)
border='#CDCEC7';red='#B93722'
w=ab$rdA("ordered-windows.tsv")
g=ab$rdA("ordered-genes.tsv")
ids=ab$rdA("proof-identities.tsv")
prot=ab$rdA("proteins.tsv")
t=ab$tax[1:19,]
tips=ab$tax$tip[1:19]
ord=strsplit('EDCBAFGH','')[[1]]
adj=ab$rdA("mtr-edges.tsv")
adj=adj[adj$tip%in%tips,]
syn=prot$syn_only[match(paste0("Mtr",ord),prot$symbol)]
stopifnot(identical(ids$tip,tips),nrow(ids)==19,abs(mean(ids$NUCmer_identity)-99.170197)<1e-5,
          sum(w$len)==1807306,sum(syn)==120,!anyNA(syn))
source("design.R")
source("paths.R")
source("root.R")
whole()
body(ab$panelA)=parse(text=gsub('Conditional time (Ma)','Time before present (Ma)',deparse(body(ab$panelA),width.cutoff=500),fixed=TRUE))[[1]]
variant='tree'
stopifnot(variant%in%c('cluster','tree'))
if(variant=='tree'){
 score=read.delim(file.path(dest,'Order-comparison.tsv'))
 target=c(strsplit(score$from_inside[score$order=='tree_rotations'],',',fixed=TRUE)[[1]],'bin_93','bin_32')
 perm=match(target,ab$tax$tip)
 stopifnot(identical(sort(perm),1:21),identical(perm[20:21],20:21))
 # Reorder only the plotting coordinates. Children, node ages, site assignments and model are immutable.
 ab$perm=perm
 ab$destPath=dest
 evalq({
   orig=tax
   tax=orig[perm,]
   tax$y=orig$y
   rowB=rowB[perm];labsC=tax$tip
   ids=ids[perm]
   nodesA$Y[ids]=tax$y
   tipsBelow=vector('list',nrow(nodesA))
   for(k in seq_along(ids)) tipsBelow[[ids[k]]]=k
   for(j in which(nodesA$left>0)){
     children=c(nodesA$left[j],nodesA$right[j])
     nodesA$Y[j]=mean(nodesA$Y[children])
     tipsBelow[[j]]=sort(unlist(tipsBelow[children]))
     stopifnot(all(diff(tipsBelow[[j]])==1))
   }
   stopifnot(identical(tax$tree,nodesA$label[ids]),all(tax$tip==rownames(matC)[perm]),all(vapply(seq_along(rowB),function(j)tax$genome[j]%in%keyB[[rowB[j]]],logical(1))))
   write.table(tax,file.path(destPath,'Tree-order.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
   write.table(nodesA,file.path(destPath,'Tree-drawing.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
   write.table(data.frame(MAG=labsC,matC[labsC,labsC],check.names=FALSE),file.path(destPath,'Tree-identity.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
 },envir=ab)
}
for(ext in c('pdf','svg')){
 f=if(ext=='pdf')cairo_pdf else svg
 f(file.path(dest,paste0('Figure-7.',ext)),width=180/25.4,height=180/25.4*1646/1200,pointsize=7,family="Arial",bg="white")
 par(mar=rep(0,4),xaxs='i',yaxs='i',col=ink,fg=ink,xpd=NA);plot.new();plot.window(xlim=c(0,1200),ylim=c(0,1646))
 par(usr=c(0,1200,1478-699*1612/685,1478))
 tag(885,1450,'C');ab$panelA(dy=1023);rootStem();ab$panelB(dy=1023);ab$panelC();L(22,1025,1176,1025,border)
 par(usr=c(0,1200,1612-699*1612/685,1612))
 panelD();L(22,504,1176,504,border);par(usr=c(0,1200,0,699*1612/685));subcols['H']='#B83F60';subcols['G']='#909BA1';panelE()
 dev.off()
}


# The gene-order figure uses all eight subunits, including invariant MtrG.
sites=ab$rdA("mtr.tsv")
sites=sites[as.logical(sites$all_regions),]
stopifnot(nrow(sites)==1421, sum(sites$different>0)==37)
cairo_pdf("Mtr-gene-order.pdf",width=180/25.4,height=180/25.4*207/1200,pointsize=7,family="Arial",bg="white")
par(mar=rep(0,4),xaxs='i',yaxs='i',col=ink,fg=ink,xpd=NA)
plot.new()
plot.window(xlim=c(0,1200),ylim=c(0,207))
panelF()
dev.off()
