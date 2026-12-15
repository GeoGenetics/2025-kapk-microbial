source("figure.R")
sheet7 <- function(){
 init(161)
 headp(1,5,"a","Support for adjacent marker pairs by extraction and merge status")
 t(1,12,"Number of links with at least three distinct supporting footprints, out of 47",7,grey)
 e <- read("edges")
 lk <- c("short.M","short.P","bulk.M","bulk.P","long.M","long.P")
 for(j in 1:3) {
    xx <- 39+(j-1)*47
    t(xx+21,19,libs[j+1],7.8,ink,.5,2)
    for(k in 1:2){
      x <- xx+(k-1)*21
      t(x+10,25,c("A","B")[k],7.5,cols[k],.5,2)
      for(i in 1:6) {
        y <- 29+(i-1)*8
        w <- e[e$sample==paste0(libs[j+1],"-",lk[i]),c("main","alt")[k]]
        stopifnot(length(w)%in%c(0,47))
        v <- if(length(w))sum(w>=3) else NA
        r(x,y,x+20,y+7,if(is.na(v))faint else colorRampPalette(c("#F3F6F7",cols[k]))(48)[v+1])
        t(x+10,y+3.5,if(is.na(v))"–" else v,7,if(!is.na(v)&&v>31)"white" else ink,.5)
      }
    }
 }
 for(i in 1:6)t(2,32.5+(i-1)*8,c("Short merged","Short paired","Bulk merged","Bulk paired","Long merged","Long paired")[i],7)
 t(1,82,"Dashes indicate an absent stream. Links overlap. The original 119_50 and S17 extractions share material.",6.7,grey)
 l(1,87,182,87)
 headp(1,93,"b","Physical support across the two ends of one S13 insert")
 X <- function(x) 9+x/417*164
 t(9,101,"S13 long extraction    /    unmerged pair    /    k119_180625",7,ink)
 l(9,110,173,110,grey,.8,lty=3);r(9,107,X(101),113,B);r(X(316),107,173,113,B)
 for(j in 1:2)t(X(c(50,366)[j]),110,"101 bp",7,"white",.5,2)
 r(68,107,114,113,"white")
 t(91,110,"215 bp unsequenced",7,grey,.5)
 t(9,118,"264–364",6.8,ink);t(173,118,"580–680",6.8,ink,1)
 t(9,124,"Markers 1–5",7,B);t(173,124,"Markers 37–48",7,B,1)
 t(91,124,"Markers 6–36 unobserved",7,grey,.5)
 t(1,135,"The two alignments span 417 bp on the unbinned contig. All 17 observed markers match B at Q37 or higher.",7)
 t(1,142,"Two read names share endpoints and sequences. Both are counted as one footprint. No interior allele is imputed.",7)
 t(1,149,"The 880 bp contig falls below the 1,001 bp threshold. This fragment cannot be assigned to bin_93.",7)
}
sheet8 <- function(){
 init(170)
 headp(1,5,"a","Modern marker detections under increasingly restrictive read criteria")
 t(1,12,"Counts of paired templates in the same candidate set. Each column pair uses the two polished sediment templates.",7,grey)
 t(2,24,"Sample group",7,ink,0,2)
 for(i in 1:3){
   x <- 57+(i-1)*42
   t(x+17,19,c("At least two markers","Plus transversion","Separated windows")[i],6.9,ink,.5,2)
   t(x+9,25,"A-like",7,A,.5,2);t(x+25,25,"B-like",7,B,.5,2)
 }
 for(j in 1:3){
    y <- 32+(j-1)*9
    if(j%%2)r(1,y-4,181,y+4,pale)
    t(2,y,c("Chersky DNA","Wet-sedge RNA","Tussock RNA")[j],7.3)
    v <- q[q$run %in% list("Chersky",eco$run[1:6],eco$run[7:12])[[j]],]
    for(i in 1:3)for(k in 1:2){
      x <- 66+(i-1)*42+(k-1)*16
      val <- sum(v[v$path==c("A","B")[k],c("two","with_tv","separated")[i]])
      t(x,y,val,7.3,cols[k],.5,2)
    }
 }
 t(2,60,"The last test requires two non-overlapping 21-base windows on the same end, one centred on a transversion.",6.9)
 t(2,66,"Each qualifying pair supports one pattern. The screen excluded any conflicting pair before counting.",6.9)
 l(1,72,182,72)
 headp(1,78,"b","Where both polished templates can be tested")
 dict <- read.delim("dictionary.tsv")
 use <- sort(unique(dict$marker))
 stopifnot(length(use)==35,sum(a$type[use]=="transversion")==14)
 x <- seq(6,177,length.out=48)
 r(x-1.42,85,x+1.42,93,ifelse(!1:48%in%use,faint,ifelse(a$type=="transversion",sea,tint)))
 for(v in c(1,12,24,36,48))t(x[v],97,v,6.5,grey,.5)
 for(j in 1:3){x0<-c(2,58,116)[j];r(x0,102,x0+3,105,c(sea,tint,faint)[j])
   t(x0+5,103.5,c("14 transversions","21 transitions","13 masked or edge windows")[j],6.6)}
 l(1,112,182,112)
 headp(1,118,"c","Assembly records and sample identities")
 t(2,126,"35 exact matches to the 330 callable bases of B",7.3,font=2)
 r(2,132,2+175*22/35,140,sea);r(2+175*22/35,132,177,140,faint)
 t(57,136,"22 records with an identifier",7,"white",.5)
 t(145,136,"13 unresolved",7,ink,.5)
 t(2,147,"The 22 records collapse to 16 BioSamples. Multiple assemblies can represent the same material.",7)
 t(2,154,"The RNA screen is conditional on the archived candidate reads. Marker matches do not establish strain-specific expression.",6.85)
 t(2,161,"This screen uses local exact matches. The community and mapped-read analyses in S9 use separate criteria.",6.85)
}
pdfout("S7-linkage.pdf",161,sheet7)
pdfout("S8-detection.pdf",170,sheet8)
