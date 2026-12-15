#!/usr/bin/env Rscript
# Working directory contains the sealed numerical inputs and source script.
source("main.R")
tab <- function(n) read.delim(paste0("tables/",n,".tsv"),check.names=FALSE)
black <- "#272A2A"; soft <- "#E7E8E6"
cols <- c(O,U); hue <- c(A,B); margin <- "#737777"
models <- c("L","OL","F27","F54")
modelNames <- c("Fixed, shared","Fixed, separate","Free to 2.7 Ma","Free to 5.4 Ma")
panel <- function(x,y,id,label){
 letter(x,y,id);t(x+6,y,label,8.35,ink,0,2)
}
scaleTo <- function(from,to)function(x)to[1]+(x-from[1])*diff(to)/diff(from)
# Physical coordinates in millimetres. Axes and points are vectors in the PDF.
axes <- function(x,y,w,h,rx,ry,xt,yt,xlab="",ylab="",xl=xt,yl=yt,grid=TRUE){
 X <- scaleTo(rx,c(x,x+w));Y <- scaleTo(ry,c(y+h,y))
 if(grid)l(x,Y(yt),x+w,Y(yt),soft,.56)
 l(x,y,x,y+h,ink,.68);l(x,y+h,x+w,y+h,ink,.68)
 if(length(xt)){l(X(xt),y+h,X(xt),y+h+1,ink,.6);t(X(xt),y+h+3.45,xl,6.65,ink,.5)}
 if(length(yt)){l(x-1,Y(yt),x,Y(yt),ink,.6);t(x-1.95,Y(yt),yl,6.65,ink,1)}
 if(nzchar(xlab))t(x+w/2,y+h+8,xlab,7.25,ink,.5)
 if(nzchar(ylab))t(x-10.45,y+h/2,ylab,7.1,ink,.5,srt=90)
 list(x=X,y=Y)
}
pt <- function(x,y,cc=ink,sz=.64,p=21,fill=cc)points(x,y,pch=p,cex=sz,col=cc,bg=fill,lwd=.8)
interval <- function(x,y,mn,lo,hi,cc=ink,sh=21){
 l(x(lo),y,x(hi),y,cc,1.1);pt(x(mn),y,cc,.67,sh)
}
tabout <- function(x,name)write.table(x,paste0(name,".tsv"),quote=FALSE,row.names=FALSE,sep="\t")
sheets <- function(n,h,fn)render(paste0("S",n),h,fn)
dated <- subset(dd,mode=="data")
rates <- read("rates")
stopifnot(all(tab("diagnostics")$pass),all(rates$passed))
profiles <- do.call(rbind,lapply(libs,tab))
profiles$end <- sub(".*_","",profiles$stream_end)
pr <- aggregate(cbind(hits,opp,control_hits,control_opp)~library+end+position,profiles,sum)
stopifnot(nrow(pr)==120,all(pr$opp>0))
pr$target <- 100*pr$hits/pr$opp; pr$control <- 100*pr$control_hits/pr$control_opp
tabout(pr,"profile-data")
ends <- subset(tab("insert-ends"),library=="pooled" & ref=="assembly" & quality==30 & method%in%c("Picard","raw"))
stopifnot(nrow(ends)==8,all(ends$events<=ends$opp))
prep <- subset(tab("all-extracts"),bin=="O" & band=="all" & library=="pool")
sheets(1,144,function(){
 panel(1,4,"A","Terminal substitutions by library")
 key(101,4,O,"5′ C → T");key(120,4,U,"3′ G → A")
 l(142,4,148,4,grey,.85,lty=2);t(149,4,"Reciprocal change",6.6)
 for(i in 1:4){
    x0 <- 14+42*(i-1)
    t(x0+19,11,libs[i],7.5,font=2,align=.5)
    ax <- axes(x0,16,38,40,c(0,32),c(0,40),c(1,5,10,22,27,31),seq(0,40,10),
         ylab=if(i==1)"Substitution frequency (%)" else "",xl=c(1,5,10,10,5,1),yl=if(i==1)seq(0,40,10) else "")
    for(k in 1:2){
       f <- pr[pr$library==libs[i]&pr$end==c("5","3")[k],]
       stopifnot(nrow(f)==15)
       x <- ax$x(if(k==1)f$position else 32-f$position)
       lines(x,ax$y(f$control),col=grey,lwd=.8,lty=2)
       lines(x,ax$y(f$target),col=cols[k],lwd=1.07)
       dot(x,ax$y(f$target),cols[k],.26)
    }
 }
 t(97,64,"Distance from fragment end (bases)",7.25,ink,.5)
 panel(1,75,"B","KapK 119_50 by extraction")
 panel(95,75,"C","KapK Long pool by insert length")
 key(15,82,"#999C99","All");key(29,82,U,"Picard");key(45,82,O,"EM and Picard")
 ax <- axes(14,89,73,37,c(.45,6.55),c(18,26),1:6,seq(18,26,2),ylab="End mismatches (%)",xl=rep(c("M","P"),3))
 for(j in 1:3){
   ix <- prep$stage==c("pre","pre","em")[j] & prep$duplicates==c("all","Picard","Picard")[j]
   d <- prep[ix,]
   ii <- match(paste(rep(c("short","bulk","long"),each=2),rep(c("M","P"),3)),paste(d$extract,d$stream))
   stopifnot(!anyNA(ii),all(d$rate[ii]*100>18 & d$rate[ii]*100<26))
   pt(ax$x(1:6+(j-2)*.23),ax$y(100*d$rate[ii]),c("#888B88",U,O)[j],.58,c(21,22,24)[j])
 }
 t(ax$x(c(1.5,3.5,5.5)),134,c("Short","Bulk","Long"),7,ink,.5)
 t(50,140,"M, merged     P, unmerged pairs",6.6,grey,.5)
 key(109,82,"#999C99","All");key(123,82,U,"Picard")
 ax <- axes(108,89,71,37,c(.5,4.5),c(0,38),1:4,c(0,10,20,30),"Minimum insert length (bp)","End mismatches (%)",xl=c("All",200,300,500))
 for(j in 1:2){
   d <- subset(ends,method==c("raw","Picard")[j]);d <- d[order(d$min_bp),]
   xx <- ax$x(1:4+c(-.11,.11)[j])
   pt(xx,ax$y(100*d$rate),c("#888B88",U)[j],.7,c(21,22)[j])
   if(j==2)t(ax$x(1:4),ax$y(100*d$rate)-3.4,paste(d$events,d$opp,sep="/"),6.2,U,.5)
 }
})

pool <- read.delim("recruitment/provenance.tsv")
reg <- read.delim("recruitment/regions.tsv")
rec <- read.delim("recruitment/summary.tsv")
stopifnot(nrow(pool)==1063,sum(pool$bp)==1280548,sum(reg$callable)==1771022,
          !anyDuplicated(pool$contig),sum(reg$native_union+reg$review_union)==1208026,
          all(reg$native_union+reg$review_union<=reg$callable))
reg$covered <- (reg$native_union+reg$review_union)/reg$callable
reg <- reg[order(-reg$covered,-reg$callable),]
al <- tab("Alleles"); names(al)[6:8] <- c("or","low","high")
wp <- subset(tab("Within-pairs"),sample=="all" & subset=="primary" & route=="P")
stopifnot(nrow(wp)==2,all(al[[1]]==c("bin_93","bin_32")),identical(wp$target,c("U","O")))
sheets(2,144,function(){
 panel(1,4,"A","KapK Long pool contig lengths")
 panel(95,4,"B","Coverage along the 119_50 assembly")
 ticks <- c(.5,1,2,4,8,16)
 ax <- axes(15,13,70,43,log2(c(.45,25)),c(0,360),log2(ticks),seq(0,300,100),
            "Contig length (kb)","Contigs",xl=ticks)
 breaks <- seq(log2(.5),log2(32),by=.5)
 h <- hist(log2(pool$bp/1000),breaks=breaks,right=FALSE,plot=FALSE)
 stopifnot(sum(h$counts)==1063,max(h$counts)<360)
 r(ax$x(head(breaks,-1))+.12,ax$y(0),ax$x(tail(breaks,-1))-.12,ax$y(h$counts),U)
 t(84,17,"1,063 contigs",7,ink,1)
 t(84,21,"1.281 Mb",7,ink,1)
 ax <- axes(109,13,70,43,c(0,1.771022),c(0,100),c(0,.5,1,1.5),seq(0,100,25),
            "Cumulative callable length (Mb)","Covered bases (%)")
 xx <- c(0,cumsum(reg$callable)/1e6)
 yy <- rep(100*reg$covered,each=2)
 polygon(c(109,ax$x(rep(xx,each=2)[-c(1,length(xx)*2)]),179),c(56,ax$y(yy),56),col="#A9CCD2",border=NA)
 lines(ax$x(rep(xx,each=2)[-c(1,length(xx)*2)]),ax$y(yy),col=U,lwd=.9)
 meanCov <- sum(reg$covered*reg$callable)/sum(reg$callable)*100
 l(109,ax$y(meanCov),179,ax$y(meanCov),ink,.85,lty=2)
 t(178,ax$y(meanCov)-3,sprintf("%.1f%%",meanCov),7,ink,1)
 panel(1,76,"C","Long allele by library fraction")
 panel(95,76,"D","Insert length by allele")
 key(14,84,U,"Unmerged");key(38,84,"#A3AAAC","Merged")
 t(98,84,"Mapping target",6.8,grey);t(177,84,"Informative pairs",6.8,grey,1)
 ax <- axes(15,91,69,39,c(.5,2.5),c(0,100),1:2,seq(0,100,25),"Mapping target","Long allele (%)",xl=c("Long pool","119_50"))
 for(j in 1:2){
    n <- al[[2*j]];den <- al[[2*j+1]];val <- n/den*100
    xx <- ax$x(1:2+(j-1.5)*.4)
    r(xx-5.8,ax$y(0),xx+5.8,ax$y(val),c(U,"#A3AAAC")[j])
    t(xx,ax$y(val)-2.5,paste(n,den,sep="/"),6.35,ink,.5)
 }
 ax <- axes(117,91,62,39,c(-70,25),c(.5,2.5),seq(-60,20,20),c(2,1),"Long minus 119_50 (bp)",yl=c("Long pool","119_50"),grid=FALSE)
 l(ax$x(0),91,ax$x(0),130,grey,.8,lty=2)
 for(i in 1:2){
    y <- ax$y(3-i); interval(ax$x,y,wp$difference_bp[i],wp$boot025[i],wp$boot975[i],c(U,O)[i])
    t(177,y-5,paste(wp$n_informative[i],wp$n_total[i],sep="/"),6.75,ink,1)
 }
})

sheets(3,197,function(){

 letter(1,4,"A");t(7,4,"Pairwise sequence divergence",8.6,font=2)
 letter(105,4,"B");t(111,4,"Modern calls at the 318 sites",8.35,font=2)
 D <- matrix(NA,19,19,dimnames=list(tiporder,tiporder))
 for(i in 1:nrow(d))D[d$a[i],d$b[i]] <- D[d$b[i],d$a[i]] <- d$perkb[i]
 ramp <- colorRampPalette(c("#163E52","#358798","#8DBEB6","#F5E9B9","#DC895A","#8E3226"),space="Lab")(256)
 Z <- function(q)pmax(0,pmin(1,log(q/.75)/log(20/.75)))
 colD <- function(q)ramp[1+round(255*Z(q))]
 labs <- sub("^spire_mag_","SPIRE ",tiporder)
 labs[3:4] <- c("KapK 119_50","KapK Long pool")
 stopifnot(all(tiporder[3:4]==c("original","long_unmerged")))
 for(i in 1:19){
   y <- 14+3.45*(i-1)
   t(30,y,labs[i],6.1,c(O,U,"#292C2C")[match(i,3:4,nomatch=3)],1,if(i%in%3:4)2 else 1)
   t(32.3+3.45*(i-1),9,i,6,grey,.5)
   t(99,y,i,6,grey,.5)
   for(j in setdiff(1:19,i)){
      x <- 32.3+3.45*(j-1)
      r(x-1.65,y-1.65,x+1.65,y+1.65,colD(D[i,j]))
   }
 }
 for(i in 3:4){
    x <- 32.3+3.45*(7-i-1);y <- 14+3.45*(i-1)
    rect(x-1.71,y-1.71,x+1.71,y+1.71,col=NA,border="black",lwd=1.35)
 }
 x <- 31+65*(0:255)/256
 r(x,81,x+.28,83.5,ramp)
 t(31+65*Z(c(.75,1,2,5,10,20)),87,c(.75,1,2,5,10,20),6.6,ink,.5)
 t(63.5,92,"Differences per kb (log scale)",7.4,ink,.5)
 key(107,11,O,"119_50 only",6.4);key(129,11,"#525356","Both",6.4);key(143,11,U,"Long only",6.4)
 for(i in 14:17){
    d0 <- tabulate(group[nc==i],3); y <- 21+(i-14)*16.2
    t(114,y,i,7,ink,1)
    start <- 116
    for(k in 1:3){
      end <- start+d0[k]*.30
      r(start,y-3.85,end,y+3.85,c(O,"#525356",U)[k])
      start <- end
    }
    t(180,y,paste(d0,collapse=" / "),6.5,ink,1)
 }
 t(107,46,"Modern genomes with a call",7,ink,.5,srt=90)
 for(i in seq(0,140,35))t(116+.30*i,79,i,6.6,ink,.5)
 t(136.5,84,"Number of sites",7.1,ink,.5)
 t(107,92,sprintf("One reference omitted, %d–%d sites retain both.",min(drop$both),max(drop$both)),6.7,grey)
 letter(1,103,"C");t(7,103,"Differences from each modern genome",8.4,font=2)


 key(32,110,O,"KapK 119_50");key(59,110,U,"KapK Long pool")
 X <- function(q)32+log(q)/log(16)*62
 for(i in c(1,2,4,8,16)){
    l(X(i),115,X(i),181,faint,.7)
    t(X(i),185,i,6.6,ink,.5)
 }
 for(i in setdiff(1:19,3:4)){
    y <- 117+3.9*(i-1-2*(i>4)); e <- vs[match(tiporder[i],vs$tip),]
    t(30,y,labs[i],6.3,ink,1)
    xy <- X(c(e$O,e$U)/e$sites*1000)
    l(xy[1],y,xy[2],y,grey)
    dot(xy[1],y-.45,O,.58,15);dot(xy[2],y+.45,U,.62)
 }
 t(63,190,"Differences per kb (log scale)",7.2,ink,.5)
 X <- function(q)130+(q+3)*7

 panel(105,103,"D","Ancestral states at variable sites")
 key(108,112,O,"119_50");key(127,112,U,"Long");key(142,112,missing,"Unresolved")
 anc <- subset(tab("ancestral-calls"),panel=="full17")
 stopifnot(all(anc$total==c(318,63,23)),all(anc$other==0))
 for(i in 1:3){
   y <- 126+21*(i-1)
   z0 <- unlist(anc[i,c("bin32","bin93","unresolved")])
   x <- 108+c(0,cumsum(z0))*71/sum(z0)
   t(108,y-6,c("All differences","Both modern alleles","Each allele observed at least twice")[i],6.8)
   r(x[1:3],y-3.1,x[2:4],y+3.1,c(O,U,missing))
   t(108,y+6,sprintf("%d / %d / %d sites",z0[1],z0[2],z0[3]),6.55,grey)
 }
 for(i in 0:4)t(108+71*i/4,182,25*i,6.65,ink,.5)
 l(108,179,179,179,ink,.6)
 t(143,187,"Proportion of sites (%)",7.15,ink,.5)
})

histdata <- tab("histogram")
stopifnot(nrow(histdata)==1080,all(histdata$mode%in%c("data","prior")))
modelHead <- function(){
 key(8,3.8,O,"KapK 119_50");key(35,3.8,U,"KapK Long pool")
 l(72,3.8,79,3.8,ink,1);t(81,3.8,"Posterior",6.9)
 l(102,3.8,109,3.8,ink,1,lty=2);t(111,3.8,"Effective prior",6.9)
}
sheets(4,196,function(){
 modelHead()
 for(i in 1:4){
    x0 <- 1+92*((i-1)%%2);y0 <- 12+59*((i-1)%/%2)
    panel(x0,y0,LETTERS[i],c("119_50 fixed at 1.92 Ma, shared rate","119_50 fixed at 1.92 Ma, separate rates","Both ages free to 2.7 Ma","Both ages free to 5.4 Ma")[i])
    d <- subset(histdata,model==models[i])
    mx <- if(i==4)5.4 else 2.7
    ymax <- c(1.2,1.2,.7,.35)[i]
    stopifnot(max(d$density)<ymax,all(d$mid<mx))
    ax <- axes(x0+13,y0+6,72,37,c(0,mx),c(0,ymax),if(i==4)0:5 else (0:5)/2,
      if(i<3)c(0,.3,.6,.9,1.2) else if(i==3)c(0,.2,.4,.6) else c(0,.1,.2,.3),
      "Age (Ma)","Density per Myr")
    if(i<=2)l(ax$x(1.92),y0+6,ax$x(1.92),y0+43,O,1.15)
    for(k in 1:2)for(mode0 in c("prior","data")){
       p <- subset(d,mode==mode0 & variable==c("O","U")[k])
       if(!nrow(p))next
       p <- p[order(p$mid),]; xx <- ax$x(p$mid); yy <- ax$y(p$density)
       if(mode0=="data")polygon(c(min(xx),xx,max(xx)),c(ax$y(0),yy,ax$y(0)),border=NA,col=adjustcolor(cols[k],.09))
       lines(xx,yy,col=cols[k],lwd=if(mode0=="data")1.05 else .86,lty=if(mode0=="data")1 else 2)
    }
 }
 panel(1,132,"E","Age difference between the two reconstructions")
 panel(97,132,"F","Probability that the Long pool is younger")
 key(25,140,margin,"Effective prior");key(54,140,ink,"Posterior")
 ax <- axes(25,146,62,36,c(-3,4),c(.5,4.5),-3:4,4:1,"119_50 minus Long pool (Myr)",yl=modelNames,grid=FALSE)
 bx <- axes(122,146,56,36,c(0,100),c(.5,4.5),seq(0,100,25),4:1,"Probability (%)",yl=modelNames,grid=FALSE)
 l(ax$x(0),146,ax$x(0),182,grey,.65,lty=3);l(bx$x(50),146,bx$x(50),182,grey,.65,lty=3)
 for(i in 1:4){
   g <- dd[dd$model==models[i],]; g <- g[match(c("prior","data"),g$mode),]
   for(k in 1:2)interval(ax$x,ax$y(5-i)+c(-1.25,1.25)[k],g$age_gap[k],g$low_gap[k],g$high_gap[k],c(margin,ink)[k])
   xx <- bx$x(g$prob_younger*100);yy <- bx$y(5-i)
   l(xx[1],yy,xx[2],yy,grey,.95)
   pt(xx[1],yy,margin);pt(xx[2],yy,ink)
 }
})

sheets(5,168,function(){
 panel(1,4,"A","Chronograms under four calibration models")
 Y <- function(i)18+(19-z$y[i])*3.8
 lbl <- sub("^spire_mag_","SPIRE ",z$name)
 lbl[c(o,u)] <- c("KapK 119_50","KapK Long pool")
 for(i in ids)t(1.7,Y(i),lbl[i],6.35,if(i==o)O else if(i==u)U else ink,0,if(i%in%c(o,u))2 else 1)
 for(j in 1:4){
    trm <- subset(read("nodes"),model==models[j])
    stopifnot(identical(trm$name,z$name),identical(trm$parent,z$parent),identical(trm$y,z$y))
    age <- trm$age
    x <- 32+37.7*(j-1)
    X <- scaleTo(c(6.5,0),c(x,x+34))
    t(x+17,11,modelNames[j],7,ink,.5,2)
    for(q0 in c(0,2,4,6))l(X(q0),15.8,X(q0),89.5,soft,.6)
    for(i in setdiff(z$id,c(root,og,crown))) {
       p <- z$parent[i]
       l(X(age[p]),Y(p),X(age[p]),Y(i),ink,.69)
       l(X(age[p]),Y(i),X(age[i]),Y(i),if(i==o)O else if(i==u)U else ink,if(i%in%c(o,u))1.4 else .69)
    }
    for(i in c(o,u)){
       cc <- if(i==o)O else U
       g <- subset(dated,model==models[j])
       h <- if(i==o)c(g$low32,g$high32) else c(g$low93,g$high93)
       if(diff(h)>0)l(X(h[1]),Y(i)+1.2,X(h[2]),Y(i)+1.2,cc,1.05)
       dot(X(age[i]),Y(i),cc,.55,if(diff(h)==0)15 else 16)
    }
    l(x,89.5,x+34,89.5,ink,.6)
    t(X(c(0,2,4,6)),93,c(0,2,4,6),6.5,ink,.5)
 }
 t(105,98,"Time before present (Ma)",7.25,ink,.5)
 panel(1,107,"B","Terminal branch length")
 panel(95,107,"C","Rate relative to background")
 key(118,4,O,"KapK 119_50");key(144,4,U,"KapK Long pool")
 ax <- axes(24,115,62,38,c(0,850),c(.5,4.5),seq(0,800,200),4:1,"Substitutions per Mb",yl=modelNames,grid=FALSE)
 bx <- axes(118,115,60,38,log10(c(.04,8)),c(.5,4.5),log10(c(.05,.1,.25,.5,1,2,5)),4:1,
            "Rate ratio (log scale)",xl=c(".05",".1",".25",".5","1","2","5"),yl=modelNames,grid=FALSE)
 l(bx$x(0),115,bx$x(0),153,grey,.8,lty=2)
 for(i in 1:4)for(k in 1:2){
    d0 <- subset(rates,model==models[i] & mode=="data")
    f <- subset(d0,quantity==c("O_sub","U_sub")[k])
    g <- subset(d0,quantity==c("O_over_bg","U_over_bg")[k])
    stopifnot(nrow(f)==1,nrow(g)==1)
    y <- ax$y(5-i)+c(-1.35,1.35)[k]
    interval(ax$x,y,f$median,f$low,f$high,cols[k])
    interval(function(v)bx$x(log10(v)),y,g$median,g$low,g$high,cols[k],if(diff(c(g$low,g$high))==0)22 else 21)
 }
})
sheets(6,157,function(){
 panel(1,4,"A","Protein divergence in 136 modern pairs")
 panel(94,4,"B","Modern minus KapK divergence")
 pp <- subset(tab("modern-pairs"),panel=="full17")
 dx <- 1000*pp$kapk_aa/pp$codons;dy <- 1000*pp$modern_aa/pp$codons
 near <- abs(pp$modern_4d-pp$kapk_4d)<=.25*pp$kapk_4d
 stopifnot(sum(near)==34,sum(dx[near]<dy[near])==31)
 key(15,11,"#A7AFAA","All other pairs");key(44,11,U,"Fourfold matched")
 ratio <- pp$modern_4d/pp$kapk_4d
 delta <- dy-dx
 ax <- axes(15,17,69,46,log2(c(.5,20)),c(-1.5,20),log2(c(.5,1,2,4,8,16)),seq(0,20,5),
       "Fourfold divergence ratio (modern / KapK)","Difference per 1,000 codons",xl=c(.5,1,2,4,8,16))
 l(ax$x(log2(c(.75,1.25))),17,ax$x(log2(c(.75,1.25))),63,U,.65,lty=2)
 pt(ax$x(log2(ratio[!near])),ax$y(delta[!near]),"#85918F",.55,21,"white")
 pt(ax$x(log2(ratio[near])),ax$y(delta[near]),U,.58,21,adjustcolor(U,.55))
 key(119,11,ink,"Amino acid");key(146,11,A,"Fourfold")
 ax <- axes(119,17,59,46,c(-1.5,11),c(.5,3.5),seq(0,10,2),3:1,"Difference per 1,000 sites",yl=c("17 genomes","15 genomes","14 genomes"),grid=FALSE)
 l(ax$x(0),17,ax$x(0),63,grey,.7,lty=2)
 for(i in 1:3)for(j in 1:2){
    f <- subset(tab("paired-contrasts"),panel==c("full17","near15","trim14")[i]&subset=="all"&measure==c("protein","fourfold")[j])
    stopifnot(nrow(f)==1,f$low>=-1.5,f$high<=11)
    interval(ax$x,ax$y(4-i)+c(-1.9,1.9)[j],f$delta_1000,f$low,f$high,c(ink,A)[j])
 }
 panel(1,82,"C","Fourfold-matched protein contrasts")
 panel(94,82,"D","Changes in aligned coding regions")
 ax <- axes(25,94,58,47,c(-.75,1.4),c(.5,3.5),c(-.5,0,.5,1),3:1,"Difference per 1,000 codons",yl=c("All regions","Omit five","Omit six"),grid=FALSE)
 l(ax$x(0),94,ax$x(0),141,grey,.75,lty=2)
 f <- head(tab("matched-robustness"),3)
 stopifnot(all(f$pairs==34))
 for(i in 1:3)interval(ax$x,ax$y(4-i),f$delta_1000[i],f$low[i],f$high[i],U)
 key(103,89,"#D8DFDD","Unchanged");key(128,89,A,"Synonymous");key(155,89,O,"Replacement")
 seg <- tab("pathway-segments")
 stopifnot(nrow(seg)==9,all(seg$syn+seg$replacements<=seg$codons))
 ax <- axes(116,94,63,47,c(0,220),c(.5,9.5),seq(0,200,50),9:1,"Aligned codons",yl=seg$KO,grid=FALSE)
 for(i in 1:9){
    x <- ax$x(c(0,seg$codons[i]-seg$replacements[i]-seg$syn[i],seg$codons[i]-seg$replacements[i],seg$codons[i]))
    y <- ax$y(10-i)
    r(x[1:3],y-1.6,x[2:4],y+1.6,c("#D8DFDD",A,O))
 }
})

ed <- read("edges")
dictionary <- read.delim("dictionary.tsv")
sets <- split(dictionary$marker,dictionary$path)
tested <- intersect(sets[[1]],sets[[2]])
tv <- unique(dictionary$marker[dictionary$tv])
stopifnot(length(tested)==35,length(tv)==14)
allEffects <- data.frame()
for(sam in c("S13","S16","S17"))for(extract in c("short","bulk","long"))for(method in c("M","P")){
 id <- paste0(sam,"-",extract,".",method)
 ds <- ed[ed$sample==id,]
 stopifnot(nrow(ds)==47 || (id=="S16-bulk.P"&&nrow(ds)==0))
 n <- if(nrow(ds)>0) c(sum(ds$main>=3),sum(ds$alt>=3)) else c(NA,NA)
 allEffects <- rbind(allEffects,data.frame(id=id,linksA=n[1],linksB=n[2]))
}
tabout(allEffects,"marker-support")
sheets(7,164,function(){
 panel(1,4,"A","Physical linkage along the translation locus")
 key(104,4,A,"Pattern A");key(129,4,B,"Pattern B");key(154,4,"#D1D1D1","No footprint")
 for(i in 1:3){
   x <- 33+(i-1)*50
   t(x+23.5,12,paste0("S",c(13,16,17)[i]),7.5,font=2,align=.5)
   for(j in 1:6){
      k <- (i-1)*6+j
      v0 <- ed[ed$sample==allEffects$id[k],];v0 <- v0[order(v0$pos1),]
      yy <- 19+(j-1)*11.5
      if(i==1)t(29,yy+1.95,c("Short merged","Short paired","Bulk merged","Bulk paired","Long merged","Long paired")[j],7,ink,1)
      if(!nrow(v0)){
          t(x+23,yy+1.95,"No stream",6.6,grey,.5)
          next
      }
      for(p in 1:2){
          score <- list(v0$main,v0$alt)[[p]]
          stopifnot(length(score)==47)
          dd <- c("#D1D1D1",colorRampPalette(c("white",hue[p]))(10)[3:10])
          ii <- 1+as.integer(cut(score,breaks=c(-1,0,1,2,4,8,16,32,64,Inf),labels=FALSE))-1
          band(x,yy+(p-1)*4.15,ii,1,3.8,dd)
          t(x-1.6,yy+(p-1)*4.15,c("A","B")[p],6.1,hue[p],.5,2)
      }
   }
   t(x+c(.5,11.5,23.5,35.5,46.5),85,c(1,12,24,36,47),6.4,ink,.5)
 }
 t(106,90,"Adjacent marker pair in sequence order",7.1,ink,.5)
 t(5,98,"Distinct footprints",6.8)
 for(j in 1:2){
    xx <- 36+73*(j-1)
    pal0 <- c("#D1D1D1",colorRampPalette(c("white",hue[j]))(10)[3:10])
    band(xx,97,1:9,7.3,3.2,pal0)
    t(xx+(.5+0:8)*7.3,101.5,c(0,1,2,"3–4","5–8","9–16","17–32","33–64",">64"),5.85,ink,.5)
 }
 panel(1,112,"B","An S13 insert spanning the locus")
 x <- scaleTo(c(264,681),c(32,179))
 t(29,122,"Insert",6.9,ink,1)
 l(x(264),122,x(681),122,grey,.8,lty=2)
 r(x(c(264,580)),119.5,x(c(365,681)),124.5,B)
 t(x(c(314.5,630.5)),122,"101 bp",6.75,"white",.5,2)
 t(x(472),119.5,"215 bp unsequenced",6.8,ink,.5)
 t(29,130,"B markers",6.9,ink,1)
 l(x(a$long_pos),128,x(a$long_pos),132,ifelse(seq_len(48)%in%seen,B,"#BBBFBD"),.83)
 t(29,138,"Polished calls",6.9,ink,1)
 l(x(a$long_pos),136,x(a$long_pos),140,ifelse(m$long_unmerged=="N",O,B),.9)
 l(32,144,179,144,ink,.6)
 ticks <- c(264,325,400,475,550,625,680)
 l(x(ticks),144,x(ticks),145,ink,.6);t(x(ticks),148,ticks,6.6,ink,.5)
 t(105,153,"Position on k119_180625 (bp)",7.25,ink,.5)
 key(33,160,B,"B call");key(58,160,"#BBBFBD","Outside sequenced ends");key(112,160,O,"Masked by polishing")
})

sheets(8,166,function(){
 panel(1,4,"A","Local alignments to modern genomes")
 panel(95,4,"B","Screening modern DNA and RNA")
 ord <- match(tiporder[!tiporder%in%c("original","long_unmerged")],audit$reference)
 te <- audit[ord,]; nm <- sub("^spire_mag_","SPIRE ",te$reference)
 alt <- subset(tract,target=="main" & reference%in%te$reference)
 stopifnot(nrow(alt)==15,!anyDuplicated(alt$reference),setequal(alt$reference,te$reference[!is.na(te$matches)]))
 alt <- alt[match(te$reference,alt$reference),]
 tabout(data.frame(reference=te$reference,alignedA=alt$aligned_callable,diffA=alt$mismatches,gapsA=alt$gap_columns,
                   alignedB=te$callable,diffB=te$mismatches,gapsB=te$gap_columns),"modern-locus")
 key(32,11,A,"A");key(41,11,B,"B")
 t(80,11,"Gaps (A / B)",6.5,ink,.5)
 xs <- scaleTo(c(0,55),c(32,69))
 for(j in seq(0,50,10))l(xs(j),15,xs(j),83,soft,.55)
 for(i in 1:17){
    yy <- 17+(i-1)*4.0
    t(1,yy,nm[i],6.35)
    if(is.na(te$matches[i]))t(51,yy,"No alignment",6.3,grey,.5)
    else {
       xx <- xs(c(alt$mismatches[i],te$mismatches[i]))
       l(xx[1],yy,xx[2],yy,margin,.65)
       pt(xx,rep(yy,2),hue,.56,c(22,21))
       t(80,yy,paste(alt$gap_columns[i],te$gap_columns[i],sep=" / "),6.5,ink,.5)
    }
 }
 t(xs(seq(0,50,10)),85,seq(0,50,10),6.5,ink,.5)
 t(51,90,"Mismatches in aligned sequence",6.8,ink,.5)
 key(109,12,A,"A-like");key(129,12,B,"B-like")
 rn <- list("Chersky",eco$run[1:6],eco$run[7:12])
 for(i in 1:3){
   kk <- q[q$run%in%rn[[i]],]
   nm0 <- c("Chersky DNA","Wet-sedge RNA","Tussock RNA")[i]
   yy <- 24+(i-1)*23
   t(96,yy+4,nm0,6.6)
   x <- c(126,149,172)
   l(124,yy+11,175,yy+11,soft,.62)
   for(k in 1:2){
      f <- colSums(kk[kk$path==c("A","B")[k],c("two","with_tv","separated")])
      y <- yy+11-16*log1p(f)/log(121)
      lines(x,y,col=hue[k],lwd=1.15)
      pt(x,y,hue[k],.73,if(k==1)22 else 21)
      t(x,y+if((k==1)==(i==1))-3.25 else 3.25,f,6.7,hue[k],.5)
   }
 }
 t(c(126,149,172),88,c("≥2 sites","+ transversion","+ spacing"),6.45,ink,.5)
 panel(1,98,"C","Expression in Alaskan soil mesocosms")
 key(89,98,B,"Wet sedge");key(113,98,A,"Tussock")
 for(k in 1:3){pt(138+14*(k-1),98,ink,.62,c(21,22,24)[k]);t(140+14*(k-1),98,c("0 h","4 h","24 h")[k],6.4)}
 mh <- unique(eco$soil)
 for(k in 1:3){
    x0 <- 14+58*(k-1)
    g <- c("mcrA","aIF1A","tyrS")[k]
    d0 <- eco[[paste0(g,"_TPM")]]
    if(k==1)d0 <- log10(d0)
    xt <- if(k==1)c(1,2,3) else pretty(range(d0),n=4)
    rx <- range(c(d0,xt)); rx <- rx+c(-1,1)*diff(rx)*.05
    ax <- axes(x0,108,48,41,rx,c(-.045,1),xt,seq(0,1,.25),paste0(g," (TPM",if(k==1)", log scale" else "",")"),
        if(k==1)"Marker pairs per million" else "",xl=if(k==1)10^xt else xt,yl=if(k==1)seq(0,1,.25) else "")
    stopifnot(max(eco$ppm_multi)<1)
    pt(ax$x(d0),ax$y(eco$ppm_multi),ifelse(eco$soil=="WS",B,A),.8,c(21,22,24)[match(eco$time,c("T0","T4","T24"))],
       ifelse(eco$soil=="WS",B,"white"))
 }
})
mapped <- tab("mapped")
stopifnot(nrow(mapped)==1063,identical(pool$bp,mapped$bp[match(pool$contig,mapped$contig)]),
          all(colSums(mapped[3:5]>0)==c(1061,1063,1059)),sum(rowSums(mapped[3:5]>0)==3)==1057)
sheets(9,148,function(){
 panel(1,4,"A","Mapped records across the pooled sequence set")
 pt(139,4,O,.92,23,"white");t(142,4,"k119_180625",6.8)
 x <- log10(1+1000*as.matrix(mapped[,3:5])/mapped$bp)
 for(k in 1:3){
    pr <- list(c(1,2),c(1,3),c(2,3))[[k]]
    ids0 <- names(mapped)[pr+2]
    ax <- axes(13+60*(k-1),12,45,43,c(-.09,ceiling(max(x))),c(-.09,ceiling(max(x))),0:ceiling(max(x)),0:ceiling(max(x)),ids0[1],ids0[2])
    l(ax$x(0),ax$y(0),ax$x(max(x)),ax$y(max(x)),grey,.68,lty=2)
    dot(ax$x(x[,pr[1]]),ax$y(x[,pr[2]]),adjustcolor(U,.31),.42)
    f <- x[mapped$contig=="k119_180625",pr]
    pt(ax$x(f[1]),ax$y(f[2]),O,.93,23,"white")
 }
 t(91,69,"log10 (1 + mapped records per kb)",7.25,ink,.5)
 panel(1,80,"B","Recurrence across 53 modern genomes")
 panel(94,80,"C","Sensitivity to alignment coverage")
 rec0 <- subset(tab("recurrence"),genomes==53)
 d1 <- rec0[match(c("all","transversion","multiple_U_libraries","tv_multiple"),rec0$filter),]
 stopifnot(all(d1$both==c(130,53,7,3)))
 labels <- c("All","Transversions","Replicated","Both filters")
 ax <- axes(24,93,59,40,c(0,100),c(.5,4.5),seq(0,100,25),4:1,"Sites with both alleles (%)",yl=labels,grid=FALSE)
 for(i in 1:4){
    y <- ax$y(5-i);p <- 100*d1$both[i]/d1$positions[i]
    r(24,y-2.2,ax$x(p),y+2.2,U)
    t(ax$x(p)+2,y,paste0(d1$both[i],"/",d1$positions[i]),6.7)
 }
 br <- tab("Branches")
 key(120,87,O,"119_50");key(144,87,U,"Long pool")
 ax <- axes(122,93,56,40,c(0,1200),c(.5,4.5),seq(0,1200,300),4:1,"Substitutions per Mb",
       yl=c("Shared sites","Omit k141_72789","Add modern calls","Add 119_50 calls"),grid=FALSE)
 for(i in 1:4){
    y <- ax$y(5-i);xx <- ax$x(as.numeric(unlist(br[i,3:4])))
    l(xx[1],y,xx[2],y,grey,1);pt(xx,rep(y,2),cols,.75,c(22,21))
 }
})
