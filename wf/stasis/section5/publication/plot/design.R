showMono=function(name,x,y,ww,hh){
 img=png::readPNG(file.path(dest,"work",paste0(name,"-outlined.png")))
 a=dim(img)[1]/dim(img)[2];sz=min(ww,hh/a)
 rasterImage(img,x-sz/2,y-sz*a/2,x+sz/2,y+sz*a/2)
}
palette_data=read.delim("subunits.tsv",stringsAsFactors=FALSE)
subcols=setNames(paste0("#",palette_data$hex),palette_data$protein)
# Use the codon-audited counts on the original window coordinates.
aud=ab$rdA("windows.tsv")
stopifnot(identical(w$ct,aud$ct),identical(w$start,aud$start),identical(w$len,aud$len),all(aud$nonsyn<=aud$comparable),sum(aud$comparable)==328837,sum(aud$nonsyn)==12724)
w$aa=aud$comparable;w$variable=aud$nonsyn
u93=ab$rdA("bin_93.tsv")
stopifnot(nrow(u93)==nrow(w),all(w$ct==u93$ct),all(w$start==u93$start),all(w$len==u93$len),sum(u93$bin_93>=0)==1605,sum(u93$called)==727947,all(w$callable==u93$callable))
caption=function(x,y,t,col,count){
  p=strwidth(t,cex=1.05,font=2);q=strwidth(count,cex=.98,font=2)
  glyph(x-(p+q+11)/2,y,t,col,0,1.05,2)
  glyph(x+(p+q+11)/2,y,count,ink,1,.98,2)
}
highlights=read.delim(file.path(dest,"Highlights.tsv"))
stopifnot(nrow(highlights)==62,all(highlights$CA_gap_A<.35))
stopifnot(identical(ids$tip,tips),nrow(ids)==19,abs(mean(ids$NUCmer_identity)-99.170197)<1e-5)
image8=function(view,cx,cy,ww,radius){
 img=png::readPNG(file.path(dest,"work",paste0(view,"-outlined.png")))
 ww=min(ww,410*dim(img)[2]/dim(img)[1]);hh=ww*dim(img)[1]/dim(img)[2]
 atX=function(v)cx+(v-.5)*ww
 atY=function(v)cy+(v-.5)*hh
 rasterImage(img,atX(0),atY(0),atX(1),atY(1))
 leaders=read.delim(file.path(dest,'Leaders.tsv'))
 stopifnot(nrow(leaders)==8,all(paste0('Mtr',ord)%in%leaders$sub))
 for(j in seq_len(nrow(leaders))){
   r=leaders[j,];x1=atX(r$sx);y1=atY(r$sy);x2=atX(r$lx);y2=atY(r$ly)
   edge=1/max(abs(x1-x2)/21,abs(y1-y2)/9)
   x3=x2+(x1-x2)*edge;y3=y2+(y1-y2)*edge
   cc=ink
   L(x1,y1,x3,y3,'white',1.45)
   L(x1,y1,x3,y3,cc,.60)
   glyph(x2,y2,r$sub,ink,.5,.84,2)
 }
 invisible(NULL)
}
st=read.delim(file.path(dest,"Window-states.tsv"))
stopifnot(identical(st$start,w$start),sum(st$no.modern.match)==220)

ring=function(){
 cx=600;cy=848;R=227
 ang=function(i)(80-352*i/sum(w$len))*pi/180
 arc=function(th,r) cbind(cx+r*cos(th),cy+r*sin(th))
 theta=ang(c(w$start,sum(w$len)))
 draw=function(cl,ri,ro){
  run=rle(cl);hi=cumsum(run$lengths);lo=c(1,head(hi,-1)+1)
  for(j in seq_along(hi)){
   th=theta[lo[j]:(hi[j]+1)]
   polygon(rbind(arc(th,ro),arc(rev(th),ri)),border=NA,col=run$values[j])
  }
 }
 cp=colorRamp(c('#F2CC82','#C2C79F','#78B5AA','#338E91','#105D68'),space='Lab')
 paint=function(v){
  stopifnot(all(is.finite(v)),all(v>=75&v<=100))
  rgb(cp((v-75)/25),maxColorValue=255)
 }
 called=read.delim(file.path(dest,'Window-bases.tsv'),check.names=FALSE)
 ident=read.delim(file.path(dest,'Window-identity.tsv'),check.names=FALSE)
 stopifnot(identical(called$start,w$start),identical(ident$start,w$start),identical(ident$ct,w$ct))
 partial='#D9D6DF'; none='#FFFFFF'
 paintCalls=function(x,n,val){
  ok=x>=0
  stopifnot(all(ok==((n>0)&(2*n>=called$callable))),all(ok==!is.na(val)),max(abs(x[ok]-val[ok]))<1e-5)
  cc=ifelse(n==0,none,partial)
  cc[ok]=paint(val[ok]);cc
 }
 ranked=read.delim(file.path(dest,'Ring-order.tsv'),check.names=FALSE)
 orderD=ab$tax$tip[1:19]
 stopifnot(identical(ranked$MAG,orderD),identical(tips[ranked$original_tree_row],orderD),
    identical(ranked$rank_from_inside,1:19),identical(ranked$tree_row,1:19))
 for(j in 1:19){
  k=orderD[j]
  ri=106+(j-1)*5.69
  draw(paintCalls(w[[k]],called[[k]],ident[[k]]),ri,ri+if(variant=="tree" && j%in%c(2,14,15))4.1 else 5.52)
 }
 draw(paintCalls(u93$bin_93,called$bin_93,ident$bin_93),216.8,227)
 # Anchor the label to the rim of the outer track. The ring colour denotes nucleotide identity.
 q=arc(ang(0),222)[1,]
 lines(c(q[1],q[1]+11,675),c(q[2],1111,1111),col='#A23A1C',lwd=.78)
 dot(q[1],q[2],'#AC401E',3,'white',.55)
 glyph(683,1111,'bin_93','#AC401E',0,.92,2)
 fam=colorRamp(c('#FFF2C8','#E8AB57','#913B12'),space='Lab')
 gc=rgb(fam(g$modern/19),maxColorValue=255)
 for(j in seq_len(nrow(g))){
 th=ang(c(g$from[j],g$to[j]))
 polygon(rbind(arc(th,102),arc(rev(th),86)),border=NA,col=gc[j])
 }
 # Outer track uses all 328,837 comparable amino-acid positions once.
 stopifnot(all(st$nonsyn<=st$comparable),sum(st$nonsyn)==12724,sum(st$comparable)==328837)
 has=st$comparable>0
 count=st$nonsyn
 ix=which(count>0)
 stopifnot(sum(has)==2678,length(ix)==2137,max(count)==49,all(count==st$shared.variable+st$no.modern.match))
 draw(ifelse(has,'#BCD2DF','#FFFFFF'),229,230.5)
 th=ang(w$start[ix]+.5*w$len[ix])
 p=arc(th,230.5);q=arc(th,230.5+.63*count[ix])
 # Draw independent, square-ended segments on a common zero baseline.
 segments(p[,1],p[,2],q[,1],q[,2],col='#215E88',lwd=.78,lend='butt')
 stopifnot(all(230.5+.63*count[st$no.modern.match>0]<252))
 focus=st$no.modern.match>0
 stopifnot(sum(focus)==67,sum(st$no.modern.match)==220)
 theta0=ang(w$start[focus]+w$len[focus]*.5)
 pin=arc(theta0,252);pout=arc(theta0,262)
 L(pin[,1],pin[,2],pout[,1],pout[,2],'#B81939',1.14)
 for(id in c('Mtr','TyrRS','MCM')){
  k=which(g$model==id)
  mid=ang(mean(range(c(g$from[k],g$to[k]))))
  co=switch(id,Mtr='#306590',TyrRS='#387765',MCM='#795C8B')
  a0=arc(mid,266)[1,];b0=arc(mid,278)[1,]
  v=switch(id,Mtr=c(335,951),TyrRS=c(917,990),MCM=c(914,758))
  cv=seq(0,1,length.out=70)
  M=cbind((1-cv)^3,3*cv*(1-cv)^2,3*cv^2*(1-cv),cv^3)%*%rbind(a0,b0+.9*(b0-a0),v+c(if(id=="Mtr")38 else -42,0),v)
  lines(M,col='white',lwd=2.7);lines(M,col=co,lwd=.76)
  dot(a0[1],a0[2],co,3.1,'white',.55)
 }
 cov=read.delim(file.path(dest,'Comparison-coverage.tsv'))
 pan=read.delim(file.path(dest,'Panel-breadth.tsv'))
 stopifnot(identical(as.character(cov$MAG[1:19]),tips),abs(mean(cov$pct_identity[1:19])-mean(ids$NUCmer_identity))<1e-6,
    pan$minimum_modern_MAGs[1]==1,pan$bin32_bases[1]==1649073)
 glyph(cx,cy+13,sprintf('%.2f%%',mean(ids$NUCmer_identity)),ink,.5,1.9,2)
 glyph(cx,cy-14,'Mean nucleotide',muted,.5,.90)
 glyph(cx,cy-32,'identity',muted,.5,.90)
 grad=function(x,y,w,cols,at,labs){
  n=length(cols);boxx(x+(0:(n-1))*w/n,y,w/n+.5,10,cols)
  L(x+at*w,y,x+at*w,y-4,muted,.65);glyph(x+at*w,y-17,labs,ink,.5,.81)
 }
 sc=seq(0,1,length.out=320);lev=seq(75,100,by=5)
 glyph(24,582,'Genome comparison',ink,0,.92,2)
 L(190,582,961,582,'#CDCEC7',.65)
 glyph(986,582,'Protein structures',ink,0,.92,2)
 L(1130,582,1176,582,'#CDCEC7',.65)
 glyph(136,558,'Window identity to bin_32 (%)',ink,.5,.82)
 grad(37,532,198,paint(75+25*sc),(lev-75)/25,lev)
 glyph(383,558,'Modern MAGs per gene cluster',ink,.5,.82)
 grad(287,532,192,rgb(fam(sc),maxColorValue=255),c(0,10,19)/19,c(0,10,19))
 glyph(642,558,'Variable amino acid sites per window',ink,.5,.82)
 for(i in 1:3){
  x=c(529,566,608)[i];value=c(5,20,40)[i]
  segments(x,519,x,519+.63*value,col='#215E88',lwd=1.5,lend='butt')
  glyph(x+7,526,value,ink,0,.81)
 }
 L(650,519,650,541,'#B81939',1.6)
 glyph(659,530,'No modern match',ink,0,.80)
 rect(798,549,812,561,border=NA,col=partial)
 glyph(820,555,'<50% aligned',ink,0,.82)
 rect(798,521,812,533,border='#929A9A',lwd=.65,col=none)
 glyph(820,527,'No aligned bases',ink,0,.82)
 boxx(986,551,14,8,'#170E40')
 glyph(1008,555,'Variable residue',ink,0,.82)
 boxx(986,523,14,8,'#B7BCBB')
 glyph(1008,527,'Residue not compared',ink,0,.82)
}
panelD=function(){
 tag(14,1131,'D')
 ring()
 x=177; xr=1030
 caption(x,1126,'Mtr complex',ink,'37 / 1,421')
 glyph(x,1101,'Methanogenesis | methyl transfer',muted,.5,.87)
 caption(xr,1126,'TyrRS',ink,'21 / 331')
 glyph(xr,1101,'Translation | tRNA charging',muted,.5,.88)
 showMono('TyrRS',xr,980,220,213)
 showMono('MCM',xr,753,223,196)
 caption(xr,635,'MCM',ink,'4 / 664')
 glyph(xr,612,'DNA replication | helicase',muted,.5,.88)
 invisible(image8('Mtr8',x,872,333,3.55))


}
