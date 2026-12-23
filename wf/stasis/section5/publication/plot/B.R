siteB=rdA('map-sites.tsv')
coastB=rdA('coast.tsv')
keyB=strsplit(siteB$genomes,',',fixed=TRUE)
rowB=vapply(tax$genome,function(g){
 j=which(vapply(keyB,function(v)g%in%v,logical(1)))
 stopifnot(length(j)==1);j
},integer(1))
stopifnot(length(unique(rowB))==11, sum(siteB$n_runs)==24,all(siteB$lat>=24 & siteB$lat<=90))
# Logan runs from other samples shown in Supplementary Table 32 (made by logan_sites.py).
loganB=rdA('logan-sites.tsv')
stopifnot(sum(loganB$runs)==115,sum(loganB$samples)==101,nrow(loganB)==36)

panelB=function(dx=0,dy=0){
 cx=737+dx;cy=236+dy;r=144;rad=pi/180
 # North polar azimuthal equidistant. From the central meridian, east is to the right.
 proj=function(lon,lat){
  h=(lon+74)*rad;d=r*(90-lat)/66
  cbind(cx+d*sin(h),cy-d*cos(h))
 }
 circ=function(x,y,R,bg,fg=NA,lw=.6)symbols(x,y,circles=rep(R,length.out=length(x)),inches=FALSE,add=TRUE,bg=bg,fg=fg,lwd=lw)
 circ(cx,cy,r,'#FAFAF8')
 for(lat in c(30,50,70))lines(proj(-180:180,lat),col='#DFE3DF',lwd=.48)
 t=proj(seq(-180,150,30),24)
 segments(cx,cy,t[,1],t[,2],col='#DFE3DF',lwd=.48)
 polygon(proj(coastB$x,pmax(coastB$y,24)),col='#CECEC4',border='#FAFAF8',lwd=.36)
 circ(cx,cy,r,NA,'#9CA29E',.8)
 coords=proj(siteB$lon,siteB$lat)
 cc=coords[rowB,,drop=FALSE]
 getcol=function(i)geocol[tax$region[i]]
 for(i in c(which(tax$region=='Alaska'),which(tax$region!='Alaska'))){
   a=seq(0,1,length.out=180);u=1-a
   x0=dx+ifelse(i==20,560,552);y0=dy+tax$y[i]
   x=a^3*cc[i,1]+3*a^2*u*(cx-r+25)+3*a*u^2*(cx-r+1)+u^3*x0
   y=(a^3+3*a^2*u)*cc[i,2]+(3*a*u^2+u^3)*y0
   if(i>19){x=u^3*x0+3*a*u^2*(cx-r+10)+3*a^2*u*(cx-5)+a^3*cc[i,1];y=u^3*y0+3*a*u^2*y0+3*a^2*u*(cy-16)+a^3*cc[i,2]}
   col=if(i>19)kcols[i-19] else getcol(i)
   lines(x,y,col=adjustcolor(col,alpha.f=if(i>19).78 else if(tax$region[i]=='Alaska').42 else .65),lwd=if(i>19).88 else .76)
 }
 # Logan sites, drawn before the MAG sites so these stay on top.
 lg=proj(loganB$lon,loganB$lat)
 circ(lg[,1],lg[,2],4,adjustcolor('#FAFAF8',.85),'#616864',.94)
 # An outer ring marks MAG sites with Logan runs at the same coordinates.
 hits=siteB$n_runs>0
 for(j in unique(rowB)){
   ix=which(rowB==j)[1]
   if(hits[j])circ(coords[j,1],coords[j,2],7.3,'#FAFAF8','#616864',.84)
   circ(coords[j,1],coords[j,2],5,getcol(ix),'white',.76)
 }
 text(dx+578,dy+427,'B',col='black',adj=c(0,.5),cex=2,font=2)
 label=function(x,y,t)text(cx+x,cy+y,t,col='#242628',adj=c(.5,.5),cex=.84,font=2)
 label(19.9,95,'Tibetan Plateau')
 label(-35,52,'Chersky')
 label(-48,-31,'Alaska')
 label(41,-58.2,'Kap København')
 k=cc[20,];segments(k[1]+1.5,k[2]-7,cx+40,cy-45,col='#605F55',lwd=.75)
 circ(dx+628,dy+42,5,'#57663F','white',.65)
 text(dx+640,dy+42,'MAG site',adj=c(0,.5),cex=.84,col='#242628')
 circ(dx+734,dy+42,4,NA,'#616864',.94)
 text(dx+746,dy+42,'Logan match',adj=c(0,.5),cex=.84,col='#242628')
}
