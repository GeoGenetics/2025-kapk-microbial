rdA=function(p)read.delim(p,quote='',check.names=FALSE,stringsAsFactors=FALSE)
tax=rdA('panel-A-tips.tsv')
nodesA=rdA('node-ages-Ma.tsv')[1:41,]
geocol=c('Alaska'='#57663F','Tibetan Plateau'='#7B5075','Chersky'='#147782','Kap København'='#AC3D1A')
kcols=c(bin_93='#B54523',bin_32='#285882')
tax$co=unname(geocol[tax$region])
tax$co[20:21]=kcols
nodesA$Y=0
ids=which(nodesA$left==0)
tax$y=seq(371,65,length.out=nrow(tax))
nodesA$Y[ids]=tax$y
for(i in which(nodesA$left>0))nodesA$Y[i]=mean(nodesA$Y[c(nodesA$left[i],nodesA$right[i])])
stopifnot(identical(nodesA$label[ids],tax$tree),!anyNA(tax),all(tax$contamination<=10),all(tax$completeness<=100),nodesA$median[ids[21]]==1.92)
panelA=function(dx=0,dy=0){
 ink='#242628';muted='#454844';light='#E8E8E3'
 txt=function(x,y,t,col=ink,a=0,s=.81,b=1)text(x+dx,y+dy,t,col=col,adj=c(a,.5),cex=s,font=b)
 ln=function(x,y,u,v,col=ink,l=1,...)segments(x+dx,y+dy,u+dx,v+dy,col=col,lwd=l,lend=1,...)
 bar=function(x,y,w,h,co)rect(x+dx,y+dy-h/2,x+w+dx,y+dy+h/2,col=co,border=NA)
 pt=function(x,y,col,r=3.9)symbols(x+dx,y+dy,circles=rep(r,length.out=length(x)),inches=FALSE,add=TRUE,bg=col,fg='white',lwd=.55)
 X=function(t)252-t*55
 txt(14,427,'A','black',0,2,2)
 yy=nodesA$Y;xx=X(nodesA$median)
 ln(X(0:4),51,X(0:4),378,light,.76)
 txt(X(0:4),38,0:4,muted,.5,.82)
 txt(142,16,'Conditional time (Ma)',ink,.5,.9)
 for(i in which(nodesA$left>0)){
  ch=c(nodesA$left[i],nodesA$right[i])
  ln(xx[i],yy[ch[1]],xx[i],yy[ch[2]],ink,.95)
  ln(xx[i],yy[ch],xx[ch],yy[ch],ink,1.05)
 }
 pt(xx[ids[1:19]],tax$y[1:19],tax$co[1:19])
 j=ids[20];h=ids[21]
 ln(xx[c(j,h)],yy[c(j,h)],X(0),yy[c(j,h)],kcols,.8,lty=3)
 interval=function(x1,x2,y,x){
  ln(x1,y,x2,y,adjustcolor(kcols[1],alpha.f=.36),5.5)
  pt(x,y,kcols[1],5)
 }
 interval(X(nodesA$hi[j]),X(nodesA$lo[j]),yy[j],xx[j])
 bar(xx[h]-4.5,yy[h],9,9,kcols[2])
 bar(24,395,9,9,kcols[2]);txt(40,395,'Fixed at 1.92 Ma')
 interval(174,199,395,186.5);txt(208,395,'95% HPD')
 txt(263,tax$y,tax$tip,tax$co,0,.82,2)
 for(i in 1:2){
  a=c(330,447)[i];wid=58
  u=if(i==1)tax$completeness else tax$contamination
  txt(a,395,c('Complete (%)','Contam. (%)')[i],ink,0,.82,2)
  bar(a,tax$y,wid,5.9,light)
  bar(a,tax$y,wid*u/c(100,10)[i],5.9,c('#777D73','#464A45')[i])
  txt(a+wid+41,tax$y,sprintf('%.2f',u),muted,1,.795)
  txt(a+wid+42,tax$y[20]+1,'†',ink,0,.78)
 }
 txt(440,16,'CheckM2',ink,.5,.9)
}
