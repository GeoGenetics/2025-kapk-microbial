full=ab$rdA('node-ages-Ma.tsv')
stopifnot(nrow(full)==43,full$left[43]==41,full$right[43]==42,full$label[42]=='outgroup_GCA963719035',sum(full$left==0)==22)
rootStem=function(){
 x=252-full$median[41]*55;y=1023+ab$nodesA$Y[41]
 # Schematic basal split. Both branches break before the dated ingroup.
 y1=y+106;col='#464C4D'
 L(11,y,20,y,col,.93);L(28,y,x,y,col,.93)
 for(i in c(21.8,26.2))L(i-1.6,y-4,i+1.6,y+4,col,.84)
 L(11,y,11,y+17,col,.93);L(11,y+25,11,y1,col,.93)
 for(i in c(18.8,23.2))L(7,y+i-1.6,15,y+i+1.6,col,.84)
 dot(11,y1,'white',3.3,col,.96)
 glyph(22,y+66,'Outgroup',col,.5,.82,2,srt=90)
}
whole=function(){
 cairo_pdf('Section5-full-tree.pdf',width=180/25.4,height=103/25.4,pointsize=7,family='Arial',bg='white')
 par(mar=rep(0,4),xaxs='i',yaxs='i',xpd=NA);plot.new();plot.window(xlim=c(0,1200),ylim=c(0,687))
 tips=which(full$left==0);y=numeric(43);y[tips]=seq(654,87,length.out=22)
 labels=c(ab$tax$tip,'GCA_963719035 (outgroup)')
 co=c(ab$tax$co,'#454847')
 xx=function(v)920-v*21
 x=xx(full$median)
 for(j in seq(0,40,5)){
  L(xx(j),63,xx(j),668,'#E7E8E6',.72);glyph(xx(j),49,j,muted,.5,.88)
 }
 glyph(500,17,'Conditional time (Ma)',ink,.5,1)
 for(i in which(full$left>0)){
  ch=c(full$left[i],full$right[i]);y[i]=mean(y[ch])
  L(x[i],y[ch[1]],x[i],y[ch[2]],ink,.9)
  L(x[i],y[ch],x[ch],y[ch],ink,.95)
 }
 for(i in seq_along(tips)){
  j=tips[i]
  if(i==20){
   L(xx(full$hi[j]),y[j],xx(full$lo[j]),y[j],'#EBC2B6',4.5)
  }
  if(i%in%20:21)segments(x[j],y[j],xx(0),y[j],lty=3,col=co[i],lwd=.78)
  if(i==21)rect(x[j]-4,y[j]-4,x[j]+4,y[j]+4,col=co[i],border=NA) else dot(x[j],y[j],co[i],3.7,'white',.48)
  glyph(935,y[j],labels[i],co[i],0,.94,2)
 }
 dev.off()
}
