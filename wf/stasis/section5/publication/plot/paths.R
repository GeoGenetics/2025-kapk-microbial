# Paths represent individual modern assemblies, joined only across called sites.
pathColour='#567A77'
pathLwd=function(n).36+.38*n
regions=c('Tibetan Plateau','Chersky','Alaska')
regionCol=unname(ab$geocol[regions])
fontSoft='#4D5558'
shade='#E9EAE7'
dotR=function(n)1.91*sqrt(n)
panelE=function(){
 tag(14,513,'E')
 n=sum(w$aa);nv=sum(w$variable);prop=nv/n
 num=function(x)format(x,big.mark=',',scientific=FALSE)
 sites=read.delim(file.path(dest,'Figure-sites.tsv'),check.names=FALSE)
 stopifnot(n==328837,nv==12724,nrow(sites)==74)
 # The two categories span every position eligible for comparison.
 stopifnot(n-nv==316113,nv==12504+220,abs(prop-.038694)<.00001)
 x1=334;x2=983;cut=x2-(x2-x1)*prop
 glyph(62,512,paste(num(n),'amino acid sites'),ink,0,1.01,2)
 boxx(x1,502,cut-x1,20,'#DFE9E8')
 boxx(cut,502,x2-cut,20,'#215E88')
 glyph((x1+cut)/2,512,sprintf('%.2f%% invariant',100*(1-prop)),ink,.5,.95,2)
 glyph(x2+14,512,sprintf('%.2f%% variable',100*prop),'#215E88',0,.95,2)
 for(top in c(463,226)){
  first=top==463
  glyph(88,top-44,'bin_32',blue,1,.91,2)
  glyph(88,top-78,'Alternative','#784108',1,.81,2)
  for(j in 1:3)glyph(88,top-104-22*j,c('Tibet','Chersky','Alaska')[j],regionCol[j],1,.85,2)

 }
 L(24,237,1175,237,'#D6DAD9',.64)
 L(896,13,896,226,'#D6DAD9',.64)
 dot(922,216,'#EAF1F5',7,'#486E89',.7)
 glyph(936,216,'bin_32 residue',ink,0,.81)
 dot(1048,216,'#B52B3E',7)
 glyph(1062,216,'No modern match',ink,0,.81)
 dot(922,191,'#FFF0D6',7,'#AA6412',.7)
 glyph(936,191,'Alternative residue',ink,0,.81)
 polygon(922+c(-4.4,0,4.4),166+c(3.6,-3.6,3.6),col=ink,border=NA)
 glyph(936,166,'Modern residue on second 119_50 contig',ink,0,.8)
 glyph(913,129,'MAGs per link',fontSoft,0,.88,2)
 for(i in 1:3){
  n=c(1,10,19)[i];x=916+88*(i-1)
  L(x,102,x+31,102,pathColour,pathLwd(n))
  glyph(x+40,102,n,ink,0,.85)
 }
 glyph(913,62,'MAGs with alternative residue',fontSoft,0,.88,2)
 for(i in 1:4){
  x=918+(i-1)*70;n=c(0,1,5,15)[i]
  dot(x,32,if(n==0)'#BFC6C8' else muted,if(n==0)1.65 else dotR(n))
  glyph(x+15,32,n,ink,0,.85)
 }
 x0=111
 nsite=0;edgetotal=0
 for(k in c(paste0('Mtr',ord[ord!='G']),'TyrRS','aIF1A','MCM','Mch')){
  z=sites[sites$group==k&sites$different>0,];z=z[order(z$pos),]
  if(k=='TyrRS')x0=111
  top=if(startsWith(k,'Mtr'))463 else 226
  yy=top-c(44,78,99)
  x=x0+(if(top==463)27.1 else 19.8)*(seq_len(nrow(z))-1)
  nsite=nsite+nrow(z)
  if(!k%in%c('MtrE','TyrRS'))L(x0-ifelse(top==463,20.5,15.5),top-218,x0-ifelse(top==463,20.5,15.5),top-13,'#DBDDDB',.55)
  if(startsWith(k,'Mtr')){
   sc=subcols[substring(k,4)];L(min(x)-10,top-14,max(x)+10,top-14,sc,2)
  }
  if(!startsWith(k,'Mtr'))L(min(x)-10,top-14,max(x)+10,top-14,switch(k,TyrRS=subcols[['TyrRS']],aIF1A='#387765',MCM=subcols[['MCM']],Mch='#976025'),2)
  glyph(mean(x),top,k,ink,.5,.89,2)
  v=as.matrix(z[,tips])
  Y=matrix(NA_real_,nrow=nrow(z),ncol=19)
  lev=list()
  for(i in seq_len(nrow(z))){
   u=c(z$aa[i],sort(setdiff(unique(v[i,]),c(z$aa[i],'-'))))
   stopifnot(length(u)%in%2:3)
   lev[[i]]=u
   Y[i,]=yy[match(v[i,],u)]
  }
  for(i in seq_len(nrow(z)-1)){
   n=table(Y[i,],Y[i+1,]);edgetotal=edgetotal+sum(n)
   stopifnot(sum(n)==sum(v[i,]!='-' & v[i+1,]!='-'))
   for(from in rownames(n))for(to in colnames(n)){
    if(n[from,to]<1)next
    a1=as.numeric(from);a2=as.numeric(to)
    t0=seq(0,1,length.out=23)
    lines(x[i]+diff(x[i:(i+1)])*t0,a1+(a2-a1)*(3*t0^2-2*t0^3),lwd=pathLwd(n[from,to]),col=pathColour,lend=1)
   }
  }
  for(i in seq_len(nrow(z))){
   for(j in seq_along(lev[[i]])){
    y=yy[j];s=sum(Y[i,]==y,na.rm=TRUE)
    if(j==1 && !s)dot(x[i],y,'#B52B3E',8.55)
    if(s)dot(x[i],y,if(j==1)'#EAF1F5' else '#FFF0D6',8.4,if(j==1)'#486E89' else '#AA6412',.54)
    glyph(x[i],y,lev[[i]][j],if(j==1 && !s)'white' else if(j==1)blue else '#784108',.5,.82,2)
    if(j==1 && !s && k=='TyrRS'){
      stopifnot(z$pos[i] %in% c(298,309,331,339,341,342))
      polygon(x[i]+c(-3.2,0,3.2), y+c(17,11.8,17), col=ink, border=NA)
    }
   }
   for(j in 1:3){
    call=v[i,t$region==regions[j]];n=sum(call!='-'&call!=z$aa[i]);y=top-104-22*j
    stopifnot(any(call!='-'))
    if(n>0)dot(x[i],y,regionCol[j],dotR(n)) else dot(x[i],y,'#BFC6C8',1.65)
   }
   glyph(x[i],top-208,z$pos[i],fontSoft,.5,.78,1,srt=90)
  }
  stopifnot(max(x)<1174)
  x0=max(x)+if(top==463)41 else 31
 }
 stopifnot(nsite==74,edgetotal>0,max(x)<885)
}
panelF=function(){
 x=seq(261,1135,length.out=8)
 # Each mini table column shares the coordinate of its gene.
 L(27,139,52,139,blue,1.25)
 glyph(62,139,'bin_32',blue,0,.88,2)
 L(27,115,52,115,pathColour,3.8)
 glyph(62,115,'Modern MAGs',fontSoft,0,.88,2)
 for(i in 1:7){
  j=length(unique(adj$tip[adj$source==ord[i]&adj$target==ord[i+1]]))
  L(x[i],135,x[i+1],135,blue,1.3);L(x[i],126,x[i+1],126,pathColour,j*.27)
  glyph(mean(x[i:(i+1)]),111,j,fontSoft,.5,.84)
 }
 stopifnot(identical(adj$tip[adj$source=='A'&adj$target=='G'],'A14'))
 t0=seq(0,1,length.out=60)
 lines(x[5]+(x[7]-x[5])*t0,138+124*t0*(1-t0),col='#637972',lwd=.78)
 glyph(x[6],180,'1',fontSoft,.5,.83)
 L(25,96,1177,96,'#D5D9D7',.65)
 glyph(25,77,'Compared codons',ink,0,.86)
 glyph(25,50,'Synonymous only',ink,0,.86)
 glyph(25,23,'Amino acid variable',ink,0,.86)
 for(i in 1:8){
  cl=rgb(t((0.55*col2rgb(subcols[ord[i]])+.45*255)),maxColorValue=255)
  polygon(x[i]+c(-39,27,39,27,-39),131+c(-13,-13,0,13,13),col=cl,border='#56605F',lwd=.7)
  glyph(x[i]-2,131,paste0('Mtr',ord[i]),ink,.5,.91,2)
  s=sites[sites$sub==ord[i],];n=sum(s$different>0)
  pr=prot[prot$symbol==paste0('Mtr',ord[i]),]
  stopifnot(nrow(pr)==1,nrow(s)==pr$across,n==pr$vary,syn[i]==pr$syn_only)
  glyph(x[i],77,nrow(s),ink,.5,.87)
  glyph(x[i],50,syn[i],fontSoft,.5,.87)
  glyph(x[i],23,n,if(n>0)blue else fontSoft,.5,.94,2)
 }
}
