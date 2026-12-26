read=function(f)read.delim(paste0(f,'.tsv'),quote='',check.names=FALSE,stringsAsFactors=FALSE)
ink='#252728';muted='#505351';line='#D4D3CD';lite='#E9E8E3';petrol='#056960';teal='#55633A';blue='#285882';orange='#B54523';verm='#DD4823';violet='#785072';pale='#EEF3F4';pink='#E98946'
Tt=function(x,y,t,col=ink,a=0,s=1,b=1,...)text(x,y,t,col=col,adj=c(a,.5),cex=max(.8,s),font=b,...)
L=function(x,y,w,h,co=line,l=1,...)segments(x,y,w,h,col=co,lwd=l,lend=1,...)
boxx=function(x,y,w,h,co)rect(x,y,x+w,y+h,border=NA,col=co)
dot=function(x,y,co,r=4,edge=NA,lw=1)symbols(x,y,circles=rep(r,length.out=length(x)),inches=FALSE,add=TRUE,bg=co,fg=edge,lwd=lw)
titleP=function(x,y,l,t=''){Tt(x,y,l,ink,0,1.51,2);Tt(x+28,y,t,ink,0,1.075,2)}
