# Preserve the original four regional colours but give each a distinct geometry.
symbol_geo=function(x,y,k,r,col){
 if(k=='Alaska')symbols(x,y,circles=r,inches=FALSE,add=TRUE,bg=col,fg='white',lwd=.6)
 else{
  v=switch(k,'Tibetan Plateau'=c(90,210,330),'Chersky'=c(0,90,180,270),'Kap København'=c(45,135,225,315))*pi/180
  polygon(x+1.32*r*cos(v),y+1.32*r*sin(v),border='white',col=col,lwd=.55)
 }
}
# KapK tip symbols encode dating treatment and remain unchanged.
a0=deparse(body(panelA),width.cutoff=500)
ix=grep('pt\\(xx\\[ids',a0)
stopifnot(length(ix)==1)
a0[ix]='for (k in 1:19)symbol_geo(dx+xx[ids[k]],dy+tax$y[k],tax$region[k],3.9,tax$co[k])'
body(panelA)=parse(text=a0)[[1]]
b0=deparse(body(panelB),width.cutoff=500)
ix=grep('circ\\(coords\\[j, 1\\].*getcol',b0)
stopifnot(length(ix)==1)
b0[ix]='symbol_geo(coords[j,1],coords[j,2],tax$region[ix],4.8,getcol(ix))'
body(panelB)=parse(text=b0)[[1]]
