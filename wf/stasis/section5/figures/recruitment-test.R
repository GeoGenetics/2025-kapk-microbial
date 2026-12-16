#!/usr/bin/env Rscript
# Records for the private supplement. Run from the figure package directory.
root <- 'extension/tables/'
getTable <- function(n) read.delim(paste0(root,n,'.tsv'),check.names=FALSE)
quality <- read.delim('extension/data/comparison.tsv')
write.table(quality[,1:11],paste0(root,'quality.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
sumtab <- getTable('sensitivity')
refs <- getTable('references')
omit <- getTable('omit-one')
drop <- getTable('column-changes')
candidate <- getTable('added-contigs')
row.names(sumtab) <- sumtab$case
stopifnot(nrow(candidate)==574, sum(candidate$length)==414041,
 sum(candidate$supported)==sumtab['added_support','sites'],
 sum(candidate$differences)==sumtab['added_support','differences'],
 sum(candidate$transversions)==sumtab['added_support','transversions'],
 all(table(refs$case)==17),nrow(drop)==2219,!anyDuplicated(drop$column),
 sum(drop$bin32!=drop$long)==50, sum(drop$reason=='reciprocity')==2060,
 sum(drop$bin32!=drop$long & drop$reason=='reciprocity')==50,
 sum(drop$bin32!=drop$long & drop$contig%in%c('k119_151625','k119_149980'))==49)
for(g in unique(omit$case))stopifnot(sum(omit$case==g)==sumtab[g,'contigs'])
raw <- quality[quality$sequence=='raw',]
mask <- quality[quality$sequence=='callable',]
stopifnot(identical(raw$genome,mask$genome),all(raw$bp==mask$bp),all(raw$selected_model=='General'))
refs$per100kb <- with(refs,1e5*delta/positions)
refs$tv_per100kb <- with(refs,1e5*delta_tv/positions)
robust <- do.call(rbind,lapply(unique(omit$case),function(g){
 x <- refs[refs$case==g,]; y <- omit[omit$case==g,]
 data.frame(case=g,median_delta=median(x$per100kb),median_tv=median(x$tv_per100kb),
   omissions=nrow(y),smallest_median=min(y$median_delta),largest_median=max(y$median_delta),
   minimum_at=y$omitted[which.min(y$median_delta)],maximum_at=y$omitted[which.max(y$median_delta)],
   zero_or_negative=sum(y$median_delta<=0),min_closer_bin32=min(y$closer_bin32))
}))
row.names(robust) <- robust$case
stopifnot(sumtab['expanded_in_stable','closer_long']==11, sumtab['expanded_in_stable','sites']==50014,
 sumtab['expanded_in_stable','differences']==33, sumtab['outside_new_contig','differences']==88,
 sumtab['outside_failed_initial','differences']==117,
 setequal(omit$omitted[omit$case=="expanded_in_stable"&omit$median_delta>0],c("k119_184647","k119_231629")),
 sum(sumtab[grepl('^outside_',sumtab$case),'sites'])==sumtab['expanded_outside_stable','sites'],
 sum(sumtab[grepl('^outside_',sumtab$case),'differences'])==sumtab['expanded_outside_stable','differences'],
 robust['stable','zero_or_negative']==1,
 robust['stable','minimum_at']=='k119_91963',robust['expanded_support','min_closer_bin32']==17)
write.table(robust,paste0(root,'robustness.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
O <- '#9F4435';U <- '#347A8D';ink <- '#1F2223';faint <- '#DADDDC';gray <- '#526368'
lab <- function(x,y,s,size=7,cc=ink,adj=0,font=1)text(x,y,s,col=cc,cex=size/10,adj=c(adj,.5),font=font)
rule <- function(x,y,z,c=faint)segments(x,y,z,y,lwd=.55,col=c)
num <- function(v)format(v,big.mark=',',trim=TRUE,scientific=FALSE)
mark <- function(x,y,s)lab(x,y,s,10.5,font=2)
draw <- function(){
 par(mar=rep(0,4),xaxs='i',yaxs='i',xpd=NA)
 plot.new();plot.window(c(0,183),c(232,0))
 mark(1,4,'a')
 lab(9,4,'Assembly',7.3,font=2)
 lab(61,4,'Length (Mb)',7.3,font=2)
 lab(105,4,'Contigs',7.3,adj=1,font=2)
 lab(141,4,'Raw C / X (%)',7.2,adj=1,font=2)
 lab(179,4,'Masked C / X (%)',7.2,adj=1,font=2)
 rule(9,8,179)
 y <- c(14,22,30)
 lab(9,y,c('119_50 (bin_32)','Long pool (bin_93)','Expanded long pool'))
 showQ <- function(x)sprintf('%.2f / %.2f',x$selected_completeness_pct,x$contamination_pct)
 for(i in 1:4)lab(c(83,105,141,179)[i],y,list(sprintf('%.3f',raw$bp/1e6),num(raw$contigs),showQ(raw),showQ(mask))[[i]],7.2,adj=1)
 rule(9,34,179)
 lab(9,39,'CheckM2 estimates of completeness (C) and contamination (X)',6.8,gray)
 mark(1,48,'b')
 lab(9,48,'Original clock columns',7.3,font=2)
 lab(83,48,'Sites',7.3,adj=1,font=2);lab(108,48,'Differences',7.3,adj=1,font=2)
 lab(119,48,'Differences per kb',7.3,font=2)
 rule(9,52,179)
 g <- c('stable','lost_reciprocity','lost_panel','lost_call')
 z <- sumtab[g,];y <- c(58,65,72,79)
 lab(9,y,c('Unchanged','Reciprocal mapping changed','External panel changed','Long pool base masked'))
 lab(83,y,num(z$sites),adj=1);lab(108,y,z$differences,adj=1)
 v <- 1000*z$differences/z$sites
 for(j in 0:2)segments(119+20*j,54,119+20*j,82,col=faint,lwd=.5)
 segments(119,y,119+2*v,y,col=c(U,O,gray,gray),lwd=1.6)
 points(119+2*v,y,pch=16,cex=.65,col=c(U,O,gray,gray))
 lab(122+2*v,y,sprintf('%.2f',v),6.8)
 rule(119,83,169,gray);lab(119+20*0:2,86.5,c(0,10,20),6.6,adj=.5)
 # Same definition of difference, independent scales for the two site sets.
 block <- function(letter,y,rows,labels,ticks){
  mark(1,y,letter)
  lab(9,y,if(letter=='c')'Clock alignment' else 'Read-supported comparison',7.3,font=2)
  lab(75,y,'Sites',7.3,adj=1,font=2)
  lab(83,y,'Extra mismatches in Long pool per 100 kb',7.2,font=2)
  lab(179,y,'Median',7.2,adj=1,font=2)
  rule(9,y+3.6,179)
  pos <- function(x)83+75*(x-min(ticks))/diff(range(ticks))
  ys <- y+10+7.5*(seq_along(rows)-1);b <- max(ys)+4.5
  for(t in ticks)segments(pos(t),y+5,pos(t),b,col=if(t==0)gray else faint,lwd=if(t==0).85 else .45)
  for(i in seq_along(rows)){
   g <- rows[i];xy <- ys[i];v <- omit[omit$case==g,];z <- v$median_delta
   stopifnot(all(z>=min(ticks)&z<=max(ticks)))
   lab(9,xy,labels[i]);lab(75,xy,num(sumtab[g,'sites']),adj=1)
   segments(pos(min(z)),xy,pos(max(z)),xy,lwd=1,col=gray)
   points(pos(z),xy+.85*sin(seq_along(z)*2.39996),pch=16,cex=.31,col=adjustcolor(gray,.45))
   if(g=='stable')points(pos(z[z<=0]),xy,pch=16,cex=.65,col=O)
   mid <- robust[g,'median_delta']
   points(pos(mid),xy,pch=23,bg=U,col='white',lwd=.65,cex=1.04)
   lab(179,xy,sprintf('%.2f',mid),7.2,adj=1)
  }
  rule(83,b,158,gray);lab(pos(ticks),b+3.7,ticks,6.6,adj=.5)
 }
 block('c',96,c('clock','stable'),c('Original','Unchanged columns'),seq(-10,50,10))
 block('d',129,c('native_support','expanded_support','expanded_92','expanded_95','expanded_two_strong','expanded_omit'),
 c('Long pool (bin_93)','Expanded long pool','Additions with \u226592% identity','Additions with \u226595% identity','Two matches in \u22652 libraries','Omit k119_180625'),seq(150,275,25))
 points(11,189,pch=23,bg=U,col=U,cex=.67);lab(14,189,'All contigs',6.8)
 points(45,189,pch=16,col=gray,cex=.54);lab(48,189,'One contig omitted',6.8)
 points(92,189,pch=16,col=O,cex=.64);lab(95,189,'k119_91963 omitted from unchanged columns',6.8)
 mark(1,198,'e')
 lab(9,198,'Read-supported sites',7.3,font=2)
 cols <- c(80,104,126,147,179)
 for(i in 1:5)lab(cols[i],198,c('Sites','Differences','Identity (%)','Median','Closer to 119_50')[i],7.1,adj=1,font=2)
 rule(9,201.3,179)
 keys <- c('native_in_clock','native_outside_clock','expanded_in_stable','expanded_outside_stable')
 yl <- c(206,212.5,220.5,227)
 lab(9,yl,c('Native, in original alignment','Native, remaining sites','Expanded, in unchanged columns','Expanded, remaining sites'))
 rule(9,216.5,179)
 z <- sumtab[keys,];m <- robust[keys,'median_delta']
 lab(cols[1],yl,num(z$sites),adj=1);lab(cols[2],yl,z$differences,adj=1)
 lab(cols[3],yl,sprintf('%.3f',z$identity_pct),adj=1)
 lab(cols[4],yl,sprintf('%.2f',m),adj=1,cc=ifelse(m<0,O,ink))
 lab(cols[5],yl,paste0(z$closer_bin32,'/17'),adj=1)
}
for(type in c('pdf','svg')){
 fn <- if(type=='pdf') cairo_pdf else svg
 fn(paste0('S11.',type),width=183/25.4,height=232/25.4,pointsize=10)
 draw();invisible(dev.off())
}
# Compact source-data workbook for the supplement.
suppressPackageStartupMessages(library(openxlsx))
wb <- createWorkbook(creator='Kap Kobenhavn')
guide <- data.frame(Worksheet=c("Quality","Site counts","Modern references","Influence","Omissions","Changed sites","Candidates","Contigs"),
 Description=c("CheckM2 estimates for the raw, annotation and masked copies. Values in percent.",
 "Panel size and identity per analysis. The rows use different site sets.",
 "Long minus 119_50 mismatches to each modern genome. Only shared calls enter each contrast.",
 "Medians and ranges after removing one long contig. Values per 100,000 matched sites.",
 "All leave-one-contig-out comparisons. The median is taken over 17 genomes.",
 "Columns affected by reprojecting the expanded assembly. Positions in the native Long pool are one-based.",
 "All contigs added at the original 90% screen. Guide identity is a selection variable.",
 "Number of differences per contributing Long pool contig in each comparison."))
guide2 <- data.frame(Worksheet=c('clock','stable','lost_*','native_*','expanded_*','*_pair','*_panel','*_support','*_two','*_complete','expanded_92 / 95','expanded_omit','added_support','tv'),
 Description=c('Original 293,676-site clock alignment.','Original columns with identical sediment calls, coordinates and all external calls.',
 'Original columns lost through masking, changed reciprocal placement or external projection.',
 'Native bin_93.','Expanded candidate using the same projected reads.',
 'One-to-one reciprocal positions called in both sediment genomes.',
 'At least 15 of 18 external genomes have calls, including the outgroup in the denominator.',
 'Panel plus a strict majority and at least three matching observations for each sediment call.',
 'At least two long libraries with matching majority. A single observation can qualify here.','Require calls in all 18 external genomes and sediment read support.',
 'Filter original additions by guide identity, keeping the native contigs and holding alignments fixed.',
 'Omit k119_180625 from the expanded supported analysis.',
 'Contribution of recruited contigs to the expanded supported analysis.','Transversions only. Per-site quantities retain the callable denominator.'))
guide3 <- data.frame(Worksheet=c("native_in_clock","native_outside_clock","expanded_in_stable","expanded_outside_stable","native_failed_*","outside_*"),
 Description=c("Native supported sites in the original clock panel.","Remaining native supported sites.",
 "Expanded supported sites in the unchanged columns.","Remaining expanded supported sites.",
 "Native sites excluded at the initial or duplicate-marked stages of the clock screen.",
 "Partition of expanded supported sites outside the unchanged columns. See the accompanying methods."))
loss <- getTable('lost-with-read-support')
stopifnot(nrow(loss)==369, sum(loss$bin32!=loss$long)==10,
 sum(loss$bin32!=loss$long & loss$contig=='k119_151625')==4,
 sum(loss$bin32!=loss$long & loss$contig=='k119_149980')==6)
bridge <- merge(refs[refs$case=='native_in_clock',],refs[refs$case=='expanded_in_stable',],by='genome',suffixes=c('_before','_after'))
bridge <- with(bridge, data.frame(genome, sites_before=positions_before, sites_after=positions_after,
 lost_sites=positions_before-positions_after, delta_before, delta_after, delta_excluded=delta_before-delta_after))
stopifnot(all(bridge$delta_excluded>=4 & bridge$delta_excluded<=10),nrow(bridge)==17)
write.table(bridge,paste0(root,'overlap-shift.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
guide4 <- data.frame(Worksheet=c("Overlap change","Excluded overlap"),Description=c("Matched mismatch counts for the two overlap rows of panel e, before and after the coordinate check.",
 "All 369 sites absent after the check. The ten differences lie on two contigs."))
spectra <- getTable('substitutions')
stopifnot(all(spectra$CT_GA+spectra$TC_AG+spectra$transversions==spectra$differences),
 sumtab['expanded_two_strong','sites']==33074, sumtab['expanded_two_strong','differences']==122,
 sumtab['native_two_strong','sites']==27019, sumtab['native_two_strong','differences']==108,
 sumtab['expanded_two_strong','closer_bin32']==17, sumtab['native_two_strong','closer_bin32']==17)
guide5 <- data.frame(Worksheet=c('*_links','*_two_strong','Substitutions'),
 Description=c('Reciprocal links before checking the projection of bin_32. Pair rows exclude ambiguous projections.',
 'Panel d requires a strict matching majority with at least two matches in each of two or more long libraries.',
 'CT_GA and TC_AG compare bin_32 to the long sequence. This order does not establish mutation direction.'))
tabs <- list(Guide=rbind(guide,guide2,guide3,guide4,guide5),Substitutions=spectra,'Overlap change'=bridge,'Excluded overlap'=loss,Quality=getTable('quality'),'Site counts'=sumtab,
 'Modern references'=refs,Influence=robust,Omissions=omit,'Changed sites'=drop,Candidates=candidate,Contigs=getTable('contigs'))
hdr <- createStyle(fontColour='#FFFFFF',fgFill='#285563',textDecoration='bold',valign='center')
for(nm in names(tabs)){
 d <- tabs[[nm]];addWorksheet(wb,nm,gridLines=FALSE)
 writeData(wb,nm,d,headerStyle=hdr,withFilter=nm!='Guide');freezePane(wb,nm,firstRow=TRUE,firstCol=TRUE)
 setRowHeights(wb,nm,1,23)
 widths <- pmax(nchar(names(d))+5,15)
 widths[1] <- 32
 if(nm=='Guide')widths[2] <- 125
 if(nm%in%c('Modern references','Omissions','Changed sites','Contigs'))widths[2] <- 26
 setColWidths(wb,nm,seq_along(d),widths=widths)
}
saveWorkbook(wb,'S11-source-data.xlsx',overwrite=TRUE)
stopifnot(identical(names(tabs),getSheetNames('S11-source-data.xlsx')),
 nrow(read.xlsx('S11-source-data.xlsx',sheet='Omissions'))==nrow(omit),nrow(read.xlsx('S11-source-data.xlsx',sheet='Candidates'))==574)
