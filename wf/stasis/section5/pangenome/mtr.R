# Extended Data Fig. 11. The counts at right come from separate codon alignments.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
read <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
edges <- read(file.path(args[1], "mtr-support.tsv"))
ref <- subset(read(file.path(args[1], "mtr-edges.tsv")), tip == "bin_32")
sites <- read(args[2])
ord <- strsplit("EDCBAFGH", "")[[1]]
sites <- sites[match(ord, sites$subunit), ]
stopifnot(identical(sites$subunit, ord), sum(sites$compared) == 1421,
          sum(sites$synonymous_only) == 120, sum(sites$amino_acid_variable) == 37)
pair <- paste0(head(ord, -1), tail(ord, -1))
id <- paste0(edges$source, edges$target)
stopifnot(all(pair %in% paste0(ref$source, ref$target)), setequal(id, c(pair, "AG")))
sizes <- edges$genomes[match(pair, id)]
pdf(args[3], width = 510/72, height = 88/72, family = "Helvetica", useDingbats = FALSE)
par(cex = .55, mar = rep(0,4), xaxs = "i", yaxs = "i", lend = "butt")
plot.new()
plot.window(c(0,1200),c(0,207))
ink <- "#22282A"
blue <- "#245879"
muted <- "#495954"
text(c(82,281),180,c("bin_32","Modern MAGs"),col=c(blue,muted),font=2)
segments(c(9,132),180,c(48,178),180,col=c(blue,"#869489"),lwd=c(1.3,2.4))
xx <- seq(42,602,length.out=8)
for (i in seq_along(pair)) {
  segments(xx[i],91,xx[i+1],91,col=blue,lwd=1.3)
  segments(xx[i],81,xx[i+1],81,col="#869489",lwd=sizes[i]*.26)
  text(mean(xx[i:(i+1)]),43,sizes[i],col=muted)
}
t <- seq(0,1,length.out=101)
lines(xx[5]+(xx[7]-xx[5])*t,102+134*t*(1-t),col=muted,lwd=.8)
text(xx[6],151,edges$genomes[id=="AG"],col=muted)
for (i in seq_along(ord)) {
  colour <- switch(ord[i], C="#C7DCEB",E="#E9DAB9",H="#DFD3E5",A="#D2E5DB","#E7EAE7")
  polygon(xx[i]+c(-31,20,31,20,-31),86+c(-15,-15,0,15,15),
          col=colour,border="#525854",lwd=.65)
  text(xx[i]-3,86,paste0("Mtr",ord[i]),col=ink,cex=.91,font=2)
}
segments(651,16,651,190,col="#B5BFBA",lwd=.5)
xx <- seq(850,1167,length.out=8)
text(xx,169,ord,col=ink,font=2,cex=.87)
text(668,169,"Mtr subunit",adj=c(0,.5),cex=.88,font=2,col=ink)
segments(667,146,1192,146,col="#B5BFBA",lwd=.5)
text(668,c(121,82,43),c("Compared codons","Synonymous only","Amino acid variable"),
     adj=c(0,.5),cex=.96,col=ink)
text(xx,121,sites$compared,col=ink)
text(xx,82,sites$synonymous_only,col=muted)
text(xx,43,sites$amino_acid_variable,col=blue,font=2)
invisible(dev.off())
