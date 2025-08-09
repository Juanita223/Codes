
library(ggpubr)           
inputFile="input.txt"      
outFile="boxplot.pdf"      

rt=read.table(inputFile,sep="\t",header=T,check.names=F)
x=colnames(rt)[2]
y=colnames(rt)[4]


group=levels(factor(rt$Group))
rt$Group=factor(rt$Group, levels=group)
comp=combn(group,2)
my_comparisons=list()
for(i in 1:ncol(comp)){my_comparisons[[i]]<-comp[,i]}

boxplot=ggboxplot(rt, x="Group", y="cg03085377", color="Group",
		          xlab=x,
		          ylab=y,
		          legend.title=x,
		          add = "jitter")+ 
	    stat_compare_means(comparisons = my_comparisons)


pdf(file=outFile, width=5.5, height=5)
print(boxplot)
dev.off()
