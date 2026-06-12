require('data.table')
require('ggplot2')
require('grid')


figure_3_A <- function() {
  pgs_data = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/prs_interaction/prs_burden_sig05.txt'

  a1 = read.table(pgs_data,header=T,sep='\t')
  a1.int = subset(a1,grepl('Interaction',Effect))
  a1.int$code = c("green4",
              "green4","red","blue",
              "green4")

  #a1$xaxis = c(0.10,1.20,
  #           2.35,3.35,4.35,5.35,6.35,
  #           7.35,8.35)
  a1.int$xaxis = c(0.50,
                   1.10,1.40,1.70,
                   2.5)
  p = ggplot(a1.int,aes(x=xaxis,y=Beta,group=Effect,color=code))+
    geom_point(position=position_dodge(0.2))+
    geom_errorbar(aes(ymin=Beta-SE,ymax=Beta+SE),width=0.05,size=0.8,position=position_dodge(0.2))+
    theme_classic()+
    labs(title=element_blank(),x="Cognitive Functioning Measures",y="Beta")+
    #scale_x_continuous(breaks=c(0.65,4.35,7.85), labels=c("FIT","NEDU","TDI"))+
    #xlim(0,3)+
    scale_x_continuous(breaks=c(0.50,1.5,2.5), labels=c("FIT","NEDU","TDI"),limits = c(0,3))+
    scale_y_continuous(limits=c(-0.7,1.5))+
    geom_vline(xintercept = c(1,2), linetype = "dashed", color="grey74")+
    scale_color_manual(values=c("green4"="green4","red"="red","blue"="blue"),
                       labels=c("PGS","PTVs","Interaction: PGS \u00D7 Missense"),
                       breaks=c("green4","red","blue"))+
    #ggtitle("Joint Model of PGS, PTVs, Missense and their Interaction")+
    #theme_update(legend.position='bottom')+
    #scale_fill_manual("Effects",values=c("blue","red"),labels=c("Main","Interaction"))+
    theme(legend.title = element_blank())+
    theme(legend.direction = "horizontal",legend.position="bottom",legend.location="plot")+
    theme(
          axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
          axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
          axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",color="black", margin=margin(t=10,b=5)), 
          axis.title.y = element_text(size = 20,hjust=0.5,face="bold",color="black", margin=margin(t=10,b=5)),
          text=element_text(size=14,face="bold"),
          plot.title=element_text(size=24,hjust=0.5,face="bold"))

  print(p)
  ggsave(plot=p,file=paste0("/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/Figure3A_prs_int.png"),dpi=300,width=8,height=6)
  }

figure_3_B <- function() {
  pgs_data = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/prs_interaction/pgs_quantile_int.csv'
  
  a1 = read.table(pgs_data,header=T,sep=',')
  a1 = subset(a1,Pvalue <=0.05)
  a1$code = c("green4","red","blue",
              "green4","blue",
              "green4","red4","dodgerblue",
              "red4","dodgerblue")
  p.wid = 0.05
  #### FIT ####
  a1.fit = subset(a1,CT=='FIT' & Pvalue<=0.05)
  a1.fit$xaxis = c(1.10,1.40,1.70)
  p.fit = ggplot(a1.fit,aes(x=xaxis,y=Beta,group=Quantile,color=code))+
    geom_point()+
    geom_errorbar(aes(ymin=Beta-SE,ymax=Beta+SE),width=p.wid,size=0.8,position=position_dodge(0.03))+
    labs(x="EA-PGS Quantiles",y="FIT")+
    scale_x_continuous(breaks=c(0.5,1.5,2.5),limits=c(0,3), labels=c("0-20%","60-80%","80-100%"))+
    scale_y_continuous(limits=c(-2.9,1.5),labels = scales::number_format(accuracy = 0.1))+
    geom_vline(xintercept = c(1,2), linetype = "dashed", color="grey74")+
    scale_color_manual(values=c("green4"="green4","red"="red","red4"="red4","blue"="blue","dodgerblue"="dodgerblue"),
                       labels=c("PGS","PTV & DMV","DMVs","Interaction: PGS \u00D7 (PTVs & DMVs)"),
                       breaks=c("green4","red","red4","blue","dodgerblue"))+
    #scale_color_manual(values=c("blue4"="blue4","deeppink4"="deeppink4","green4"="green4"),labels=c("PGS","PTVs/DMVs","Interaction"))+
    #scale_fill_hue(labels=c("Interaction","PTVs/DMVs","PGS"))+
    ggtitle("PGS, PTVs & Missense, PGS \u00D7 (PTVs & Missense)")+
    theme_classic()+
    theme(legend.title = element_blank())+
    
    theme(legend.direction = "horizontal",legend.position="bottom",legend.location="plot")+
    theme(axis.title.x = element_text(size = 20,vjust=-1.0,face="bold"), 
          axis.title.y = element_text(size = 16,hjust=0.5,face="bold"),
          text=element_text(size=14,face="bold"),
          plot.title=element_text(size=10,hjust=0.5,face="bold"))
    #scale_fill_discrete(labels=c("Interaction","PTVs/Missense (DMVs)","PGS"))
  print(p.fit)
  
  ###### NEDU - 1 ######
  a1.nedu.1 = subset(a1,CT=='NEDU' & Quantile==1 & Pvalue<=0.05)
  a1.nedu.1$xaxis = c(0.10,0.40,0.70)
  p.nedu.1 = ggplot(a1.nedu.1,aes(x=xaxis,y=Beta,group=Quantile,color=code))+
    geom_point()+
    geom_errorbar(aes(ymin=Beta-SE,ymax=Beta+SE),width=p.wid,size=0.8,position=position_dodge(0.03))+
    labs(y="NEDU")+
    scale_x_continuous(breaks=c(0.5,1.5,2.5),limits=c(0,3), labels=c("0-20%","60-80%","80-100%"))+
    scale_y_continuous(limits=c(-0.6,1))+
    geom_vline(xintercept = c(1,2), linetype = "dashed", color="grey74")+
    scale_color_manual(values=c("green4"="green4","red"="red","dodgerblue"="dodgerblue"),
                       labels=c("PGS","PTV/DMV","Interaction"),
                       breaks=c("green4","red","dodgerblue"))+
    ggtitle("PGS, Missense, PGS \u00D7 Missense")+
    theme_classic()+
    theme(legend.title = element_blank())+
    theme(legend.direction = "horizontal",legend.position="none",legend.location="plot")+
    theme(axis.title.x = element_text(size = 20,vjust=-1.0,face="bold"), 
          axis.title.y = element_text(size = 16,hjust=0.5,face="bold"),
          text=element_text(size=14,face="bold"),
          plot.title=element_text(size=12,hjust=0.5,face="bold"))+
    theme(axis.title.x = element_blank(),axis.ticks.x = element_blank())
  print(p.nedu.1)
  
  ##### NEDU - 2 #########

  a1.nedu.5 = subset(a1,CT=='NEDU' & Quantile==5 & Pvalue<=0.05)
  a1.nedu.5$xaxis = c(2.10,2.70)
  p.nedu.5 = ggplot(a1.nedu.5,aes(x=xaxis,y=Beta,group=Quantile,color=code))+
    geom_point()+
    geom_errorbar(aes(ymin=Beta-SE,ymax=Beta+SE),width=p.wid,size=0.8,position=position_dodge(0.03))+
    labs(y="NEDU")+
    scale_y_continuous(limits=c(-0.60,1))+
    scale_x_continuous(breaks=c(0.5,1.5,2.5),limits=c(0,3), labels=c("0-20%","60-80%","80-100%"))+
    geom_vline(xintercept = c(1,2), linetype = "dashed", color="grey74")+
    scale_color_manual(values=c("green4"="green4","red"="red","dodgerblue"="dodgerblue"),
                       labels=c("PGS","PTV/DMV","Interaction"),
                       breaks=c("green4","red","dodgerblue"))+
    ggtitle("PGS, PTVs & Missense, Interaction: PGS \u00D7 (PTVs & Missense)")+
    theme_classic()+
    theme(legend.title = element_blank())+
    theme(legend.direction = "horizontal",legend.position="none",legend.location="plot")+
    theme(axis.title.x = element_text(size = 20,vjust=-1.0,face="bold"), 
          axis.title.y = element_text(size = 16,hjust=0.5,face="bold"),
          text=element_text(size=14,face="bold"),
          plot.title=element_text(size=12,hjust=0.5,face="bold"))+
    theme(axis.title.x = element_blank(),axis.ticks.x = element_blank())
  print(p.nedu.5)
  
  ##### TDI ######
  
  a1.tdi = subset(a1,CT=='TDI' & Pvalue<0.05)
  a1.tdi$xaxis = c(2.40,2.70)
  p.tdi.5 = ggplot(a1.tdi,aes(x=xaxis,y=Beta,group=Quantile,color=code))+
    geom_point()+
    geom_errorbar(aes(ymin=Beta-SE,ymax=Beta+SE),width=p.wid,size=0.8,position=position_dodge(0.03))+
    labs(y="TDI")+
    scale_x_continuous(breaks=c(0.5,1.5,2.5),limits=c(0,3), labels=c("0-20%","60-80%","80-100%"))+
    scale_y_continuous(limits=c(-0.50,1))+
    geom_vline(xintercept = c(1,2), linetype = "dashed", color="grey74")+
    scale_color_manual(values=c("green4"="green4","red"="red","dodgerblue"="dodgerblue"),
                       labels=c("PGS","PTV/DMV","Interaction"),
                       breaks=c("green4","red","dodgerblue"))+
    ggtitle("PGS, Missense, PGS \u00D7 Missense")+
    theme_classic()+
    theme(legend.title = element_blank())+
    theme(legend.direction = "horizontal",legend.position="none",legend.location="plot")+
    theme(axis.title.x = element_text(size = 20,vjust=-1.0,face="bold"), 
          axis.title.y = element_text(size = 16,hjust=0.5,face="bold"),
          text=element_text(size=14,face="bold"),
          plot.title=element_text(size=12,hjust=0.5,face="bold"))+
    theme(axis.title.x = element_blank(),axis.ticks.x = element_blank())
    print(p.tdi.5)
    
   #### combine 1 & 2 ####
   g1 = ggplotGrob(p.fit)
   g2 = ggplotGrob(p.nedu.1)
   g3 = ggplotGrob(p.nedu.5)
   g4 = ggplotGrob(p.tdi.5)
   g = rbind(g4,g3,g2,g1,size="first")
   g$widths = unit.pmax(g1$widths,g2$widths,g3$widths,g4$widths)

   grid.newpage()
   grid.draw(g)
   ggsave(g,file=paste0("/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/Figure3B_prs_int.png"),
          dpi=300,width=8,height=6)
}


a1.int <- data.frame(
  AnalysisType = c("PGS", "ptv_dmv", "ptv_dmv_pgs", "PGS", "ptv_dmv_pgs", "PGS", "DMV", "DMV_pgs", "DMV", "DMV_pgs"),
  Quantile = c(4, 4, 4, 5, 5, 1, 1, 1, 5, 5),
  CT = c("FIT", "FIT", "FIT", "NEDU", "NEDU", "NEDU", "NEDU", "NEDU", "TDI", "TDI"),
  Beta = c(0.28800, 0.81870, -1.90260, 0.46970, -0.37500, 0.47070, -0.06610, -0.17900, -0.17556, 0.31960),
  SE = c(0.0958, 0.4088, 0.9369, 0.0469, 0.1860, 0.4650, 0.0259, 0.0554, 0.0744, 0.1447),
  Pvalue = c(0.002675, 0.045250, 0.042300, 0.000000, 0.043520, 0.000000, 0.010800, 0.001256, 0.018300, 0.027200),
  code = c("green4", "red", "blue", "green4", "blue", "green4", "red4", "dodgerblue", "red4", "dodgerblue")
)

# Create a custom labeling function
a1.int$QuantileLabel <- with(a1.int, ifelse(CT == "FIT" & Quantile == 4, "60-80%",
                                            ifelse(Quantile == 1, "0-10%", 
                                                   ifelse(Quantile == 5, "80-100%", as.character(Quantile)))))

# Create the plot
p <- ggplot(a1.int, aes(x=factor(QuantileLabel), y=Beta, group=AnalysisType, color=code)) +
  geom_point(position=position_dodge(0.2)) +
  geom_errorbar(aes(ymin=Beta-SE, ymax=Beta+SE), width=0.1, size=0.8, position=position_dodge(0.2)) +
  theme_classic() +
  labs(x="EA-PGS Quantiles", y="Beta") +
  #facet_grid(.~CT,switch = "x")+
  facet_wrap(~ CT, scales = "free_x") +  # Separate plots for each CT (FIT, NEDU, TDI)
  scale_color_manual(values=c("green4"="green4", "red"="red","red4"="red4","dodgerblue"="dodgerblue","blue"="blue"),
                     labels=c("PGS","PTVs","Missense","Interaction: PGS \u00D7 (PTVs & Missense)"," Interaction: PGS \u00D7 Missense"),
                     breaks = c("green4","red","red4","dodgerblue","blue")
                     ) +
  scale_x_discrete() +
  geom_vline(data = subset(a1.int, CT == "NEDU" & Quantile %in% c(1, 5)),
             aes(xintercept = 1.5),  # Adjust position based on the factor level
             linetype = "dashed", color = "grey74") +
  
  theme(legend.title = element_blank()) +
  theme(legend.direction = "horizontal", legend.position="bottom") +
  theme(
    axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
    axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
    axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",color="black", margin=margin(t=10,b=5)), 
    axis.title.y = element_text(size = 20,hjust=0.5,face="bold",color="black", margin=margin(t=10,b=5)),
    text=element_text(size=14,face="bold"),
    plot.title=element_text(size=24,hjust=0.5,face="bold"))

# Print the plot
print(p)
ggsave(p,file=paste0("/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/Figure3B_prs_int.png"),dpi=300,width=9,height=6)


##### Venn Diagram ######

install.packages("ggVennDiagram")
library(ggVennDiagram)
library(ggplot2)
library(ggvenn)

# Define two sample gene lists
gene_list1 <- as.vector(read.table("/Users/ajaykumar/data/AI-CAN-UK/gene_list/dd_pa_mono_uniq.txt",header=F,sep='\t')$V1)
gene_list2 <- as.vector(read.table("/Users/ajaykumar/data/AI-CAN-UK/gene_list/carl_genes.txt",header=F,sep='\t')$V1)

x = list("ID genes (DDG2P & PanelApp)" = gene_list1, "DD genes: Kingdom et al (2024)" = gene_list2)
ggvenn(x,stroke_size=0.4)


venn_plot <- ggVennDiagram(x, category.names=c("Current Study","Kingdom et al (2024)"),label_alpha=0)+
  theme(legend.position="bottom")


print(venn_plot)

# Create a Venn diagram comparing the two lists
venn.plot <- venn.diagram(
  x = list(List1 = gene_list1, List2 = gene_list2),
  category.names = c("Gene List 1", "Gene List 2"),
  filename = NULL,
  fill = c("lightblue", "lightgreen"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.5,
  main = "Venn Diagram of Gene Lists",
  main.cex = 2
)
grid.draw(venn.plot)

