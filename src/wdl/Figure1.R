require('ggplot2')

#------------------------------------------------------------------------------
# Description: Subroutine to generate the plots
#   (b) burden of the intolerant genes
#   (c) burden of the tolerant genes
#   Figure 1 of the manuscript
#
# Author: Ajay A. Kumar (aak@ebi.ac.uk)
#-------------------------------------------------------------------------------

plot_burden_intolerance <- function(reg_type) {
  
  #----------------------------------------
  # Subroutine to plot gene burden scores
  #----------------------------------------
  sum_burden_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/sum_burden/out_vars_0_05.txt'
  gene_burden_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/fdr/out_vars_0_05.txt'
  
  sum.df = read.table(sum_burden_file,sep='\t',header=T)
  gene.df = read.table(gene_burden_file,sep='\t',header=T)  
  #gene.df = sum.df
  
  for (cgt_type in factor(gene.df$cgt_imp_class)){
     
     if(cgt_type=="qualf"){
       gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("NEDU")
     }else if(cgt_type == "tmtA") {
       gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("TMT-A")
     }else if(cgt_type == "tmtB"){
       gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("TMT-B")
     }else{
       gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper(cgt_type)
     }
  }

  cgt_label = c("NEDU","FIT","DST","SDS","PMT","RTT","TMT-A","TMT-B","TDI")
  
  data_summary <- function(x) {
    m <- median(x)
    ymin <- m-sd(x)
    ymax <- m+sd(x)
    return(c(y=m,ymin=ymin,ymax=ymax))
  }
  
  #for (var_type in c("frame",""))
  gene.df.imp.frame = subset(gene.df,filt_imp_class=='impact'& var_imp_class=='frame')  
  gene.df.imp.miss = subset(gene.df,filt_imp_class=='impact'& var_imp_class=='miss')  
  gene.df.imp.syn = subset(gene.df,filt_imp_class=='impact'& var_imp_class=='syn')
  

  if (reg_type == 'glm') {
    p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='frame'),
             aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
    ggtitle("PTVs")+xlab("Beta Estimate")+
    #ylab("Cognitive Function Measures")+
    ylab("")+
    theme_classic()+
    geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
    scale_x_continuous(limits=c(-0.8,0.8))+ 
    scale_y_discrete(limits=cgt_label)+
    #stat_summary(fun.data=data_summary)+
    geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
    scale_fill_discrete(guide="none")+
    theme(
          axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
          axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
          axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
          axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
          text=element_text(size=20,face="bold",colour="black"),
          plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
          )
    
  print(p)
  ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/PTV_intol_glm.png",dpi=300,width=8,height=6)
  }else if (reg_type == 'lasso') {
    p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='frame'),
               aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("PTVs")+xlab("Beta Estimate (LASSO)")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      #theme_classic()+
      geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.5,0.5))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
      theme(
        axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
        axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
        axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
        axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
        text=element_text(size=20,face="bold",colour="black"),
        plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
      )
    
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/PTV_intol_lasso.png",dpi=300,width=8,height=6)
  }
    
  ####----- Missense Intolerant genes ######
  
  if(reg_type =='glm') {
  p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='miss'),
             aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
    ggtitle("Missense")+xlab("Beta Estimate")+
    #ylab("Cognitive Function Measures")+
    ylab("")+
    theme_classic()+
    geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
    scale_x_continuous(limits=c(-0.8,0.8))+ 
    scale_y_discrete(limits=cgt_label)+
    #stat_summary(fun.data=data_summary)+
    geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
    scale_fill_discrete(guide="none")+
    theme(
      axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
      axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
      axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
      axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
      text=element_text(size=20,face="bold",colour="black"),
      plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
    )
  print(p)
  ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/Miss_intol_glm.png",dpi=300,width=8,height=6)
  
  }else if(reg_type =='lasso'){
      p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='miss'),
               aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("Missense")+xlab("Beta Estimate (LASSO)")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.3,0.3))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
        theme(
          axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
          axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
          axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
          axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
          text=element_text(size=20,face="bold",colour="black"),
          plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
        )
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/Miss_intol_lasso.png",dpi=300,width=8,height=6)
  }
  ####----- Synonymous Intolerant genes ######
  
  if(reg_type == 'glm') {
  p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='syn'),
             aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
    ggtitle("Synonymous")+xlab("Beta Estimate")+
    #ylab("Cognitive Function Measures")+
    ylab("")+
    theme_classic()+
    geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
    scale_x_continuous(limits=c(-0.8,0.8))+ 
    scale_y_discrete(limits=cgt_label)+
    #stat_summary(fun.data=data_summary)+
    geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
    scale_fill_discrete(guide="none")+
    theme(
      axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
      axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
      axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
      axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
      text=element_text(size=20,face="bold",colour="black"),
      plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
    )
  print(p)
  #ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/Syn_intol_lasso.png")
  ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/Syn_intol_glm.png",dpi=300,width=8,height=6)
  }else if (reg_type == 'lasso') {
      p = ggplot(subset(gene.df,filt_imp_class=='impact'& var_imp_class=='syn'),
               aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("Synonymous")+xlab("Beta Estimate (LASSO)")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.5,0.5))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
        theme(
          axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
          axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
          axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
          axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
          text=element_text(size=20,face="bold",colour="black"),
          plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
        )
    print(p)
    
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/Syn_intol_lasso.png",dpi=300,width=8,height=6)
  }
}


plot_burden_tolerance <- function(reg_type) {
  
  #----------------------------------------
  # Subroutine to plot gene burden scores
  #----------------------------------------
  
  sum_burden_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/sum_burden/out_vars_0_05.txt'
  gene_burden_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/fdr/out_vars_0_05.txt'
  
  sum.df = read.table(sum_burden_file,sep='\t',header=T)
  gene.df = read.table(gene_burden_file,sep='\t',header=T)  
  
  for (cgt_type in factor(gene.df$cgt_imp_class)){
    
    if(cgt_type=="qualf"){
      gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("NEDU")
    }else if(cgt_type == "tmtA") {
      gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("TMT-A")
    }else if(cgt_type == "tmtB"){
      gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper("TMT-B")
    }else{
      gene.df$cgt_imp_class[gene.df$cgt_imp_class==cgt_type] = toupper(cgt_type)
    }
  }
  
  cgt_label = c("NEDU","FIT","DST","SDS","PMT","RTT","TMT-A","TMT-B","TDI")
  
  data_summary <- function(x) {
    m <- mean(x)
    ymin <- m-sd(x)
    ymax <- m+sd(x)
    return(c(y=m,ymin=ymin,ymax=ymax))
  }

  if (reg_type == 'glm') {
  p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='frame'),
             aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
    ggtitle("PTVs")+xlab("Beta Estimate")+
    ylab("Cognitive Function Measures")+
    ylab("")+
    theme_classic()+
    geom_violin(scale="count",width=1)+geom_boxplot(width=0.15,color="black",fill="white")+
    scale_x_continuous(limits=c(-0.8,0.8))+ 
    scale_y_discrete(limits=cgt_label)+
    #stat_summary(fun.data=data_summary)+
    geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
    scale_fill_discrete(guide="none")+
    theme(
      axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
      axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
      axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
      axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
      text=element_text(size=20,face="bold",colour="black"),
      plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
    )
  
  print(p)
  ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_PTV_tol_glm.png",dpi=300,width=8,height=6)
  }else if (reg_type == "lasso") {
    
      p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='frame'),
               aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("PTVs")+xlab("Beta Estimate (LASSO)")+
      ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=1)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.6,0.6))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
        theme(
          axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
          axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
          axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
          axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
          text=element_text(size=20,face="bold",colour="black"),
          plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
        )
    
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_PTV_tol_lasso.png",dpi=300,width=8,height=6)
  }
  
  ####----- Missense Intolerant genes ######
  
  if (reg_type =="lasso") {
    p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='miss'),
             aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
        ggtitle("Missense")+xlab("Beta Estimate (LASSO)")+
      ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
        geom_violin(scale="count",width=0.5)+geom_boxplot(width=0.15,color="black",fill="white")+
        scale_x_continuous(limits=c(-0.4,0.4))+ 
        scale_y_discrete(limits=cgt_label)+
        #stat_summary(fun.data=data_summary)+
        geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
        scale_fill_discrete(guide="none")+
      theme(
        axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
        axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
        axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
        axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
        text=element_text(size=20,face="bold",colour="black"),
        plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
      )
  
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_Miss_tol_lasso.png",dpi=300,width=8,height=6)
  }else if (reg_type=="glm"){
    
    p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='miss'),
               aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("Missense")+xlab("Beta Estimate")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=0.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.8,0.8))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
      theme(
        axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
        axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
        axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
        axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
        text=element_text(size=20,face="bold",colour="black"),
        plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
      )
    
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_Miss_tol_glm.png",dpi=300,width=8,height=6)
  }
  ####----- Synobymous Tolerant genes ######
  
  if (reg_type == "lasso") {
    p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='syn'),
             aes(Lasso.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("Synonymous")+xlab("Beta Estimate (LASSO)")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.4,0.4))+ 
      scale_y_discrete(limits=cgt_label)+
    #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
    #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
    #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
      theme(
        axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
        axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
        axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
        axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
        text=element_text(size=20,face="bold",colour="black"),
        plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
      )
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_Syn_tol_lasso.png",dpi=300,width=8,height=6)
  
  }else if (reg_type =="glm") {
    
    p = ggplot(subset(gene.df,filt_imp_class=='urv'& var_imp_class=='syn'),
               aes(GLM.Est,y=factor(cgt_imp_class),fill="darkred"))+
      ggtitle("Synonymous")+xlab("Beta Estimate")+
      #ylab("Cognitive Function Measures")+
      ylab("")+
      theme_classic()+
      geom_violin(scale="count",width=1.5)+geom_boxplot(width=0.15,color="black",fill="white")+
      scale_x_continuous(limits=c(-0.8,0.8))+ 
      scale_y_discrete(limits=cgt_label)+
      #stat_summary(fun.data=data_summary)+
      geom_vline(xintercept = c(0), linetype = "dashed", color="black")+
      #labs(x="LASSO/GLM (Beta) Estimate",y="Cognitive Tests",colour="black")+
      #scale_y_discrete(labels=cgt_label)+
      scale_fill_discrete(guide="none")+
      theme(
        axis.text.x = element_text(size = 12,vjust=-1.0,face="bold",colour="black"),
        axis.text.y = element_text(size = 12,hjust=0.5,face="bold",colour="black"),
        axis.title.x = element_text(size = 20,vjust=-1.0,face="bold",colour="black",margin=margin(t=10,b=5)), 
        axis.title.y = element_text(size = 20,hjust=0.5,face="bold",colour="black",margin=margin(t=10,b=5)),
        text=element_text(size=20,face="bold",colour="black"),
        plot.title=element_text(size=24,hjust=0.5,vjust=1.0,face="bold")
      )
    print(p)
    ggsave(p,file="/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/gene_burden/plots/2_Syn_tol_glm.png",dpi=300,width=8,height=6)
    
  }
  
}
