#------------------------------------------------------------------
# Description: Subroutine to plot the effect of PRS on CGT score.
#		Figure 2 A,B,C of the manuscript
#
# Author: Ajay A. Kumar (aak@ebi.ac.uk)
#
#------------------------------------------------------------------

plot_PRS <- function(run_id){

   #-------------------------------------------------
    # Subroutine to plot the effect of PRS on CGT score
    #--------------------------------------------------
   prs_res_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/edu_prs_rv_cgt.txt'
   glm.df = read.table(prs_res_file,sep='\t',header=T)

    run_id = 'fit'
    case.df = subset(glm.df,run_type==run_id)
    #case.sort = case.df[order(case.df$levels,decreasing=F),]
    case.df$xaxis = c(0.10,1.10,2.10,3.10,4.10,
    ¦   ¦   ¦   ¦   ¦ 0.35,1.35,2.35,3.35,4.35,
    ¦   ¦   ¦   ¦   ¦ 0.60,1.60,2.60,3.60,4.60,
    ¦   ¦   ¦   ¦   ¦ 0.85,1.85,2.85,3.85,4.85)
    ¦   ¦   ¦   ¦   ¦
    if (run_id == 'fit') {
    ¦   y_axis_title = c("Effect on FIT score (Beta)")
    ¦   legend_position = c(0.33,0.9)
    }else if (run_id == "nedu") {
    ¦   y_axis_title = c("Effect on NEDU years (Beta)")
    ¦   legend_position = c(0.30,0.9)
    }else if (run_id == "tdi") {
    ¦ y_axis_title = c("Effect on TDI (Beta)")
    ¦ legend_position = c(0.40,0.9)
    }
    size = 0.8
    p = ggplot(case.df,aes(x=xaxis,y=beta,group=case_id,color=case_id))+
    ¦   geom_point()+
    ¦   geom_errorbar(aes(ymin=beta-se,ymax=beta+se),width=0.2,linewidth=0.8,position=position_dodge(0.05))+
    ¦
    ¦   labs(title=element_blank(),x="PGS Quantiles",y=y_axis_title)+
    ¦   theme_classic()+
    ¦   scale_x_continuous(breaks=c(0.5,1.5,2.5,3.5,4.5), labels=c("0-20%","20-40%","40-60%","60-80%","80-100%"))+
    ¦   geom_vline(xintercept = c(1,2,3,4), linetype = "dashed", color="grey74")+
    ¦   scale_color_manual(values = rev(c('blue','violet','orange','red')),
    ¦   ¦   ¦   ¦   ¦   ¦labels = rev(c("PTVs and Missense variants non-carriers",
    ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   "PTVs non-carriers and carriers of Missense variants",
    ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   "PTVs carriers and non-carriers of Missense variants",
    ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   ¦   "PTVs and Missense variants carriers")))+
    ¦   theme(legend.position=legend_position)+
    ¦   theme(legend.title = element_blank())+
    ¦   theme(axis.title.x = element_text(size = 20,vjust=-1.0,face="bold"),
    ¦   ¦   axis.title.y = element_text(size = 20,hjust=0.5,face="bold"),
    ¦   ¦   text=element_text(size=14,face="bold"),
    ¦   ¦   plot.title=element_text(size=24,hjust=0.5,face="bold"))
    print(p)
    ggsave(p,file=paste0("/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/prs/",run_id,"_prs.png"),
    ¦   ¦   ¦   ¦   ¦   ¦dpi=300,width=8,height=6)
    #scale_y_continuous(limits = c(-0.5,0.8))

    ¦
}
