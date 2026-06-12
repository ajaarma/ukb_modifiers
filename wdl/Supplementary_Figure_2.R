#------------------------------------------------------------------
# Description: Subroutine for generating histogram plot for 
#			distribution of carriers of genes across PGS quantiles 
#			(Supplementary Figure 2)
#
# Author: Ajay K. Kumar (aak@ebi.ac.uk)
#------------------------------------------------------------------


hist_prs_gene_plot <- function(var_type) {

  inp_file = '/Users/ajaykumar/data/AI-CAN-UK/ukbb/results/cgt_gene_prs.txt'
  df = read.table(inp_file,header=T,sep=" ")

  if(var_type=='PTV'){
    a1 = subset(df,VarConsq=='PTV')
    df.ptv <- a1 %>%
    ¦ pivot_longer(cols = starts_with("Q"),
    ¦   ¦   ¦   ¦  names_to = "Quantile",
    ¦   ¦   ¦   ¦  values_to = "Count")

    ggplot(df.ptv, aes(x = Quantile, y = Count, fill = Gene)) +
    ¦ geom_bar(stat = "identity", position = position_dodge()) +
    ¦ labs(
    ¦   title = "Distribution of Carriers of PTVs Across PGS Quantiles",
    ¦   x = " PGS Quantile",
    ¦   y = "Count of Carriers"
    ¦ ) +
    ¦ theme_minimal() +
    ¦ scale_fill_brewer(palette = "Set2") +
    ¦ theme(
    ¦   plot.title = element_text(hjust = 0.5, face = "bold"),
    ¦   axis.title.x = element_text(face = "bold"),
    ¦   axis.title.y = element_text(face = "bold")
    ¦ )

  }else if (var_type=="Missense") {
    a2 = subset(df,VarConsq=='Missense')
    df.miss = a2 %>%
    ¦ pivot_longer(cols = starts_with("Q"),
    ¦   ¦   ¦   ¦  names_to = "Quantile",
    ¦   ¦   ¦   ¦  values_to = "Count")

    ¦ ggplot(df.miss, aes(x = Quantile, y = Count, fill = Gene)) +
    ¦ geom_bar(stat = "identity", position = position_dodge()) +
    ¦ labs(
    ¦   title = "Distribution of Carriers of Missense variants Across PGS Quantiles",
    ¦   x = " PGS Quantile",
    ¦   y = "Count of Carriers"
    ¦ ) +
    ¦ theme_minimal() +
    ¦ scale_fill_brewer(palette = "Set2") +
    ¦ theme(
    ¦   plot.title = element_text(hjust = 0.5, face = "bold"),
    ¦   axis.title.x = element_text(face = "bold"),
    ¦   axis.title.y = element_text(face = "bold")
    ¦ )

  }

}
