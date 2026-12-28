library(dplyr)
library(ggplot2)
library(ggtext)
library(gridExtra)
library(magick)
library(patchwork)
source("./3_Yearly_regression/0_Function_plot.R")
output_path <- './3_Yearly_regression/1_results/03_moving_window/'
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# 1. Input data ----
dt_srdb <- read.csv('./1_data_preprocess/2-input_data/1_SRDB/2_v2024_using/01.0_srdb_full.csv')
dt_annual <- dt_srdb %>% filter(Rs_annual > 0)
dt_gs <- dt_srdb %>% filter(Rs_growingseason_yr > 0)


# 2. Moving window regression ----
rcdata_annual = dt_annual %>%
  dplyr::select(Latitude, Rs_annual,Study_midyear) 
t=q=15;p=1;i=1
ord = c();Year.range = c();Slope=c();R.square=c();P.value=c();Num=c();
while (t <= max(rcdata_annual$Study_midyear - 1980 +p+0.1)) {
  i = i+1
  win = filter(rcdata_annual,Study_midyear -1980 >= (t-q) & (Study_midyear -1980) <t)
  eq= lm_eqn(df=win)
  Year.range=c(Year.range,paste0((1980+t-q),'-',(1980+t-1)))
  Slope=c(Slope,eq[1])
  R.square=c(R.square,eq[2])
  P.value=c(P.value,eq[3])
  Num = c(Num,nrow(win))
  t = t+p
}
winresult_annual = data.frame(Year.range_annual = Year.range, R.square_annual = R.square, Num_annual = Num)
winresult_annual$P.value_annual = as.numeric(P.value)
winresult_annual$Slope_annual = as.numeric(Slope)

winresult_annual$sig_annual = ''
winresult_annual[winresult_annual$P.value_annual<0.1,which(colnames(winresult_annual)=='sig_annual')] = '·'
winresult_annual[winresult_annual$P.value_annual<0.05,which(colnames(winresult_annual)=='sig_annual')] = '*'
winresult_annual[winresult_annual$P.value_annual<0.01,which(colnames(winresult_annual)=='sig_annual')]= '**'
winresult_annual[winresult_annual$P.value_annual<0.001,which(colnames(winresult_annual)=='sig_annual')]= '***'

winresult_annual$Type_annual = 'annual'

### gs Rs ----
rcdata_gs = dt_gs %>%
  dplyr::select(Latitude, Rs_growingseason_yr,Study_midyear) 
t=q=15;p=1;i=1
ord = c();Year.range = c();Slope=c();R.square=c();P.value=c();Num=Mid.Lat = c(); 
while (t <= max(rcdata_gs$Study_midyear - 1980 +p+0.1)) {
  i = i+1
  win = filter(rcdata_gs,Study_midyear -1980 >= (t-q) & (Study_midyear -1980) <t)
  eq= lm_eqn(df=win)
  Year.range=c(Year.range,paste0((1980+t-q),'-',(1980+t-1)))
  Slope=c(Slope,eq[1])
  R.square=c(R.square,eq[2])
  P.value=c(P.value,eq[3])
  Num = c(Num,nrow(win))
  t = t+p
}
winresult_gs = data.frame(Year.range_gs = Year.range,R.square_gs = R.square,Num_gs = Num)
winresult_gs$P.value_gs = as.numeric(P.value)
winresult_gs$Slope_gs = as.numeric(Slope)

winresult_gs$sig_gs = ''
winresult_gs[winresult_gs$P.value_gs<0.1,which(colnames(winresult_gs)=='sig_gs')] = '·'
winresult_gs[winresult_gs$P.value_gs<0.05,which(colnames(winresult_gs)=='sig_gs')] = '*'
winresult_gs[winresult_gs$P.value_gs<0.01,which(colnames(winresult_gs)=='sig_gs')]= '**'
winresult_gs[winresult_gs$P.value_gs<0.001,which(colnames(winresult_gs)=='sig_gs')]= '***'
winresult_gs$Type_gs = "gs"

winresult <- rbind(winresult_annual, winresult_gs)

write.csv(winresult_annual, paste0(output_path, "02.3_year_windo_annual.csv"), row.names = F)
write.csv(winresult_gs, paste0(output_path, "02.3_win_year_gs.csv"), row.names = F)

## 2.2. plot ----
star_p_annual = c(winresult_annual$Slope_annual[1:27]+0.3)
star_p_gs = c(winresult_gs$Slope_gs[1:18]+0.5, winresult_gs$Slope_gs[19:27]-2)

###
PTs_m <- theme(panel.background=element_blank(),
               panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
               axis.title.y = element_markdown(size = 7, colour = "black", lineheight = 0.8, hjust = 0.5), 
               axis.title.x = element_markdown(size = 7, colour = "black"),
               axis.text.x = element_text(angle=45,size=6, hjust = 1,vjust = 1, colour = "black"),
               axis.text.y = element_text(size=6, colour = "black"),
               axis.ticks = element_line(colour = "black", linewidth = 0.2), axis.ticks.length = unit(0.05, "cm"),
               plot.margin = margin(t=0.1, r=0.1, b=0.1, l=0.1, unit = "cm"),
               legend.position = c(0.85, 0.8), legend.background = element_blank(),
               legend.key.height = unit(0.2, "cm"), legend.key.width = unit(0.3, "cm"),
               legend.key.spacing.y = unit(0.05, "cm"), legend.text = element_markdown(size = 7, colour = "black"))

p_window_yr <- ggplot() + 
    geom_bar(data = winresult_gs, aes(x = Year.range_gs, y = Slope_gs, fill="gs"), stat="identity", alpha = 0.4, color = "#1a61a0", linewidth = 0.1) + 
    geom_text(data = winresult_gs, aes(x=Year.range_gs, y=star_p_gs,label = sig_gs),vjust=0.5,size=2.5, color = "#1a61a0") +
    geom_text(data = winresult_gs, aes(x=Year.range_gs, y=-20,label = Num_gs),vjust=1, hjust=0.5,size=1.5, fontface = "bold", color = "#1a61a0") +
    geom_bar(data = winresult_annual, aes(x = Year.range_annual, y = Slope_annual, fill="annual"), stat="identity", alpha = 0.4, color = "#a63603", linewidth = 0.1) + 
    geom_text(data = winresult_annual, aes(x=Year.range_annual, y=star_p_annual,label = sig_annual),vjust=0.25,size=2.5, color = "#a63603") +
    geom_text(data = winresult_annual, aes(x=Year.range_annual, y=Inf,label = Num_annual),vjust=2, hjust=0.5, size=1.5, fontface = "bold", color = "#a63603") +
    scale_fill_manual(name = NULL, values = c("annual" = "#a63603", "gs" = "#1a61a0"), labels = c("annual" = "Annual <i>R</i><sub>s</sub>", "gs" = "Growing-season <i>R</i><sub>s</sub>")) +
    coord_cartesian(ylim = c(-20, 60)) + 
    labs(x = "Latitude (<sup>°</sup>)", y = "<i>R</i><sub>s</sub> change rate<br>(g C m<sup> -2</sup> yr<sup> -2</sup>)") + PTs_m

ggsave(paste0(output_path, "02.3_figs3.tiff"), p_window_yr, width=14,height = 5.5,units = 'cm', dpi = 600 )
ggsave(paste0(output_path, "02.3_figs3.pdf"), p_window_yr, width=14,height = 5.5,units = 'cm', dpi = 600 )
