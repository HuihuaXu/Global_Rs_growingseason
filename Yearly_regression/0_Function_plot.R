library(ggplot2)
library(patchwork)
library(ggtext)

PTs <- theme(axis.text = element_markdown(size = 7, colour = "black"),
             axis.title.x = element_markdown(size = 7, colour = "black"),
             axis.title.y = element_markdown(size = 7, colour = "black", lineheight = 0.8, hjust = 0.5),
             axis.ticks = element_line(colour = "black", linewidth = 0.3), axis.ticks.length = unit(0.05, "cm"),
             legend.title = element_markdown(size = 7, colour = "black"),
             legend.text = element_text(size = 7, colour = "black", margin = margin(l=1.5)),
             legend.key.size = unit(0.35, "cm"), 
             legend.margin = margin(0, unit = "cm"), legend.key.spacing = unit(0.1, "cm"),
             legend.position = "right", legend.box.margin = margin(t=0, r=0, b=0, l=-0.2, unit="cm"),
             panel.background = element_blank(),
             panel.grid.major = element_blank(),
             panel.grid.minor = element_blank(),
             panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))
biome_colors <- c("Boreal" = "#6286b8",  "Temperate" = "#66814e", "Tropical" = "#c55047", "Mediterranean" = "#bcc25e", "Arctic" = "#967aab",  "Subtropical" = "#de8e5b", "Alpine" = "#84c8b3", "Other" = "#99989b")


# 1. Function for line type ====
get_line_type <- function(model_summary, variable_name) {
  coef_table <- model_summary$coefficients
  
  if (variable_name %in% rownames(coef_table)) {
    p_value <- coef_table[variable_name, "Pr(>|t|)"]
    
    return(ifelse(p_value < 0.05, 1, 2))
  } else {
    warning(paste("Variable", variable_name, "not found in model summary."))
    return(2)
  }
}


# 2. Function for stat label ====
get_stat_label <- function(model_summary, var_name) {
  coefs <- model_summary$coefficients
  
  if (var_name %in% rownames(coefs)) {
    slope <- round(coefs[var_name, "Estimate"], 3)
    p_val <- round(coefs[var_name, "Pr(>|t|)"], 3)
    format_value <- function(value, digits) {
      formatted <- formatC(value, format = "f", digits = digits)
      sub("^-", "\u2212", formatted)
    }
    slope_str <- format_value(slope, digits = 3)
    
    if (p_val >= 0.001) {
      p_num <- format_value(p_val, digits = 3)
    }
    
    if (p_val < 0.001) {
      p_text <- "italic(' p') < 0.001"
    } else {
      p_text <- paste0("italic(' p') == '", p_num, "'")
    }
    
    return(c(paste0("'slope' == '", slope_str, "'"), p_text))
  } else {
    return("")
  }
}


# 3. Functions for windowed lm ====
## 3.1. annote equation function in plot
lm_eqn <- function(df){
  m <- lm(df[,2] ~ df[,3], df);
  eq=c(a = formatC(coef(m)[2], digits = 3, format = "f"),
       r2 = formatC(summary(m)$r.squared, digits = 3, format = "f"),
       p = formatC(summary(m)$coefficients[2,4],digits = 3, format = "f"))
  return(eq)
}

## 3.2. annote equation function for mblm
mblm_eqn <- function(df){
  y = df[,2]
  x = df[,3]
  m <- mblm(y ~ x);
  eq=c(a = format(coef(m)[2], digits = 2),
       p = format(summary(m)$coefficients[2,4],digits = 2))
  return(eq)
}

## 3.3. win_step. enlarge the win step by step
win_step = function(dt,var,step=1,size=10){
  win_left=floor(min(dt[[var]]))
  win_right=win_left+size
  win_range = Slope = R.square = P.value = Num = win_mid = data_mid = win_edge = c()
  # num:the counts of data in win
  # data_mid: the mid point of used data in win
  # win_edge: the right edge of win
  while(win_right<= max(dt[[var]])){
    
    # process windata
    win_data=dt[dt[[var]] >= win_left & dt[[var]] < win_right,] # included the data within edge
    win_range=c(win_range,paste0(win_left,'-',(win_right-1)))
    win_edge = c(win_edge,(win_right-1)) %>% as.numeric(.)
    data_mid=c(data_mid,(max(win_data[[var]])+min(win_data[[var]]))/2) %>% as.numeric(.)
    # lm method depend on the lm-result funtion lm_eqn
    eq= lm_eqn(df=win_data)
    Slope = c(Slope,eq[1]) %>% as.numeric(.)
    R.square=c(R.square,eq[2])
    P.value=c(P.value,eq[3])
    Num = c(Num,nrow(win_data))
    # 
    #win_left=win_left+step
    win_right=win_right+step
  }
  winresult = data.frame(win_range,win_edge,data_mid,Slope,R.square,P.value,Num)
}
