
###Investigating disease-driven selection-----
#Analysis and figures

#load packages
library(tidyverse)
library(car)
library(ggplot2)
library(glmmTMB)
library(broom.mixed)
library(lubridate)
library(DHARMa)
library(sjPlot)
library(directlabels)
library(ggrepel)
library(cowplot)
library(ggpubr)
library(grid)
library(gridExtra)
library(ggtext)
library(emmeans)
library(effects)

#set WD
setwd("/Users/samso/Dropbox/Sam WNS")

#load all datasets

#this file has annual population growth rates for M. lucifugus
mylupop1 = read.csv("manuscripts/MYLU resistance/data and code/final versions/lambda_annual_allsites.csv", head=TRUE, sep=',')
str(mylupop1)

#all experimental bat data and late hibernation free-flying bat data
batdat <- read.csv("manuscripts/MYLU resistance/data and code/final versions/batdata_final.csv", header = TRUE, na.strings = 'NA')

#just translocated bat data
batdat_trans <- subset(batdat, free %in% c('N'))%>% droplevels()

#subset to all late hibernation data
batdat_late <- subset(batdat, season %in% c('late_hiber'))%>% droplevels()

#separate datset for early
batdat_early <- subset(batdat, season %in% c('earl_hiber'))%>% droplevels()

#just translocated bat late hibernation data
batdat_late_trans <- subset(batdat_late, trans_site %in% c('NET', 'MWT'))%>% droplevels()

#translocated bat data - live bats at conclusion of experiment 
batdat_late_trans_alive <- subset(batdat_late_trans, alive %in% c('Y'))%>% droplevels()

#just translocated bat late hibernation data - no MW1
batdat_late1_noMW1 <- subset(batdat_late, siteID %in% c("NE5","NE6","NE1","NE2","NE3","MW2","NE4"))%>% droplevels()

#experimental pathogen growth data
loadc_dat = read.csv("manuscripts/MYLU resistance/data and code/final versions/batdata_loadc_hiber.csv", head=TRUE, sep=',')
str(loadc_dat)

#population level late hibernation fungal load data
loadcomp <- read.csv("manuscripts/MYLU resistance/data and code/final versions/earlyWNScompare_final.csv", header = TRUE, na.strings = 'NA')


####Population growth and recovery----
#use mylupop1 dataset 
#remove MW2 translocation site for certain analyses - has not declined
mylupop1_noMW1 <- subset(mylupop1, SiteID!="MW1")
str(mylupop1_noMW1)

####Figure 1-----
#####A-Proportion of pre-wns count-----
#Figure 1A - proportion of pre-WNS max counts over years since WNS arrival
#plot the proportion of pre-wns max colony count remaining over YSW arrival
str(mylupop1)
#10 MW sites, 8 NE

#calculate mean years to reach population min
#use dataset without MW2 - no decline
mean.mins <- mylupop1_noMW1 %>%
  group_by(sizecat) %>%
  dplyr::reframe(mean=mean(wnsminy),range=range(wnsminy))%>%
  ungroup()

quantile(mylupop1$Precount)
#or small (4.9), med (3.9), large (3.2); <1000 (n=4), 1000-22,000 (n=9), >22000 (n=5)

#reorder factors for plotting
mylupop1 <- mylupop1 %>%
  dplyr::mutate(across(sizecat, factor, levels=c("S","M","L")))
mylupop1 <- mylupop1 %>%
  dplyr::mutate(across(tempcat, factor, levels=c("cold","warm")))

#convert population size categories to numeric for linewidth plotting
mylupop1$sizecat_num <- as.numeric(mylupop1$sizecat)
#plot
mylupop.propplot <- ggplot(mylupop1, aes(x=YSW2,y=Prop)) +
  geom_vline(xintercept = 3.2, linetype="dotted", color = "grey", size=1) +
  geom_vline(xintercept = 3.9, linetype="dotdash", color = "grey", size=1) +
  geom_vline(xintercept = 4.9, linetype="dashed", color = "grey", size=1) +
  geom_point() +
  theme_classic() +
  xlab("Years since WNS arrival") +
  ylab("Proportion of pre-WNS max count") +
  geom_line(aes(group=SiteID,linewidth=sizecat_num, color=tempcat)) +
  scale_x_continuous(breaks=seq(-1,17,by=1),limits = c(-1,17),labels=c("Pre","0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17")) +
  scale_y_continuous(breaks=seq(0,1.75,by=0.25)) +
  scale_linewidth(range=c(0.5,1.5), guide="none") +
  scale_color_manual(values=c("cornflowerblue","firebrick4"), labels=c("cold (4.5-5.9\u00b0C)","warm (6-9.7\u00b0C)")) +
  theme(legend.position = c(0.80, 0.90),
        legend.direction = "vertical",
        legend.title = element_blank(),
        text = element_text(size = 15),
        legend.text=element_text(size=15)) +
  guides(color = guide_legend(override.aes = list(linewidth = 2))) +
  geom_point(data=mylupop1, aes(x=ysw_star, y=prop_star),size=5, pch=8) +
  labs(tag = "A") +
  theme(plot.tag = element_text(size=15,face="bold"),
        plot.tag.position = c(0.08, 0.97))
mylupop.propplot

ggsave("figures/translocation/MYLU proportions tempcat_size lines.png", width=20, height=15, dpi=300, units = "cm")

#####B-Percent of pre-WNS max-----
#plot percent of the pre-WNS max count by temp for decline years (YSW 1-4)

#subset data
#use dataset without MW1 site (no decline)
min.dat <- subset(mylupop1_noMW1, YSW2 %in% c('1','2','3','4'))%>% droplevels()
str(min.dat)
#convert percent to integer for boxplot
min.dat$Percent <- as.integer(min.dat$Percent)
str(min.dat)

#calculate average percent by temperature
avg.min <- min.dat %>%
  dplyr::group_by(tempcat) %>%
  dplyr::summarise(mean=mean(Percent),sd=sd(Percent), se=sd/sqrt(n()), CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se),min=min(Percent),max=max(Percent)) %>%
  ungroup()
#calculate average percent for each site 
site.avg.min <- min.dat %>%
  dplyr::group_by(tempcat,SiteID,sizecat) %>%
  dplyr::summarise(mean=mean(Percent),count=mean(Precount),wnsminy=mean(wnsminy)) %>%
  ungroup()

sites.warm <- site.avg.min %>% 
  filter(tempcat!="cold")
mean(sites.warm$mean)#11.65972, = 88.34% decline
sites.cold <- site.avg.min %>% 
  filter(tempcat!="warm")
mean(sites.cold$mean)#25.8, 74.2% decline
sites.small <- site.avg.min %>% 
  filter(sizecat=="S")
mean(sites.small$mean)#19.9375, 80.06%
sites.med <- site.avg.min %>% 
  filter(sizecat=="M")
mean(sites.med$mean)#14.70833, 85.29%
sites.lar <- site.avg.min %>% 
  filter(sizecat=="L")
mean(sites.lar$mean)#14.3, 85.7%

#reorder size category for plotting
site.avg.min <- site.avg.min %>%
  dplyr::mutate(across(sizecat, factor, levels=c("S","M","L")))

#plot
min.temp.boxplot <- ggplot() +
  geom_boxplot(data=min.dat, aes(x=tempcat,y=Percent, color=tempcat), outlier.shape=NA) +
  geom_point(data=site.avg.min,aes(x=tempcat,y=mean, fill=tempcat,size=sizecat), position = position_jitterdodge(dodge.width=0.75,jitter.width = 1),color="grey21", pch=21) +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  theme_classic() +
  coord_cartesian(ylim = c(0, 100), expand=TRUE) +
  geom_point(data=avg.min, aes(x=tempcat,y=mean),size=5, position = position_dodge(width=0.75)) + geom_errorbar(data=avg.min, aes(x=tempcat,y=mean,ymin=CI_lower,ymax=CI_upper), width=0, position = position_dodge(width=0.75)) +
  scale_x_discrete(labels = c("cold sites","warm sites")) +
  ggtitle("1-4 years after WNS arrival") +
  ylab("Percent of pre-WNS\nmax count") +
  scale_size_manual(values = c("S" = 2, "M"=4, "L"=6)) +
  labs(tag = "B") +
  theme(axis.title=element_text(size=15),
        axis.text=element_text(size=15),
        plot.title = element_text(hjust = 0.5),
        plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.20, 0.95),
        legend.position = "none", 
        axis.title.x =element_blank(), 
        title = element_text(size=10))

min.temp.boxplot
ggsave("figures/translocation/Percent_boxplot_decline.png", width=15, height=12, dpi=300, units = "cm")

######percent decline model-----
#Model 1, supplementary Table 1
#test for percent decline difference between warm and cold sites during invasion
min.dat <- subset(mylupop1_noMW1, YSW2 %in% c('1','2','3','4'))%>% droplevels() #rerun this since we converted percent to integer above
str(min.dat)
decline.temp.mod  <- glm(Percent ~ tempcat, data = min.dat, family=Gamma(link="log")) 
summary(decline.temp.mod) #larger declines for warm sites
plot_model(decline.temp.mod, type = "pred", terms = c("tempcat")) 

#continuous temp
decline.temp.mod.cont  <- glmmTMB(Percent ~ origin_temp, data = min.dat, family=Gamma(link="log"))
summary(decline.temp.mod.cont)#same trend
plot_model(decline.temp.mod.cont, type = "pred", terms = c("origin_temp")) 

#####C-Percent difference-----
#plot difference between decline (YSW 1-4) and recovery (YSW 8-17) periods

#subset data
rec.dat <- subset(mylupop1_noMW1, YSW2 %in% c('8','9','10','11','12','13','14','15','16','17'))%>% droplevels()
str(rec.dat)
#convert percent to integer for boxplot
rec.dat$Percent <- as.integer(rec.dat$Percent)

site.avg.rec.size <- rec.dat %>%
  dplyr::group_by(tempcat,SiteID,sizecat) %>%
  dplyr::summarise(meanrec=mean(Percent),count=mean(Precount),wnsminy=mean(wnsminy)) %>%
  ungroup()

#combine summary files
diff.data <-left_join(site.avg.rec.size,site.avg.min, by=c("SiteID"))
str(diff.data)
#get average difference by temp and site
site.avg.recovery.diff <- diff.data %>%
  dplyr::group_by(tempcat.x,SiteID,sizecat.x,count.x) %>%
  dplyr::summarise(diff=meanrec-mean) %>%
  ungroup()

#get average difference by temperature
avg.rec.diff <- site.avg.recovery.diff %>%
  dplyr::group_by(tempcat.x) %>%
  dplyr::summarise(mean=mean(diff),sd=sd(diff), se=sd/sqrt(n()), CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se)) %>%
  ungroup()

site.avg.recovery.diff <- site.avg.recovery.diff %>%
  dplyr::mutate(across(tempcat.x, factor, levels=c("cold","warm")))

diff.boxplot <- ggplot() +
  geom_boxplot(data=site.avg.recovery.diff, aes(x=tempcat.x,y=diff,color=tempcat.x), outlier.shape = 1) +
  geom_point(data=site.avg.recovery.diff, aes(x=tempcat.x,y=diff, fill=tempcat.x, size=sizecat.x), position = position_jitterdodge(dodge.width=0.75,jitter.width = 1), color="grey21", pch=21) +
  geom_point(data=avg.rec.diff, aes(x=tempcat.x,y=mean),size=5, position = position_dodge(width=0.75)) + geom_errorbar(data=avg.rec.diff, aes(x=tempcat.x,y=mean,ymin=CI_lower,ymax=CI_upper), width=0, position = position_dodge(width=0.75)) +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  theme_classic() +
  scale_x_discrete(labels = c("cold sites","warm sites")) +
  ggtitle("8-17 years after WNS arrival") +
  ylab("Percent difference\n epidemic-recovery") +
  scale_size_manual(values = c("S" = 2, "M"=4, "L"=6)) + 
  labs(tag = "C") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.20, 0.95),
        plot.title = element_text(hjust = 0.5),
        title = element_text(size=10),
        axis.title=element_text(size=15),
        axis.text=element_text(size=15),
        legend.position = "none",
        axis.title.x =element_blank()) +
  coord_cartesian(ylim=c(-30,50)) +
  scale_y_continuous(breaks=seq(-25,50,by=25))
diff.boxplot

ggsave("figures/translocation/Percent_boxplot_difference.png", width=15, height=12, dpi=300, units = "cm")

#combine B and C
percentage.plots <-cowplot::plot_grid(min.temp.boxplot, diff.boxplot , ncol = 1,nrow=2, align="hv")

ggsave("figures/translocation/MYLU percentage plots.png", width=15, height=20, dpi=300, units = "cm")



######percent difference model-----
#model 4, Supplementary Table 4 
mylupop1_noMW1$Precountlog <- log10(mylupop1_noMW1$Precount)

rec.combo.mod  <- glmmTMB(precent_diff ~ Precountlog*tempcat, data = mylupop1_noMW1, family=Gamma(link="log"))
summary(rec.combo.mod)
plot_model(rec.combo.mod, type = "pred", terms = c("Precountlog[all]","tempcat"), colors=c("blue","red"))


rec.combo.mod.cont  <- glmmTMB(precent_diff ~ origin_temp*Precountlog, data = mylupop1_noMW1, family=Gamma(link="log"))
summary(rec.combo.mod.cont)
plot_model(rec.combo.mod.cont, type = "pred", terms = c("Precountlog[all]","origin_temp"))


# #combine with A - proportion plot 
# propovertime.plots <-cowplot::plot_grid(mylupop.propplot, percentage.plots, ncol = 2,nrow=1, rel_widths =c(2.5,1.75))
# ggsave("figures/translocation/MYLU proportion combo.png", width=30, height=15, dpi=300, units = "cm")


#####D-Annual growth rates over time-----
#Model 5, Supplementary Table 5
#model effect of temperature and year since WNS on annual population growth rates

GR.temp  <- glm(lambda ~ tempcat*factor(YSW2), data = mylupop1, family = Gamma(link="log"))
summary(GR.temp)
GR.temp_simresid <- simulateResiduals(GR.temp)
plot(GR.temp_simresid) 
plot_model(GR.temp, type = "pred", terms = c("YSW2","tempcat"), colors = c("blue","red")) 
with(summary(GR.temp), 1 - deviance/null.deviance)#48%
emmeans(GR.temp, specs = ~tempcat) 

GR.temp.cont  <- glm(lambda ~ origin_temp*factor(YSW2), data = mylupop1, family = Gamma(link="log"))
summary(GR.temp.cont)
plot_model(GR.temp.cont, type = "pred", terms = c("YSW2","origin_temp"))

nd <- crossing(tempcat = mylupop1$tempcat, YSW2=mylupop1$YSW2)
str(nd)
nd2 <- cbind(nd, predict(GR.temp, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#summarize model means by temp and YSW
gr.tempysw.stats <- nd2 %>%
  group_by(YSW2,tempcat) %>%
  dplyr::reframe(fit=mean(fit),se=mean(se.fit))%>%
  ungroup()

#reorder temp factor for plotting
nd2 <- nd2 %>%
  dplyr::mutate(across(tempcat, factor, levels=c("cold","warm")))
gr.tempysw.stats <- gr.tempysw.stats %>%
  dplyr::mutate(across(tempcat, factor, levels=c("cold","warm")))

#calculate mean years to reach population min
mean.mins <- mylupop1 %>%
  group_by(tempcat) %>%
  dplyr::reframe(mean=mean(wnsminy),range=range(wnsminy))%>%
  ungroup()
#cold mean = 4.4 years to reach min, 4.7 without MW1
#warm mean = 3.7 years to reach min

tempcat.ysw.plot <- ggplot(data=mylupop1, aes(x=factor(YSW2),y=lambda)) +
  geom_vline(xintercept=6.7, linetype="dashed", color = "cornflowerblue", size=1) +
  geom_vline(xintercept = 5.7, linetype="dashed", color = "firebrick4", size=1) +
  geom_point(data=mylupop1, aes(x=factor(YSW2),y=lambda,fill=tempcat),size=3,alpha=0.2, pch=21,color="black",position = position_dodge(width=0.75)) +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  geom_point(data=gr.tempysw.stats, aes(x=factor(YSW2),y=fit,color=tempcat),size=3, position = position_dodge(width=0.75)) +
  geom_errorbar(data=gr.tempysw.stats, aes(x=factor(YSW2),y=fit,ymin=fit-se,ymax=fit+se, color=tempcat), width=0, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(text = element_text(size = 15), legend.position = "none") +
  xlab("Years since WNS arrival") +
  ylab(expression("Annual population growth rate "*lambda)) +
  scale_x_discrete(labels=c("Pre","0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17"), breaks=c("-1","0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17")) +
  geom_hline(yintercept=1.0, linetype="dashed") +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  labs(color="hibernacula temperature") +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  guides(fill="none") +
  geom_line(data=gr.tempysw.stats, aes(x=factor(YSW2),y=fit,color=tempcat,group=tempcat),position = position_dodge(width=0.75)) +
  ggtext::geom_richtext(aes(5.4, 2.5, label.color=NA),size = 10/.pt, label = "mean minimum warm site", show.legend = FALSE, angle=90, label.padding = grid::unit(rep(0, 4), "pt")) +
  ggtext::geom_richtext(aes(6.3, 2.5,label.color=NA),size = 10/.pt, label = "mean minimum cold site", show.legend = FALSE, angle=90, label.padding = grid::unit(rep(0, 4), "pt")) +
  coord_cartesian(ylim=c(0,3)) +
  labs(tag = "D") +
  theme(plot.tag = element_text(size=15,face="bold"),
        plot.tag.position = c(0.08, 0.98))

tempcat.ysw.plot

ggsave("figures/translocation/Lambda_annual_temp_YSW.png", width=20, height=15, dpi=300, units = "cm")

#now combine with proportion plot
Fig1.AD.plots <-cowplot::plot_grid(mylupop.propplot, tempcat.ysw.plot , ncol = 1,nrow=2, rel_heights = c(1,1),rel_widths = c(0.5,0.5), align="hv")

ggsave("figures/translocation/Figure1AD_plots.png", width=30, height=30, dpi=300, units = "cm")


#####E-Recovery rates-----

#recovery vs decline growth rates
#use full dataset with MW1
#Model 6, Supplementary Table 6
GR.dr.mod.all  <- glm(gr_recovery ~ gr_decline*tempcat, data = mylupop1,family = Gamma(link="log"))
summary(GR.dr.mod.all) 
plot_model(GR.dr.mod.all, type = "pred", terms = c("wnsmin[all]","tempcat"), colors=c("blue","red")) 

GR.dr.mod.all.cont  <- glm(gr_recovery ~ gr_decline*origin_temp, data = mylupop1,family = Gamma(link="log"))
summary(GR.dr.mod.all.cont) 
plot_model(GR.dr.mod.all.cont, type = "pred", terms = c("gr_decline[all]","origin_temp"))


nd <- crossing(gr_decline = mylupop1$gr_decline, tempcat=mylupop1$tempcat)
str(nd)
nd2 <- cbind(nd, predict(GR.dr.mod.all, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#summarize gr by decline rate
gr.wnsmin.stats.all <- mylupop1 %>%
  group_by(SiteID,gr_decline,transloc,tempcat,sizecat) %>%
  dplyr::summarise(gr=mean(gr_recovery)) %>%
  #  subset(wnsminlog>1.35) %>%
  ungroup()

stats.exp <- subset(gr.wnsmin.stats.all, transloc!="N")
stats.all <- subset(gr.wnsmin.stats.all, transloc!="Y")

#Split data to show at what year we are extrapolating for (mainland - no data post YSW 5)
nd2.warm <- subset(nd2, tempcat!="cold")
nd2.warm1<- subset(nd2.warm,nd2.warm$gr_decline>=0.76739154) #this is the line we are projecting
nd2.warm2<- subset(nd2.warm,nd2.warm$gr_decline<0.76739154)
nd2.cold <- subset(nd2, tempcat!="warm")

gr.wnsmin.stats.all <- gr.wnsmin.stats.all %>%
  dplyr::mutate(across(sizecat, factor, levels=c("S","M","L")))
gr.wnsmin.stats.all <- gr.wnsmin.stats.all %>%
  dplyr::mutate(across(tempcat, factor, levels=c("cold","warm")))

gr.decline.plot <- ggplot() +
  geom_ribbon(data=nd2.cold, aes(x=gr_decline, y=PredictedProb,ymin = LL,ymax = UL), alpha = 0.2, fill="cornflowerblue") +
  geom_line(data=nd2.cold,aes(x=gr_decline,y=PredictedProb)) +
  geom_ribbon(data=nd2.warm, aes(x=gr_decline, y=PredictedProb,ymin = LL,ymax = UL), alpha = 0.2, fill="firebrick4") +
  geom_line(data=nd2.warm2,aes(x=gr_decline,y=PredictedProb)) +
  geom_line(data=nd2.warm1,aes(x=gr_decline,y=PredictedProb), linetype="dashed") +
#  geom_hline(yintercept=1, linetype="dotted", color = "black") +
  theme_classic() +
  geom_point(data=gr.wnsmin.stats.all, aes(x=gr_decline,y=gr, fill=tempcat, size=sizecat, shape=transloc)) +
 # geom_point(data=stats.all, aes(x=gr_decline,y=gr,fill=tempcat,size=sizecat), pch=21) +
  guides(color = "none", fill = "none") +
  #  xlab(expression(Log[10]~"minimum colony count")) +
  xlab(expression("Decline "*lambda)) +
  ylab(expression("Recovery "*lambda)) +
  theme(text = element_text(size = 15), legend.position = "top", legend.title = element_blank(), legend.text = element_text(size=10)) +
  #scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  coord_cartesian(ylim = c(1.0, 1.6), xlim=c(0,1.00), expand=TRUE) +
  scale_size_manual(values = c("S" = 2,"M" = 4, "L"=6), labels=c("small (<1,500)", "medium (1,500-22,000)", "large (>22,000)")) + 
  labs(tag = "E") +
  theme(plot.tag = element_text(size=15,face='bold'),
        plot.tag.position = c(0.10, 0.95)) +
  guides(shape="none") +
  scale_shape_manual(values=c(21,23))

gr.decline.plot
ggsave("figures/translocation/gr_decline rate_all pops.png", width=15, height=12, dpi=300, units = "cm")

#for the second option with recovery lambda vs decline
#combine with Part B/C
Fig1.BCE.plots <-cowplot::plot_grid(percentage.plots, gr.decline.plot, ncol = 1,nrow=2, rel_heights = c(2,2), rel_widths = c(1,1))

Fig1.plots <-cowplot::plot_grid(Fig1.AD.plots,Fig1.BCE.plots, ncol = 2,nrow=1, rel_heights = c(1,1),rel_widths = c(1,0.5))
ggsave("figures/translocation/Figure1plots.png", width=40, height=30, dpi=300, units = "cm")


####Extended data figures-----
#####ED Fig. 1 - raw colony count data-----
#for three population size categories
library(viridis)

sizecat_names <- c(
  `S` = "<1,500",
  `M` = "1,500-22,000",
  `L` = ">22,000"
)

mylupop1 <- mylupop1 %>%
  dplyr::mutate(across(sizecat, factor, levels=c("S","M","L")))

mylupop.countplot <- ggplot(mylupop1, aes(x=YSW2,y=Count,color=SiteID)) +
  geom_point(aes(size=Countlog)) +
  theme_classic() +
  xlab("Years since WNS arrival") +
  ylab("Colony count") +
  theme(text = element_text(size = 25),
        legend.text=element_text(size=25),
        legend.title=element_text(size=25),
        legend.position = "top") +
  geom_line() +
  scale_x_continuous(breaks=seq(-1,17,by=2),labels=c("-1","1","3","5","7","9","11","13","15","17")) +
  geom_vline(xintercept = 0, linetype="dashed") +
  facet_wrap(~sizecat, nrow=1,ncol=3, scales = "free", labeller = as_labeller(sizecat_names)) + scale_size(range=c(1,5), name = expression(~Log[10] ~ colony ~ count)) +
  guides(color="none") +
  scale_color_viridis(discrete=TRUE, option = "turbo")
mylupop.countplot
#breaks=seq(1,17,by=1),limits = c(-1,17)
ggsave("figures/translocation/MYLU raw counts faceted.png", width=45, height=15, dpi=300, units = "cm")

#plot with just two size categories 
sizecat_names <- c(
  `S` = "<10,000",
  `L` = "10,000-185,000"
)

mylupop1 <- mylupop1 %>%
  dplyr::mutate(across(sizecat2, factor, levels=c("S","L")))

mylupop.countplot2 <- ggplot(mylupop1, aes(x=YSW2,y=Count,color=SiteID)) + geom_point(aes(size=Countlog)) + theme_classic() + xlab("Years since WNS arrival") + ylab("Colony count") + theme(text = element_text(size = 20),legend.text=element_text(size=10),legend.title=element_text(size=15),legend.position = "top") + geom_line() + scale_x_continuous(breaks=seq(-1,17,by=1),limits = c(-1,17),labels=c("Pre","0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17")) + facet_wrap(~sizecat2, nrow=1,ncol=2, scales = "free", labeller = as_labeller(sizecat_names)) + scale_size(range=c(1,5), name = expression(~Log[10] ~ colony ~ count)) + guides(color="none")
mylupop.countplot2

ggsave("figures/translocation/MYLU raw counts faceted twocats.png", width=45, height=15, dpi=300, units = "cm")


#####ED Fig. 2a - years to reach WNS minimum-----
#model 2, supplementary table 2
str(mylupop1_noMW1) #use dataset without MW2 - did not decline

WNSY.temp  <- glm(wnsminy ~ tempcat*Precountlog, data = mylupop1_noMW1, family = poisson(link="log"))
summary(WNSY.temp)
#test distribution
#AER::dispersiontest(WNSY.temp)#not sig
plot_model(WNSY.temp, type = "pred", terms = c("Precountlog","tempcat"),colors=c("blue","red")) 
emmeans(WNSY.temp, specs = ~tempcat) 

WNSY.temp.cont  <- glm(wnsminy ~ origin_temp*Precountlog, data = mylupop1_noMW1, family = poisson(link="log"))
summary(WNSY.temp.cont)
plot_model(WNSY.temp.cont, type = "pred", terms = c("Precountlog[all]","origin_temp"))


nd <- crossing(tempcat = mylupop1_noMW1$tempcat, Precountlog=mylupop1_noMW1$Precountlog)
str(nd)
nd2 <- cbind(nd, predict(WNSY.temp, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

wnsminy.site.stats <- mylupop1_noMW1 %>%
  dplyr::group_by(SiteID,tempcat,sizecat) %>%
  dplyr::summarise(wnsminy=mean(wnsminy),precount=mean(Precountlog)) %>%
  ungroup()

min.warm <- wnsminy.site.stats %>% 
     filter(tempcat=="warm")
mean(min.warm$wnsminy)#3.666667
min.cold <- wnsminy.site.stats %>% 
  filter(tempcat=="cold")
mean(min.cold$wnsminy)#4.4
min.small <- wnsminy.site.stats %>% 
  filter(sizecat=="S")
mean(min.small$wnsminy)#4.5
min.med <- wnsminy.site.stats %>% 
  filter(sizecat=="M")
mean(min.med$wnsminy)#4
min.lar <- wnsminy.site.stats %>% 
  filter(sizecat=="L")
mean(min.lar$wnsminy)#3.2
min.smc <- wnsminy.site.stats %>% 
  filter(sizecat=="S" & tempcat=="cold")
mean(min.smc$wnsminy)#7
min.larw <- wnsminy.site.stats %>% 
  filter(sizecat=="L" & tempcat=="warm")
mean(min.larw$wnsminy)#3.3

wnsy.plot <- ggplot() +
  geom_line(data=nd2, aes(x=Precountlog,y=fit, color=tempcat,group=tempcat)) +
  geom_ribbon(data=nd2,aes(x=Precountlog, y=fit,ymin = LL,ymax = UL,fill=tempcat,group=tempcat),alpha = 0.15) +
  scale_color_manual(values=c("#1F78B4","#E31A1C")) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), legend.title = element_blank()) +
  ylab("Years to post-WNS minimum") +
  scale_fill_manual(values=c("#1F78B4","#E31A1C")) +
  xlab("Pre-WNS colony count") +
  geom_point(data=wnsminy.site.stats, aes(x=precount,y=wnsminy, fill=tempcat),size=3, pch=21, color="black") +
  coord_cartesian(xlim=c(2.1,5.2),expand=TRUE,ylim=c(2,10))
  #labs(tag = "b") +
  #theme(plot.tag = element_text(size=20, face="bold"),
  #      plot.tag.position = c(0.05, 0.98),
  #      plot.margin = unit(c(1,0.5,0.5,0.5), "cm"))
wnsy.plot
wnsy.plot_nolabels <- wnsy.plot + theme(axis.title.x = element_blank(), legend.position = "none")

ggsave("figures/translocation/WNSminy_temp_size continuous.png", width=15, height=15, dpi=300, units = "cm")


#####ED Fig. 2b - post-WNS minimum-----
#Model 3, Supplementary table 3
#min proportion left during wns min
WNS.int1  <- glm(min_prop ~ Precountlog*tempcat, data = mylupop1_noMW1, family = Gamma(link="log"))
summary(WNS.int1)
plot_model(WNS.int1, type = "pred", terms = c("Precountlog","tempcat"),colors=c("blue","red")) 

WNS.int1.cont  <- glm(min_prop ~ Precountlog*origin_temp, data = mylupop1_noMW1, family = Gamma(link="log"))
summary(WNS.int1.cont)
plot_model(WNS.int1.cont, type = "pred", terms = c("Precountlog","origin_temp")) 

nd <- crossing(tempcat = mylupop1_noMW1$tempcat, Precountlog=mylupop1_noMW1$Precountlog)
str(nd)
nd2 <- cbind(nd, predict(WNS.int1, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

wns.site.stats <- mylupop1_noMW1 %>%
  dplyr::group_by(SiteID,tempcat,min_prop) %>%
  dplyr::summarise(precount=mean(Precountlog)) %>%
  ungroup()

#par(mar=c(5,4,1,1),pty="s")

wnsminprop.plot2 <- ggplot() +
  geom_line(data=nd2, aes(x=Precountlog,y=fit, color=tempcat,group=tempcat)) +
  geom_ribbon(data=nd2,aes(x=Precountlog, y=fit,ymin = LL,ymax = UL,fill=tempcat,group=tempcat),alpha = 0.15) +
  scale_color_manual(values=c("#1F78B4","#E31A1C")) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), legend.title = element_blank()) +
  ylab("Proportion of Pre-WNS\n count at minimum") +
  scale_fill_manual(values=c("#1F78B4","#E31A1C")) +
  xlab("Pre-WNS colony count") +
  coord_cartesian(xlim=c(2.1,5.2),expand=TRUE) +
  geom_point(data=wns.site.stats, aes(x=precount,y=min_prop, fill=tempcat),
             size=3, pch=21, color="black")
  #labs(tag = "a") +
  #theme(plot.tag = element_text(size=20, face="bold"),
       # plot.tag.position = c(0.05, 0.98),
      #  plot.margin = unit(c(1,0.5,0.5,0.5), "cm"))
  
wnsminprop.plot2
wnsminprop.plot2_nolabels <- wnsminprop.plot2 + theme(axis.title.x = element_blank(), legend.position = "none")
ggsave("figures/translocation/propWNSmin_temp_size.png", width=15, height=15, dpi=300, units = "cm")
par(mar)

#combine plots 
#add common y axis label
x.grob <- textGrob("Pre-WNS colony count", 
                   gp=gpar(fontsize=15))
#add common legend
grobs <- ggplotGrob(wnsminprop.plot2)$grobs
legend <- grobs[[which(sapply(grobs, function(x) x$name) == "guide-box")]]


s1<-plot_grid(wnsy.plot_nolabels,wnsminprop.plot2_nolabels, nrow = 1,rel_heights = c(1/2,1/2),hjust = -0.7, vjust=1, labels=c("a","b"),label_fontface = "bold", label_size = 15) #label_fontface = "bold"
s1<-plot_grid(legend,s1, nrow = 2,rel_heights = c(1/9, 8/9))
#create plot grid that combines the extracted legend and both plots 

wnsmin.plots.labeled <- grid.arrange(grops=s1, ncol = 1, nrow = 1,bottom = x.grob)
wnsmin.plots.labeled
ggsave("figures/translocation/wnsmin.plots.combo.png",wnsmin.plots.labeled, width=20, height=12, dpi=300, units = "cm")


#####ED Fig. 3 - Origin site temps-----
#load origin site temp data 
tempdat = read.csv("data/translocation/origin site temps.csv", head=TRUE, sep=',')
str(tempdat)

hibermeans <- tempdat %>% 
  group_by(sitecode,site) %>%
  summarise(n = n(), mean = mean(mean, na.rm=TRUE), sd=sd(mean, na.rm=TRUE)) 

tempdat$site <- fct_relevel(tempdat$site, "WILLIAMS LAKE MINE", "WILLIAMS HOTEL MINE","TIPPY DAM", "WALTER WILLIAMS PRESERVE MINE", "MAIN GRAPHITE MINE", "CLINTON MINE", "NEDA MINE", "ST. JOHN", "GREELEY", "HAILES CAVE")


hiberTplotlt <- ggplot(tempdat) +
  geom_line(aes(x=doy, y=mean,group=site, color=wintermean)) +
  theme_classic() +
  ylab(expression("Temperature " ( degree*C))) +
  theme(axis.title.x = element_blank(),text = element_text(size = 15), legend.text=element_text(size=10)) + scale_x_continuous(breaks = c(1,31,62,93,122,152),labels = c("Nov","Dec", "Jan", "Feb", "March","April"),limits=c(min(tempdat$doy),max(tempdat$doy)+10)) +
  scale_color_gradient(low = "blue", high = "red") +
  geom_dl(aes(x=doy,y=mean,label = sitecode), method = list(dl.trans(x = x + 0.2), "last.points", cex = 1)) +
  theme(legend.position = c(0.99, 0.85), legend.justification = c(1,0), legend.background = element_blank(),legend.title=element_text(size=15)) +
  labs(color='Mean winter hibernacula\ntemperature\u00b0C') +
  guides(color=guide_colorbar(title.position = "top",direction="horizontal",ticks.colour = "NA", frame.colour = "black", frame.linewidth = 0.25))

hiberTplotlt
ggsave("figures/translocation/hiber temps plot.png", width=30, height=20, dpi=300, units = "cm")



#####ED Fig. 4 - decline lambda vs recovery lambda-----
#Model 7, Supplementary Table 7
#decline/persistence rate (decline from YOA to WNS low, persistence from WNS low - current pop)
str(batdat_late_trans)
#glm with gamma distribution
L1 <- glm(gr ~ decline, data = batdat_late_trans, family = Gamma(link="log"))
summary(L1)
simresidL1 <- simulateResiduals(L1)
plot(simresidL1)
plot_model(L1, type = "pred", terms = c("decline")) 

nd <- crossing(decline=seq(0,1.1,length.out=100))
str(nd)
nd2 <- cbind(nd, predict(L1, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)
min(nd2$UL)

#get average lambdas
lambda.stats <- batdat_late_trans %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(gr=mean(gr),decline=mean(decline),prepop=mean(prepop),temp=mean(origin_temp)) %>%
  ungroup()

#Extended data fig 5 - origin site decline lambda vs recovery lambda
#first make plot with color legend
lambda.plot <- ggplot() +
  geom_point(data=lambda.stats,aes(x=decline,y=gr,size=prepop, color=temp), position="jitter") +
  geom_line(data=nd2,aes(x=decline,y=fit)) +
  geom_ribbon(data=nd2,aes(x=decline, y=fit,ymin = LL,ymax = UL),alpha = 0.15) +
  geom_hline(yintercept=1, linetype="dashed", color = "red") +
  theme_classic() +
  geom_label_repel(data=lambda.stats,aes(x=decline,y=gr, label = siteID), box.padding = 0.35, point.padding = 0.5, segment.color = 'grey50') +
  xlab(expression("Decline "*lambda)) +
  ylab(expression("Recovery "*lambda)) +
  scale_x_continuous(breaks=c(0,0.2,0.4,0.6,0.8,1.0,1.2)) +
  scale_size_continuous(range  = c(0.1, 10), limits = c(0, 200000), breaks = c(2000, 10000, 20000, 50000, 100000,200000), labels = c(2000, 10000, 20000, 50000, 100000,200000)) +
  scale_color_gradient(low = "blue", high = "red",limits=c(4,9),breaks=c(4,5,6,7,8,9)) +
  labs(color='Mean early winter \nhibernacula\ntemperature\u00b0C') +
  guides(color=guide_colorbar(position="top",title.position = "top",direction="horizontal",ticks.colour = "NA", frame.colour = "black", frame.linewidth = 0.25)) +
  labs(size='Pre-WNS \npopulation size') +
  ylim(0.8,1.6) +
  theme(text = element_text(size = 15),
        legend.position = c(1.0, 0.75),
        legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.text=element_text(size=10),
        legend.title=element_text(size=10),
        plot.margin = margin(6, 2, 6, 2)) +
  scale_size(guide = 'none')
lambda.plot 

#save figure
ggsave("figures/translocation/MYLU lambda color.png", width=25, height=15, dpi=300, units = "cm")

#make plot with size scale
lambda.plot2 <- ggplot() +
  geom_point(data=lambda.stats,aes(x=decline,y=gr,size=prepop), position="jitter") +
  geom_line(data=nd2,aes(x=decline,y=fit)) +
  geom_ribbon(data=nd2,aes(x=decline, y=fit,ymin = LL,ymax = UL),alpha = 0.15) +
  geom_hline(yintercept=1, linetype="dashed", color = "red") +
  theme_classic() +
  geom_label_repel(data=lambda.stats,aes(x=decline,y=gr, label = siteID), box.padding = 0.35, point.padding = 0.5, segment.color = 'grey50') +
  xlab(expression("Decline "*lambda)) +
  ylab(expression("Persistence "*lambda)) +
  scale_x_continuous(breaks=c(0,0.2,0.4,0.6,0.8,1.0,1.2)) +
  scale_size_continuous(range  = c(0.1, 10), limits = c(0, 200000), breaks = c(2000, 10000, 20000, 50000, 100000,200000), labels = c(2000, 10000, 20000, 50000, 100000,200000)) +
  labs(size='Pre-WNS \ncolony count') +
  theme(text = element_text(size = 15)) +
  ylim(0.8,1.6) +
  theme(legend.text=element_text(size=10),legend.title=element_text(size=10),legend.position = "right") + theme(plot.margin = margin(6, 2, 6, 0))
lambda.plot2 

#extract size legend from plot two
size_legend <- get_legend(
  # create some space to the left of the legend
  lambda.plot2 + theme(legend.box.margin = margin(0, 6, 0, 6))
)
#combine plots for Figure 1A and 1B, then add in size legend and save
site_selec_plot <-cowplot::plot_grid(lambda.plot, size_legend, ncol = 2,
                                rel_widths = c(0.75, 0.1))


ggsave("figures/translocation/MYLUtransloc_site selection.png",site_selec_plot, width=20, height=15, dpi=300, units = "cm")



####Figure 2 - disease severity-----
######A-pathogen growth by initial decline------

#clean up data
loadc_dat$daily.growth <- as.numeric(loadc_dat$daily.growth)
loadc_dat$wnsminlog <- log10(loadc_dat$wnsmin)
str(loadc_dat)

library(EnvStats) #calculate coefficient of variations for daily pathogen growth of bats in cold vs warm sites
load_cold <- loadc_dat %>% 
  filter(tempcat!="warm")
cv(load_cold$daily.growth, na.rm=TRUE)#0.01383534
load_warm <- loadc_dat %>% 
  filter(tempcat!="cold")
cv(load_warm$daily.growth, na.rm=TRUE)#0.02585073
load_severe <- subset(loadc_dat, siteID!="NE6" & siteID!="NE1" & siteID!="NE3" & siteID!="NE5")
load_less <- subset(loadc_dat, siteID!="MW1" & siteID!="MW2" & siteID!="NE2" & siteID!="NE4")
cv(load_severe$daily.growth, na.rm=TRUE) #0.02248585
cv(load_less$daily.growth, na.rm=TRUE) #0.020585

#model pathogen growth rate ~ initial declines + early winter hibernation temps
#Model 9, Supplementary Table 9
loadc.wnsmin <- glmmTMB(daily.growth ~ wnsminlog+tempcat + (1|cage_id), data = loadc_dat, family=Gamma(link="log"))
summary(loadc.wnsmin)
load.wnsmin_simresid <- simulateResiduals(loadc.wnsmin)
plot(load.wnsmin_simresid)
plot_model(loadc.wnsmin, type = "pred", terms = c("wnsminlog[all]","tempcat"),colors=c("red","blue"))
plot(effects::allEffects(loadc.wnsmin))

#continuous temp model
loadc.wnsmin.cont <- glmmTMB(daily.growth ~ wnsminlog + origin_temp + (1|cage_id), data = loadc_dat, family=Gamma(link="log"))
summary(loadc.wnsmin.cont)
plot(effects::allEffects(loadc.wnsmin.cont))


nd <- crossing(wnsminlog = loadc_dat$wnsminlog, origin_temp = mean(loadc_dat$origin_temp), cage_id=NA)
str(nd)
nd2 <- cbind(nd, predict(loadc.wnsmin.cont, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#summarize data to get mean daily pathogen growth for each origin site
loadc.wnsmin.stats <- loadc_dat %>%
  group_by(siteID,wnsminlog,tempcat,sizecat) %>%
  dplyr::summarise(gr=mean(daily.growth,na.rm=TRUE),n=n()) %>%
  ungroup()

#plot
loadc.wnsmin.plot <- ggplot() +
  geom_ribbon(data=nd2, aes(x=wnsminlog, y=PredictedProb,ymin = LL,ymax = UL), alpha = 0.2) +
  geom_line(data=nd2,aes(x=wnsminlog,y=PredictedProb),linewidth = 1) +
  geom_point(data=loadc.wnsmin.stats,aes(x=wnsminlog,y=gr,color=tempcat),size=5) +
  theme_classic() +
  guides(color = "none") +
  xlab(expression(Log[10]~"Post-WNS minimum colony count")) +
  ylab("Daily pathogen growth rate\nin warm site") +
  theme(text = element_text(size = 15), legend.position = "none") +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  geom_point(data=loadc_dat,aes(x=wnsminlog,y=daily.growth, color=tempcat),alpha=0.3,position=position_dodge(width=0.1),size=3) +
  coord_cartesian(ylim=c(1.000,1.100)) +
  labs(tag = "A") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.22, 0.98))
loadc.wnsmin.plot

#save plot
ggsave("figures/translocation/daily pd growth_log10wnsmin.png", width=15, height=12, dpi=300, units = "cm")


######B-pathogen growth by origin temp-----

#plot on-host pathogen growth rate ~ origin site temperature
nd <- crossing(tempcat = loadc_dat$tempcat,wnsminlog=mean(loadc_dat$wnsminlog), cage_id=NA)
str(nd)
nd2 <- cbind(nd, predict(loadc.wnsmin, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#plot according to origin temp
loadc_dat <- loadc_dat %>%
  dplyr::mutate(across(tempcat, factor, levels=c("cold","warm")))

#create x-axis labels
temp.labels <- c("cold\norgin site",
               "warm\norigin site") 

#plot
load.tempcat.plot <- ggplot() +
  geom_point(data=loadc_dat, aes(x=tempcat,y=daily.growth, fill=origin_temp, color=origin_temp),alpha=0.5, size=5, position=position_jitter(width=0.2)) +
  geom_point(data=nd2, aes(x=tempcat,y=fit),color="black", size=5) +
  geom_errorbar(data=nd2,aes(x=tempcat, ymin=LL, ymax=UL), width=0, alpha=0.9) +
  theme_classic() +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),legend.position = "top", legend.text = element_text(size=10)) +
  scale_fill_gradient(low = "blue", high = "red", name="",limits=c(4,8)) +
  scale_color_gradient(low = "blue", high = "red", name="") +
  #ylab("\n") +
  theme(axis.title.y = element_blank()) +
  guides(color="none") +
  theme(legend.position = c(0.17, 0.08), legend.direction = "horizontal",
        legend.text = element_text(size=10)) +
  scale_x_discrete(labels=temp.labels) +
  coord_cartesian(ylim=c(1.000,1.100)) +
  guides(fill = guide_colorbar(barwidth = 5, barheight = 0.5)) +
  labs(tag = "B") +
  theme(plot.tag = element_text(size=15,face="bold"),
        plot.tag.position = c(0.06, 0.98),
        axis.text.y = element_blank())

load.tempcat.plot
load.tempcat.plot.noy <- load.tempcat.plot + theme(axis.title.y = element_blank())
ggsave("figures/translocation/daily growth tempcat.png", width=15, height=15, dpi=300, units = "cm")

#combine plots for Figure 2A and 2B, and save
fungalgrowth_plots <- plot_grid(loadc.wnsmin.plot,load.tempcat.plot, nrow=1,rel_widths = c(1,1), align="h")
#rel_widths = c(0.7,0.6)
ggsave("figures/translocation/Fig2_fungalgrowth plots.png",fungalgrowth_plots, width=30, height=12, dpi=300, units = "cm")





####Extended data figures------
######ED Fig. 5 - pathogen growth by origin site-----
#plot daily pathogen growth by origin site
#Model 8, Supplementary Table 8
load.originmod <- glmmTMB(daily.growth ~ siteID + (1|cage_id), data = loadc_dat, family=Gamma(link=log))
summary(load.originmod) 
load.originmod_simresid <- simulateResiduals(load.originmod)
plot(load.originmod_simresid)
plot_model(load.originmod, type = "pred", terms = c("siteID"))
emmeans(load.originmod, specs = ~siteID)

marginal = lsmeans(load.originmod,
                   ~ siteID)
as.data.frame(marginal)
CLD = multcomp::cld(marginal,
                    alpha   = 0.05,
                    Letters = letters,
                    adjust  = "sidak")
pairs(marginal,
      alpha=0.05,
      Letters=letters,
      adjust="sidak")

nd <- crossing(siteID = loadc_dat$siteID, cage_id=NA)
str(nd)
nd2 <- cbind(nd, predict(load.originmod, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#split raw data for bats that reduced infection vs those that did not 
loadc_dat_red <- subset(loadc_dat, reduce %in% c('Y'))%>% droplevels()
loadc_dat_not <- subset(loadc_dat, reduce %in% c('N'))%>% droplevels()

#reorder siteID according to survival
nd2 <- nd2 %>%
  dplyr::mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))
loadc_dat_red <- loadc_dat_red %>%
  dplyr::mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))
loadc_dat_not <- loadc_dat_not %>%
  dplyr::mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))

daily.load.gr <- ggplot() +
   geom_point(data=loadc_dat_red, aes(x=siteID,y=daily.growth,color=siteID), size=4, position=position_nudge(x=0.25),pch=21) +
   geom_point(data=loadc_dat_not, aes(x=siteID,y=daily.growth,color=siteID,fill=siteID),alpha=0.5, size=4) +
  geom_point(data=nd2, aes(x=siteID,y=fit),color="black", size=3) +
  geom_errorbar(data=nd2,aes(x=siteID, ymin=fit-se.fit, ymax=fit+se.fit), width=0, alpha=0.9) +
  theme_classic() +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "none") +
  ylab("Daily pathogen growth rate\n") +
# scale_color_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) +
#  scale_fill_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) + 
  guides(fill="none") +
    scale_x_discrete(labels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")) +
  scale_y_continuous(breaks=seq(0.970,1.100,by=0.02))

daily.load.gr
ggsave("figures/translocation/daily growth by origin.png", width=20, height=15, dpi=300, units = "cm")


####Figure 2 - survival-----
#####C-survival ~ origin site-----
#Model 10, Supplementary Table 10
surv  <- glmmTMB(survival ~ siteID + (1|cage_id), data = batdat_late_trans, family = binomial(link = "logit"))
summary(surv) 
plot_model(surv, type = "pred", terms = c("siteID"))
emmeans(surv, specs = ~siteID)

#get average survival and se by origin site
surv.stats <- batdat_late_trans %>%
  dplyr::group_by(siteID,tempcat) %>%
  dplyr::summarise(surv=mean(survival),sd=sd(survival,na.rm=T),n=n()) %>%
  dplyr::mutate(se = (surv*(1-surv)/n)^.5) %>%
  ungroup()

#reorder origin sites by survival
surv.stats <- surv.stats %>%
  dplyr::mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))

#plot with bars depicting origin temp 
surv.barplot.temp <- ggplot(data=surv.stats, aes(x=siteID,y=surv)) +
  geom_bar(aes(fill=tempcat), stat="identity", alpha=0.7) +
  geom_errorbar( aes(x=siteID, ymin=surv-se, ymax=surv+se), width=0.4, alpha=0.9) +
  theme_classic() +
  ylim(0.0,1.0) +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),axis.text.x = element_text(angle = 45, vjust = 1, hjust=1), legend.position = "none") +
  ylab("Survival (Proportion)\n") +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  labs(tag = "C") +
  theme(plot.tag = element_text(size=15,face="bold"),
        plot.tag.position = c(0.20, 0.98))

surv.barplot.temp

ggsave("figures/translocation/overall_survival_temp.png", width=15, height=12, dpi=300, units = "cm")


#####D-Survival ~ temperature + pre-WNS population size-----
#log the pre-WNS population size
batdat_late_trans$prepop <- as.numeric(batdat_late_trans$prepop)
batdat_late_trans$prepoplog <- log10(batdat_late_trans$prepop)
str(batdat_late_trans)
#Model 11, Supplementary Table 11
surv.prepop <- glmmTMB(survival ~ prepoplog * tempcat + (1|cage_id), data = batdat_late_trans, family = binomial(link = "logit"))
summary(surv.prepop)
plot_model(surv.prepop, type = "pred", terms = c("prepoplog","tempcat"))
survprepop_simresid <- simulateResiduals(surv.prepop)
plot(survprepop_simresid)

#continuous temperature model
surv.prepop.cont <- glmmTMB(survival ~ prepoplog * origin_temp + (1|cage_id), data = batdat_late_trans, family = binomial(link = "logit"))
summary(surv.prepop.cont)
plot_model(surv.prepop.cont, type = "pred", terms = c("prepoplog","origin_temp"))


#predict 
newdata1 <- crossing(prepoplog=log10(seq(1500,185000,by=100)),tempcat=batdat_late_trans$tempcat, cage_id = NA)
newdata1
newdata2 <- cbind(newdata1,predict(surv.prepop, newdata = newdata1, type = "link", se = TRUE))
newdata2 <- within(newdata2, {
  PredictedProb <- plogis(fit)
  LL <- plogis(fit - (1.96 * se.fit))
  UL <- plogis(fit + (1.96 * se.fit))
})
head(newdata2)
str(newdata2)

#get mean survival for each site
mean.surv <- batdat_late_trans %>%
  group_by(prepoplog,tempcat,siteID) %>%
  dplyr::summarise(mean=mean(survival,na.rm=T))

#split data 
newdata2.cold <- newdata2 %>% 
  filter(tempcat!="warm")
newdata2.warm <- newdata2 %>% 
  filter(tempcat!="cold")

survival.prepop.plot <- ggplot() +
  geom_point(data=mean.surv, aes(x=prepoplog,y=mean, color = tempcat), size=5, alpha=0.5) +
  geom_ribbon(data=newdata2.cold, aes(x=prepoplog, y=PredictedProb,ymin = LL,ymax = UL), alpha = 0.2) +
  geom_line(data=newdata2.cold,aes(x=prepoplog,y=PredictedProb,color=tempcat),linewidth = 1) +
  geom_ribbon(data=newdata2.warm, aes(x=prepoplog, y=PredictedProb,ymin = LL,ymax = UL), alpha = 0.2) +
  geom_line(data=newdata2.warm,aes(x=prepoplog,y=PredictedProb,color=tempcat),linewidth = 1) +
  theme_classic() +
  xlab(expression(Log[10] ~ pre-WNS ~ colony ~ count)) +
  ylab("Survival (proportion)") +
  theme(text = element_text(size = 15)) +
  ylim(0,1) +
  coord_cartesian(xlim=c(3.18,5.26)) +
  theme(legend.position = "top") +
  guides(color="none") +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) + 
  scale_size(range = c(2,6),breaks=c(2.7,3.5,4.2,4.5,4.6)) + 
  geom_label_repel(data=mean.surv,aes(x=prepoplog,y=mean, label = siteID), size=4, box.padding = 0.35, point.padding = 0.5, segment.color = 'grey50') + 
  labs(tag = "D") +
  theme(plot.tag = element_text(size=15,face="bold"),
        plot.tag.position = c(0.06, 0.98))
survival.prepop.plot
survival.prepop.plot <- survival.prepop.plot + theme(axis.text.y = element_blank(),axis.title.y = element_blank())
ggsave("figures/translocation/survival_prepop.png", width=15, height=12, dpi=300, units = "cm")


#combine survival plots 
survival.plots <- plot_grid(surv.barplot.temp,survival.prepop.plot + theme(axis.text.y = element_blank(), axis.title.y = element_blank()), nrow = 1,rel_heights = c(1,1), align="h", rel_widths = c(1,1))

ggsave("figures/translocation/Figure2_survival_plots.png",survival.plots, width=25, height=12, dpi=300, units = "cm")

#combine fungal growth plots with survival
Figure2_plots <- plot_grid(fungalgrowth_plots,survival.plots, nrow=2,rel_widths = c(1,1), rel_heights = c(1,1), align = "hv") #hjust=0.5, vjust=1.5, 

ggsave("figures/translocation/Figure2.png",Figure2_plots, width=25, height=22, dpi=300, units = "cm")



####Extended data figures------
#####ED Fig. 6a - survival by translocation site-----
#Model 12, Supplementary Table 12
surv.trans_site <- glmmTMB(survival ~ trans_site + (1|cage_id), data = batdat_late_trans, family = binomial(link = "logit"))
summary(surv.trans_site)
plot_model(surv.trans_site, type = "pred", terms = c("trans_site")) #higher for MW sites

#get average survival and se by origin site
surv.trans.stats <- batdat_late_trans %>%
  dplyr::group_by(trans_site) %>%
  dplyr::summarise(surv=mean(survival),sd=sd(survival,na.rm=T),n=n()) %>%
  dplyr::mutate(se = (surv*(1-surv)/n)^.5) %>%
  ungroup()

#plot with bars depicting origin temp 
surv.barplot.trans <- ggplot(data=surv.trans.stats, aes(x=trans_site,y=surv)) +
  geom_bar(stat="identity", alpha=0.7) +
  geom_errorbar( aes(x=trans_site, ymin=surv-se, ymax=surv+se), width=0.2, alpha=0.9) +
  theme_classic() +
  ylim(0.0,1.0) +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),axis.text.x = element_text(angle = 45, vjust = 1, hjust=1), legend.position = "none") +
  ylab("Survival (Proportion)") +
  labs(tag = "a") +
  theme(plot.tag = element_text(size=15),
        plot.tag.position = c(0.25, 0.98))

surv.barplot.trans
#surv.barplot.trans_noy <- surv.barplot.trans + theme(axis.title.y = element_blank())

#####ED Fig. 6b - survival ~ mass + load + temp-----
#Model 13, Supplementary Table 13
#subset dataset to get bats entering experiment Pd positive
batdat_earlypos <- subset(batdat_early, gdl!=40)
str(batdat_earlypos)

#survival and early loads + mass + early winter origin temp
surv.eload.mass.tempmod <- glmmTMB(survival ~ LOAD10 + mass + tempcat + (1|cage_id), data = batdat_earlypos, family = binomial(link = "logit"))
summary(surv.eload.mass.tempmod)
plot_model(surv.eload.mass.tempmod, type = "pred", terms = c("LOAD10[all]","tempcat","mass"))

#continuous model
surv.eload.mass.tempmod.cont <- glmmTMB(survival ~ LOAD10 + mass + origin_temp + (1|cage_id), data = batdat_earlypos, family = binomial(link = "logit"))
summary(surv.eload.mass.tempmod.cont)

newdata1 <- crossing(LOAD10=batdat_earlypos$LOAD10, mass=batdat_earlypos$mass, tempcat=batdat_earlypos$tempcat, cage_id = NA)
newdata1
newdata1$surv <- predict(surv.eload.mass.tempmod, newdata = newdata1, type = "response")
newdata1
newdata2 <- cbind(newdata1, predict(surv.eload.mass.tempmod, newdata = newdata1, type = "link", se = TRUE))
newdata2 <- within(newdata2, {
  PredictedProb <- plogis(fit)
  LL <- plogis(fit - (1.96 * se.fit))
  UL <- plogis(fit + (1.96 * se.fit))
})
head(newdata2)

#split mass into high and low categories based on median
median(batdat_earlypos$mass)#8.935
min(batdat_earlypos$mass)#7.28
max(batdat_earlypos$mass)#11.07

#get mean survival estimates for cold vs warm sites
mass_sum <- newdata2 %>%
  group_by(mass,LOAD10) %>%
  dplyr::summarise(surv=mean(PredictedProb,na.rm=T),UL=mean(UL,na.rm=T),LL=mean(LL,na.rm=T), tempcat=tempcat,n=n())

#separate all data for plotting (cold vs warm and light vs heavy mass)
ndcold <- subset(newdata2, tempcat %in% c('cold'))%>% droplevels()
ndcold1<- subset(ndcold,ndcold$mass>=	
                   7.2800 & ndcold$mass<8.935)
ndcold1 <- ndcold1 %>%
  group_by(LOAD10) %>%
  dplyr::summarise(mean=mean(mass),surv=mean(surv,na.rm=T),UL=mean(UL,na.rm=T),LL=mean(LL,na.rm=T),n=n(),light="light")

ndcold2<- subset(ndcold,ndcold$mass>=8.935)
ndcold2 <- ndcold2 %>%
  group_by(LOAD10) %>%
  dplyr::summarise(mean=mean(mass),surv=mean(surv,na.rm=T),UL=mean(UL,na.rm=T),LL=mean(LL,na.rm=T),n=n(),heavy="heavy")

ndwarm <- subset(newdata2, tempcat %in% c('warm'))%>% droplevels()
ndwarm1<- subset(ndwarm,ndwarm$mass>=	
                   7.2800 & ndwarm$mass<8.935)
ndwarm1 <- ndwarm1 %>%
  group_by(LOAD10) %>%
  dplyr::summarise(mean=mean(mass),surv=mean(surv,na.rm=T),UL=mean(UL,na.rm=T),LL=mean(LL,na.rm=T),n=n(),light="light")

ndwarm2<- subset(ndwarm,ndwarm$mass>=8.935)
ndwarm2 <- ndwarm2 %>%
  group_by(LOAD10) %>%
  dplyr::summarise(mean=mean(mass),surv=mean(surv,na.rm=T),UL=mean(UL,na.rm=T),LL=mean(LL,na.rm=T),n=n(),heavy="heavy")


surv_mass_load_temp <- ggplot() +
  geom_ribbon(data=ndcold1, aes(x=LOAD10, y=surv,ymin = LL,ymax = UL), alpha = 0.05) +
  geom_line(data=ndcold1,aes(x=LOAD10,y=surv),linewidth = 0.5, color="blue") +
  theme_classic() +
  geom_ribbon(data=ndcold2, aes(x=LOAD10, y=surv,ymin = LL,ymax = UL), alpha = 0.05) +
  geom_line(data=ndcold2,aes(x=LOAD10,y=surv),linewidth = 1, color="blue", linetype="dashed") +
  geom_ribbon(data=ndwarm1, aes(x=LOAD10, y=surv,ymin = LL,ymax = UL), alpha = 0.05) +
  geom_line(data=ndwarm1,aes(x=LOAD10,y=surv),linewidth = 0.5, color="red") +
  geom_ribbon(data=ndwarm2, aes(x=LOAD10, y=surv,ymin = LL,ymax = UL), alpha = 0.05) +
  geom_line(data=ndwarm2,aes(x=LOAD10,y=surv),linewidth = 1, color="red", linetype = "dashed") +
  geom_dl(data=ndcold1,aes(x=LOAD10,y=surv,label = light), method = list(dl.trans(x = x + 0.2), "last.points", cex = 0.8)) +
  geom_dl(data=ndcold2,aes(x=LOAD10,y=surv,label = heavy), method = list(dl.trans(x = x + 0.2), "last.points", cex = 0.8)) +
  geom_dl(data=ndwarm1,aes(x=LOAD10,y=surv,label = light), method = list(dl.trans(x = x + 0.2), "last.points", cex = 0.8)) +
  geom_dl(data=ndwarm2,aes(x=LOAD10,y=surv,label = heavy), method = list(dl.trans(x = x + 0.2), "last.points", cex = 0.8)) +
  xlab(expression(Log[10]~early~hibernation~fungal~loads)) +
  ylab("Survival (proportion)") +
  theme(text = element_text(size = 15), legend.position = "none") +
  coord_cartesian(xlim=c(-6,-1.5), ylim=c(0.00,1.00)) +
  labs(tag = "b") +
  theme(plot.tag = element_text(size=15),
        plot.tag.position = c(0.08, 0.98))
surv_mass_load_temp
surv_mass_load_temp_noy <- surv_mass_load_temp + theme(axis.text.y = element_blank(),axis.title.y = element_blank())
#save plot
ggsave("figures/translocation/survival_mass_load_tempcat.png", width=20, height=15, dpi=300, units = "cm")

#combine ED Fig. 6a & b
ED6<-plot_grid(surv.barplot.trans,surv_mass_load_temp_noy, nrow = 1)
ED6
ggsave("figures/translocation/EDF6_survival plots.png",ED7, width=20, height=10, dpi=300, units = "cm")



#####ED Fig. 7a - early hiber load-----
#plot early hibernation loads by origin site

#summarize data for each site
early.load.stats <- batdat_early %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(mean=mean(LOAD10),sd=sd(LOAD10), se=sd/sqrt(n()), CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se)) %>%
  ungroup()

batdat_early <- batdat_early %>%
  mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))

early_load_plot <- ggplot() +
  geom_point(data=batdat_early, aes(x=siteID, y=LOAD10, color=siteID),alpha=0.5, size=3) +
  geom_point(data=early.load.stats, aes(x=siteID, y=mean),size=3) +
  geom_errorbar(data=early.load.stats, aes(x=siteID, y=mean, ymin=mean-se, ymax=mean+se),width=0.5) + theme_classic() +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "none") +
  ylab(expression(Log[10] ~ early ~ hibernation ~ Pd ~ loads)) +
   scale_color_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) +
   scale_fill_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) +
  labs(tag = "a") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.20, 0.98))

early_load_plot
ggsave("figures/translocation/early_loads.png", width=20, height=15, dpi=300, units = "cm")

#model early hibernation load on survival for all bats entering experiment Pd positive
batdat_earlypos <- subset(batdat_early, gdl!=40)

surv.eload  <- glmmTMB(survival ~ LOAD10 + (1|cage_id), data = batdat_earlypos, family = binomial(link = "logit"))
summary(surv.eload)#not sig
plot_model(surv.eload, type = "pred", terms = c("LOAD10[all]"))


#####ED Fig. 7b - early winter mass-----
#plot early hibernation body mass by origin site

#summarize data for each site
early.mass.stats <- batdat_early %>%
  dplyr::group_by(siteID) %>%
  dplyr::summarise(mean=mean(mass),sd=sd(mass), se=sd/sqrt(n()), CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se)) %>%
  ungroup()

batdat_early <- batdat_early %>%
  mutate(across(siteID, factor, levels=c("NE5","NE6","NE1","NE2","NE3","MW1","MW2","NE4")))

early_mass_plot <- ggplot() +
  geom_point(data=batdat_early, aes(x=siteID, y=mass, color=siteID),alpha=0.5, size=3) +
  geom_point(data=early.mass.stats, aes(x=siteID, y=mean),size=3) +
  geom_errorbar(data=early.mass.stats, aes(x=siteID, y=mean, ymin=mean-se, ymax=mean+se),width=0.5) + theme_classic() +
  theme(axis.title.x = element_blank(),text = element_text(size = 15),axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),legend.position = "none") +
  ylab("Early hibernation body mass (g)") +
  scale_color_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) +
  scale_fill_manual(values=c("#E7298A","#7570B3","#666666","#A6761D","#E6AB02","#1B9E77","#D95F02","#66A61E")) +
  labs(tag = "b") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.20, 0.98))

early_mass_plot
ggsave("figures/translocation/early_mass.png", width=20, height=15, dpi=300, units = "cm")


#combine early winter bat stats plots 
s1<-plot_grid(early_load_plot,early_mass_plot, nrow = 1,rel_heights = c(1/2,1/2))
s1
ggsave("figures/translocation/EDF7_early hiber plots.png",s1, width=15, height=10, dpi=300, units = "cm")



####Figure 3 - infection intensity over time-----
#use late hibernation comparison dataset
str(loadcomp)
#subset to all live bats: n = 1039 
loadcomp_live <- subset(loadcomp, alive %in% c('Y'))%>% droplevels()
#subset to just experimental data (caged and free bats), n = 167
loadcomp_lateexp <- subset(loadcomp_live, project %in% c('translocation'))%>% droplevels()
#subset to just free-flying bats, n = 977 (105 contemporary, 872 historic)
loadcomp_latefree <- subset(loadcomp_live, free %in% c('Y'))%>% droplevels()
str(loadcomp_latefree)

#####A-B: historic vs contemporary comparison-----
#model for historic vs contemporary late hibernation fungal load data
#summarize number of bats sampled per historic site
data.sum <- loadcomp_latefree %>%
  subset(project %in% c('midwest','seasonality')) %>%
  group_by(SiteID) %>%
  dplyr::summarise(n=n()) %>%
  ungroup()
mean(data.sum$n) #34.88 bats sampled per site
min(data.sum$n)#1 bats
max(data.sum$n)#80 bats

#Model 14, Supplementary Table 14
lcomp.mod <- glm(lgdL ~ phase * tempcat, data = loadcomp_latefree)
summary(lcomp.mod) 
lcomp.mod_simresid <- simulateResiduals(lcomp.mod)
plot(lcomp.mod_simresid) 
emmeans(lcomp.mod, specs = ~phase*tempcat)
plot_model(lcomp.mod, type = "int", terms = c("tempcat","phase"))

lcomp.mod.cont <- glm(lgdL ~ phase * origin_temp, data = loadcomp_latefree)
summary(lcomp.mod.cont) 
plot_model(lcomp.mod.cont, type = "int", terms = c("phase","origin_temp"))

marginal = lsmeans(lcomp.mod,
                   ~ phase*tempcat)
as.data.frame(marginal)

CLD = multcomp::cld(marginal,
                    alpha   = 0.05,
                    Letters = letters,
                    adjust  = "sidak")
pairs(marginal,
      alpha=0.05,
      Letters=letters,
      adjust="sidak")

nd <- crossing(tempcat = c("cold","warm"), phase=c("early","late"))
str(nd)
nd2 <- cbind(nd, predict(lcomp.mod, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#get mean fungal loads for each site 
loads.late.sum <- loadcomp_latefree %>%
  group_by(SiteID,phase,tempcat) %>%
  dplyr::summarise(mean=mean(lgdL,na.rm=T),sd=sd(lgdL,na.rm=T),se=sd/sqrt(n()),CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se), n=n()) %>%
  ungroup()

#first plot cold data
#remove row for contemporary
nd2.cold <- nd2 %>% 
  filter(tempcat!="warm")

#subset summary dataset
loads.late.sum.cold <- loads.late.sum %>% 
  filter(tempcat!="warm")

lcomp.plot.freecold <- ggplot() + 
  geom_point(data=loads.late.sum.cold, aes(x=tempcat, mean, color=phase, size=n),position = position_jitterdodge(dodge.width=0.75, jitter.width=0.25), alpha=0.5) +
  geom_point(data=nd2.cold, aes(x=tempcat,y=fit,color=phase,fill=phase),size=5,position = position_dodge(width=0.75),pch=21,color="black") +
  geom_errorbar(data=nd2.cold, aes(x=tempcat,y=fit,ymin=fit-se.fit,ymax=fit+se.fit,fill=phase),width=0, linewidth=1, size=0.75, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), axis.title.x=element_blank(), axis.title.y =element_blank(), legend.title = element_blank(),legend.text=element_text(size=10)) +
  ylab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  scale_color_manual(values=c('#CB6D51','#198065'), labels=c("Historic","Contemporary")) +
  scale_x_discrete(label="cold sites") +
  scale_fill_manual(values=c('#CB6D51','#198065'),labels=c("Historic","Contemporary")) +
  coord_cartesian(ylim=c(-3.5,-0.5)) +
  guides(color="none") + 
  scale_size(range = c(2,4), limits = c(1,80), breaks = c(20,50,80), labels = c("<20","21-50","51-80")) +
  labs(tag = "A") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.15, 0.98))

lcomp.plot.freecold
lcomp.plot.freecold_nolegend <- lcomp.plot.freecold + theme(legend.position="none")
ggsave("figures/translocation/Load x phase x free.png", width=10, height=12, dpi=300, units = "cm")

#now plot warm sites
#remove row for contemporary
nd2.warm <- nd2 %>% 
  filter(tempcat!="cold")

#subset summary dataset
loads.late.sum.warm <- loads.late.sum %>% 
  filter(tempcat!="cold")

lcomp.plot.freewarm <- ggplot() +
  geom_point(data=nd2.warm, aes(x=tempcat,y=fit,color=phase, fill=phase),size=5,position = position_dodge(width=0.75),pch=21, color="black") +
  geom_errorbar(data=nd2.warm, aes(x=tempcat,y=fit,ymin=fit-se.fit,ymax=fit+se.fit,fill=phase),width=0, linewidth=1, size=0.75, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), axis.title.x=element_blank(), axis.title.y =element_blank(), legend.title = element_blank()) +
  ylab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  scale_color_manual(values=c('#CB6D51','#198065'), labels=c("Historic","Contemporary")) +
  scale_fill_manual(values=c('#CB6D51','#198065'),labels=c("Historic","Contemporary")) + 
  scale_x_discrete(label="warm sites") +
  coord_cartesian(ylim=c(-3.5,-0.5)) + 
  geom_point(data=loads.late.sum.warm, aes(x=tempcat, mean, color=phase, size=n),position = position_jitterdodge(dodge.width=0.75, jitter.width=0.25), alpha=0.5) +
  guides(color="none") + 
  scale_size(range = c(2,4), limits = c(1,80), breaks = c(20,50,80), labels = c("<20","21-50","51-80")) +
  labs(tag = "B") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.08, 0.98))

lcomp.plot.freewarm
lcomp.plot.freewarm_nolegend <- lcomp.plot.freewarm + theme(legend.position="none")

grobs <- ggplotGrob(lcomp.plot.freecold)$grobs
legend <- grobs[[which(sapply(grobs, function(x) x$name) == "guide-box")]]

s1<-plot_grid(lcomp.plot.freecold_nolegend ,lcomp.plot.freewarm_nolegend + theme(axis.text.y = element_blank(),axis.title.y = element_blank() ), nrow = 1,rel_heights = c(1/2,1/2))#label_x =.07
s1
#create plot grid that combines the extracted legend and both plots 
s2.compare<-plot_grid(legend,s1, nrow = 2,rel_heights = c(1/9, 8/9))#label_x =.07
s2.compare
ggsave("figures/translocation/Fig3AB_load_contemp vs historic.png",s2.compare, width=15, height=15, dpi=300, units = "cm")


#####C-D: histograms-----
#make histograms of raw data for historic vs. comtemporary data

#historic data first
freebat_dat_historic <- subset(loadcomp_latefree, phase!="late")
str(freebat_dat_historic)
#calculate means for each group
mu <- freebat_dat_historic %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(lgdL,na.rm=T)) 

freebat_dat_historic <- freebat_dat_historic %>%
  dplyr::mutate(across(tempcat, factor, levels=c("warm","cold")))
mu <- mu %>%
  dplyr::mutate(across(tempcat, factor, levels=c("warm","cold")))

load.histo <-ggplot(freebat_dat_historic, aes(x=lgdL,fill=tempcat)) + 
  geom_histogram(position="identity", alpha=0.5, color="black") +
  scale_fill_manual(values=c("firebrick3","cornflowerblue")) +
  theme_classic() +
  theme(text = element_text(size = 15),axis.title=element_text(size=15), title = element_text(size=10), legend.position = "none") +
  xlab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  ggtitle("Historic") +
  ylab("Number of individuals") +
  theme(plot.title = element_text(hjust = 0.5), axis.title.x=element_blank()) +
  geom_vline(data=mu, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_color_manual(values=c("firebrick3","cornflowerblue")) +
  scale_x_continuous(breaks=seq(-7,0,by=1),limits=c(-6,0.5)) +
  scale_y_continuous(breaks=seq(0,60,by=20), limits=c(0,60)) +
  labs(tag = "C") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.36, 0.86))
load.histo



#now plot contemporary
freebat_dat_contemp <- subset(loadcomp_latefree, phase!="early")
str(freebat_dat_contemp)
#calculate means for each group
mu1 <- freebat_dat_contemp %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(lgdL,na.rm=T)) 

freebat_dat_contemp <- freebat_dat_contemp %>%
  dplyr::mutate(across(tempcat, factor, levels=c("warm","cold")))

load.histo.contemp <-ggplot(freebat_dat_contemp, aes(x=lgdL,fill=tempcat)) + 
  geom_histogram(position="identity", alpha=0.5, color="black") +
  scale_fill_manual(values=c("firebrick3","cornflowerblue")) +
  theme_classic() +
  theme(text = element_text(size = 15),axis.title=element_text(size=15), title = element_text(size=10), legend.position = "none") +
  xlab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  ggtitle("Contemporary") +
  theme(plot.title = element_text(hjust = 0.5), axis.title.x =element_blank(), axis.title.y=element_blank()) +
  geom_vline(data=mu, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_color_manual(values=c("cornflowerblue","firebrick3")) +
  scale_x_continuous(breaks=seq(-6,0,by=1),limits=c(-6,0)) +
  labs(tag = "D") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.25, 0.86))
load.histo.contemp

#add common y axis label
x.grob <- textGrob(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads), 
                   gp=gpar(fontsize=12))

#combine plots
histo.plots <-cowplot::plot_grid(load.histo, load.histo.contemp, ncol = 2,nrow=1, rel_widths = c(0.85, 0.85))
histo.plots.labeled <- grid.arrange(arrangeGrob(histo.plots, bottom = x.grob))

ggsave("figures/translocation/contemp_historic_histos.png", width=20, height=15, dpi=300, units = "cm")
#combine with a&b
#top.panel <-cowplot::plot_grid(s2.compare, histo.plots.labeled, ncol = 2,nrow=1, rel_widths = c(1.0, 0.85))
#top.panel


#####E-F: contemporary comparison-----
#Model 15, Supplementary Table 15, experimental late hibernation fungal load data
lcomp.mod1 <- glmmTMB(lgdL ~ free * tempcat, data = loadcomp_lateexp)
summary(lcomp.mod1) 
lcomp.mod1_simresid <- simulateResiduals(lcomp.mod1)
plot(lcomp.mod1_simresid) 
emmeans(lcomp.mod1, specs = ~tempcat*free)
plot_model(lcomp.mod1, type = "int", terms = c("tempcat","free"))

#continous temp mod
lcomp.mod1.cont <- glmmTMB(lgdL ~ free * origin_temp, data = loadcomp_lateexp)
summary(lcomp.mod1.cont) 

marginal = lsmeans(lcomp.mod1,
                   ~ free*tempcat)
as.data.frame(marginal)

CLD = multcomp::cld(marginal,
                    alpha   = 0.05,
                    Letters = letters,
                    adjust  = "sidak")

nd <- crossing(tempcat = c("cold","warm"), free=c("N","Y"))
str(nd)
nd2 <- cbind(nd, predict(lcomp.mod1, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

#get mean fungal loads for each site 
loads.exp.sum <- loadcomp_lateexp %>%
  group_by(origin,free,tempcat) %>%
  dplyr::summarise(mean=mean(lgdL,na.rm=T),sd=sd(lgdL,na.rm=T),se=sd/sqrt(n()),CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se), n=n()) %>%
  ungroup()
#summarize total individuals sampled for free flying vs translocation caged bats
datasum <- loads.exp.sum %>%
  group_by(free) %>%
  dplyr::summarise(total=sum(n,na.rm=T)) %>%
  ungroup()

#add labels
loads.exp.sum$label <- NA
loads.exp.sum <- within(loads.exp.sum,label[tempcat == "cold" & free == "N"] <- "cold to warm")
loads.exp.sum <- within(loads.exp.sum,label[tempcat == "cold" & free == "Y"] <- "cold in situ")
loads.exp.sum <- within(loads.exp.sum,label[tempcat == "warm" & free == "N"] <- "warm to warmer")
loads.exp.sum <- within(loads.exp.sum,label[tempcat == "warm" & free == "Y"] <- "warm in situ")

nd2$label <- NA
nd2 <- within(nd2,label[tempcat == "cold" & free == "N"] <- "cold to warm")
nd2 <- within(nd2,label[tempcat == "cold" & free == "Y"] <- "cold in situ")
nd2 <- within(nd2,label[tempcat == "warm" & free == "N"] <- "warm to warmer")
nd2 <- within(nd2,label[tempcat == "warm" & free == "Y"] <- "warm in situ")

#get data for just cold sites
loads.exp.sumcold <- loads.exp.sum %>% 
  filter(tempcat!="warm") %>%
  ungroup()
nd2.cold <- nd2 %>% 
  filter(tempcat!="warm") %>%
  ungroup()

#reorder for plotting
nd2.cold <- nd2.cold %>%
  dplyr::mutate(across(label, factor, levels=c("cold in situ","cold to warm")))
loads.exp.sumcold <- loads.exp.sumcold %>%
  dplyr::mutate(across(label, factor, levels=c("cold in situ","cold to warm")))

cold_exp_names <- c(
  `cold in situ` = expression(paste("cold",italic("in situ"))),
  `cold to warm` = "cold to warm"
)


lcomp.plot.expcold <- ggplot() + 
  geom_point(data=loads.exp.sumcold, aes(x=label, y=mean, size=n),position = position_jitterdodge(dodge.width=0.75, jitter.width=0.3), alpha=0.5, color="#198065") +
  geom_point(data=nd2.cold, aes(x=label,y=fit,color=label,fill=label),size=5,position = position_dodge(width=0.75),pch=21,color="black",fill="#198065") +
  geom_errorbar(data=nd2.cold, aes(x=label,y=fit,ymin=fit-se.fit,ymax=fit+se.fit,fill=label),width=0, linewidth=1, size=0.75, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), axis.title.x=element_blank(), axis.title.y =element_blank(), legend.title = element_blank(), legend.text=element_text(size=10)) +
  ylab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  #coord_cartesian(ylim=c(-3.5,-1.0), expand=TRUE) +
  scale_y_continuous(limits=c(-3.5,-1.0), breaks=c(-1,-2,-3)) +
  guides(color="none") + 
  scale_size(range = c(2,6), limits = c(1,15), breaks = c(5,10,15),
             labels = c("<5","5-10","11-15")) + 
  labs(tag = "E") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.12, 0.98)) 
lcomp.plot.expcold

lcomp.plot.expcold_nolegend <- lcomp.plot.expcold + theme(legend.position="none")

ggsave("figures/translocation/Exp_loads_tdiff_cold.png", width=15, height=15, dpi=300, units = "cm")

#get data for warm sites
loads.exp.sumwarm <- loads.exp.sum %>% 
  filter(tempcat!="cold") %>%
  ungroup()
nd2.warm <- nd2 %>% 
  filter(tempcat!="cold") %>%
  ungroup()

lcomp.plot.expwarm <- ggplot() +
  geom_point(data=loads.exp.sumwarm, aes(x=label,y=mean, size=n),position = position_jitterdodge(dodge.width=0.75, jitter.width=0.4), alpha=0.5, color="#198065") +
  geom_point(data=nd2.warm, aes(x=label,y=fit,color=label,fill=label),size=5,position = position_dodge(width=0.75),pch=21,color="black",fill="#198065") +
  geom_errorbar(data=nd2.warm, aes(x=label,y=fit,ymin=fit-se.fit,ymax=fit+se.fit,fill=label),width=0, linewidth=1, size=0.75, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(legend.position = "none",text = element_text(size = 15), axis.title.x=element_blank(),axis.title.y=element_blank(), legend.title = element_blank()) +
  ylab(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads)) +
  coord_cartesian(ylim=c(-3.5,-1.0), expand=TRUE) +
  scale_y_continuous(breaks=c(-1,-2,-3)) +
  labs(tag = "F") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.08, 0.98)) 
lcomp.plot.expwarm
ggsave("figures/translocation/Exp_loads_warm.png", width=15, height=15, dpi=300, units = "cm")

#combine plots for experimental/contemporary cold vs warm
grobs <- ggplotGrob(lcomp.plot.expcold)$grobs
legend <- grobs[[which(sapply(grobs, function(x) x$name) == "guide-box")]]

s1<-plot_grid(lcomp.plot.expcold_nolegend ,lcomp.plot.expwarm + theme(axis.text.y = element_blank(),axis.title.y = element_blank() ), nrow = 1,rel_heights = c(1/2,1/2),hjust = -0.5, vjust=0)#label_x =.07
s1
#create plot grid that combines the extracted legend and both plots 
s2.exp<-plot_grid(legend,s1, nrow = 2,rel_heights = c(1/9, 8/9))#label_x =.07
s2.exp
#save experimental plots
ggsave("figures/translocation/Fig3EF_load_experimental.png",s2.exp, width=15, height=15, dpi=300, units = "cm")

#add common y axis label
y.grob <- textGrob(expression(Late ~ hibernation ~ log[10] ~ Pd ~ Loads), 
                   gp=gpar(fontsize=15),rot=90)

#combine all fungal load plots (a,b,e,f)
contemp.historic.plots <-cowplot::plot_grid(s2.compare, s2.exp, ncol = 1,nrow=2, rel_widths = c(0.85, 0.85))
contemp.historic.plots.labeled <- grid.arrange(arrangeGrob(contemp.historic.plots, left = y.grob))

#save multi plot
ggsave("figures/translocation/Fig3ABEF_contemp_historic_plots.png",contemp.historic.plots.labeled, width=15, height=20, dpi=300, units = "cm")


#####G: temperature difference-----
#plot the temp difference between early winter origin site temps and cage temps

#subset to just translocation exp data
loadcomp_exp <- subset(loadcomp, project %in% c('translocation'))%>% droplevels()
#subset to just experimental caged bats
loadcomp_caged <- subset(loadcomp_exp, free %in% c('N'))%>% droplevels()
str(loadcomp_caged)

diff.means <- loadcomp_caged %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(temp_diff,na.rm=T),sd=sd(temp_diff,na.rm=T),se=sd/sqrt(n()), CI_lower=mean-(1.96*se), CI_upper=mean+(1.96*se)) 

tempdiff.plot <- ggplot() +
  geom_col(data=loadcomp_caged, aes(x=tempcat,y=temp_diff, fill=tempcat), position = position_dodge(width=0.75)) +
  scale_color_manual(values=c("cornflowerblue","firebrick3")) +
  scale_fill_manual(values=c("cornflowerblue","firebrick3")) +
  geom_point(data=diff.means, aes(x=tempcat,y=mean),size=3) +
  geom_errorbar(data=diff.means, aes(x=tempcat,y=mean,ymin=mean-sd,ymax=mean+sd), width=0, position = position_dodge(width=0.75)) +
  theme_classic() +
  ylab("Temperature difference") +
  theme(text = element_text(size = 15), title = element_text(size=10), legend.position = "none", axis.title.x = element_blank()) +
  scale_y_continuous(breaks=seq(-0.5,4,by=0.5)) +
  scale_x_discrete(labels=c("cold to warm", "warm to warmer")) +
  labs(tag = "G") +
  theme(plot.tag = element_text(size=15, face="bold"),
        plot.tag.position = c(0.15, 0.98)) 
tempdiff.plot

#combine with c & d
right.panels <-cowplot::plot_grid(histo.plots.labeled, tempdiff.plot, ncol = 1,nrow=2, rel_widths = c(0.85, 0.85))
right.panels

plot_list <- list(contemp.historic.plots.labeled,right.panels)
#combine all fig 4 plots together
Fig3.plots <-grid.arrange(contemp.historic.plots.labeled,right.panels, ncol = 2,nrow=1, widths = c(1.5, 0.85))
Fig3.plots

#save multi plot
ggsave("figures/translocation/Fig3_plots.png",Fig3.plots, width=30, height=20, dpi=300, units = "cm")



####Extended data figures------
#####ED Fig. 8 - tissue invasion-----
#subset to all late hibernation data, live bats
batdat_late_alive <- subset(batdat_late, alive %in% c('Y'))%>% droplevels()
str(batdat_late_alive) #167 bats
batdat_late_alive$free <- as.factor(batdat_late_alive$free)

df_filtered <- batdat_late_alive %>%
  filter(!is.na(uv_photo))
#Model 16, Supplementary Table 16
uv.mod1  <- glmmTMB(uv_photo ~ free*tempcat, data = df_filtered, family = Gamma(link = "log"))
summary(uv.mod1) 
plot_model(uv.mod1, type = "pred", terms = c("tempcat","free"))

uv.mod.cont  <- glmmTMB(uv_photo ~ free*origin_temp + (1|siteID), data = df_filtered, family = Gamma(link = "log"))
summary(uv.mod.cont) 
plot_model(uv.mod.cont, type = "pred", terms = c("origin_temp","free"))

marginal = lsmeans(uv.mod1,
                   ~ free*tempcat)
as.data.frame(marginal)

CLD = multcomp::cld(marginal,
                    alpha   = 0.05,
                    Letters = letters,
                    adjust  = "sidak")
pairs(marginal,
      alpha=0.05,
      Letters=letters,
      adjust="sidak")
nd <- crossing(tempcat = c("cold","warm"),free=c("Y","N"))
nd2 <- cbind(nd, predict(uv.mod1, newdata = nd, type = "response", se = TRUE))
nd2 <- within(nd2, {
  PredictedProb <- fit
  LL <- fit - (1.96 * se.fit)
  UL <- fit + (1.96 * se.fit)
})
head(nd2)

nd2_sum <- nd2 %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(fit,na.rm=T),se=mean(se.fit,na.rm=T)) %>%
  ungroup()

uv.plot <- ggplot() +
  geom_point(data=df_filtered, aes(x=tempcat, y=uv_photo, fill=tempcat, shape=free), size=3, alpha=0.5, position = position_jitterdodge(dodge.width=0.75,jitter.width = 0.25), color="black") +
  geom_point(data=nd2, aes(x=tempcat, y=fit, shape=free), size=3, position = position_dodge(width=0.75), fill="black") +
  geom_errorbar(data=nd2, aes(x=tempcat, y=fit, ymin=fit-se.fit,ymax=fit+se.fit, shape=free),width=0, size=1, position = position_dodge(width=0.75)) +
  theme_classic() +
  theme(legend.position = "top",text = element_text(size = 15), axis.title.x=element_blank(), legend.text = element_text(size=10), legend.title = element_text(size=10)) +
  scale_color_manual(values=c("cornflowerblue","firebrick4")) +
  scale_fill_manual(values=c("cornflowerblue","firebrick4")) +
  ylab("Proportion infected wing tissue") +
  guides(fill="none", color="none", shape=guide_legend(title="Status")) +
  scale_shape_manual(values=c(21,24),labels=c("caged","free-flying"))
uv.plot
ggsave("figures/translocation/EDFig8_UV_tempcat_transbats.png", width=20, height=15, dpi=300, units = "cm")



####Figure 4 ------
#####population distributions-----

#calculate means for each group
mylupop1$Precountlog <- log10(mylupop1$Precount)

mylupop.stats <- mylupop1 %>%
  group_by(SiteID,tempcat) %>%
  dplyr::summarise(mean=mean(Precountlog,na.rm=T)) %>%
  ungroup()

mylupop.warm <- subset(mylupop.stats, tempcat!="cold")
mylupop.cold <- subset(mylupop.stats, tempcat!="warm")

mu.warm <- mylupop.warm %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 
mu.cold <- mylupop.cold %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 


#split density plots
prewnscount.density.cold <- ggplot(mylupop.cold, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"Pre-WNS colony count")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.6) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.cold, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("cornflowerblue")) +
  scale_color_manual(values=("cornflowerblue"))
prewnscount.density.cold
ggsave("figures/translocation/PreWNS density cold_w tip.png", width=15, height=15, dpi=300, units = "cm")


prewnscount.density.warm <- ggplot(mylupop.warm, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"Pre-WNS colony count")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.6) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.warm, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("firebrick4")) +
  scale_color_manual(values=("firebrick4"))
prewnscount.density.warm
ggsave("figures/translocation/PreWNS density warm_w tip.png", width=15, height=15, dpi=300, units = "cm")

#all data
mylupop.stats.all <- mylupop1 %>%
  group_by(SiteID) %>%
  dplyr::summarise(mean=mean(Precountlog,na.rm=T)) %>%
  ungroup()

prewnscount.density <- ggplot(mylupop.stats.all, aes(mean), color="black") +
  geom_density(alpha=0.75,fill="black") +
  xlab(expression(Log[10]~"Pre-WNS colony count")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.4) +
  theme(legend.position = "none",
        text = element_text(size = 20))

prewnscount.density
ggsave("figures/translocation/PreWNS density_all data.png", width=15, height=15, dpi=300, units = "cm")

#wns minimum plots
#use dataset without tippy
mylupop1_noMW1$wnsminlog <- log10(mylupop1_noMW1$wnsmin)
mylupop1$wnsminlog <- log10(mylupop1$wnsmin)

popmin.stats <- mylupop1 %>%
  group_by(SiteID, tempcat) %>%
  dplyr::summarise(mean=mean(wnsminlog,na.rm=T))%>%
  ungroup()

popmin.warm <- subset(popmin.stats, tempcat!="cold")
popmin.cold <- subset(popmin.stats, tempcat!="warm")

mu.warm <- popmin.warm %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 
mu.cold <- popmin.cold %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 


wnsmin.density.cold <- ggplot(popmin.cold, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"post-WNS minimum")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.3) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.cold, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("cornflowerblue")) +
  scale_color_manual(values=("cornflowerblue"))
wnsmin.density.cold

ggsave("figures/translocation/PostWNS density cold_w tip.png", width=15, height=15, dpi=300, units = "cm")


wnsmin.density.warm <- ggplot(popmin.warm, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"Post-WNS minimum")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.warm, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("firebrick4")) +
  scale_color_manual(values=("firebrick4"))
wnsmin.density.warm

ggsave("figures/translocation/PostWNS density warm_w tip.png", width=15, height=15, dpi=300, units = "cm")


#recovery plots
#current colony count
mylupop1_noMW1$rec_countlog <- log10(mylupop1_noMW1$rec_count)
mylupop1$rec_countlog <- log10(mylupop1$rec_count)

pop.rec.stats <- mylupop1 %>%
  group_by(SiteID, tempcat) %>%
  dplyr::summarise(mean=mean(rec_countlog,na.rm=T))%>%
  ungroup()

mylupop.rec.warm <- subset(pop.rec.stats, tempcat!="cold")
mylupop.rec.cold <- subset(pop.rec.stats, tempcat!="warm")


mu.warm <- mylupop.rec.warm %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 
mu.cold <- mylupop.rec.cold %>%
  group_by(tempcat) %>%
  dplyr::summarise(mean=mean(mean,na.rm=T)) 


current.density.cold <- ggplot(mylupop.rec.cold, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"current colony count")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.4) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.cold, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("cornflowerblue")) +
  scale_color_manual(values=("cornflowerblue"))
current.density.cold

ggsave("figures/translocation/current density cold.png", width=15, height=15, dpi=300, units = "cm")


current.density.warm <- ggplot(mylupop.rec.warm, aes(mean, fill = tempcat, color=tempcat)) +
  geom_density(alpha=0.5) +
  xlab(expression(Log[10]~"current colony count")) +
  theme_classic() +
  scale_x_continuous(breaks=seq(1,6,by=1),labels=c(1,2,3,4,5,6),limits=c(1,6)) +
  ylim(0.0,0.4) +
  theme(legend.position = "none",
        text = element_text(size = 20)) +
  geom_vline(data=mu.warm, aes(xintercept=mean, color=tempcat), linetype="dashed") +
  scale_fill_manual(values=("firebrick4")) +
  scale_color_manual(values=("firebrick4"))
current.density.warm

ggsave("figures/translocation/current density warm.png", width=15, height=15, dpi=300, units = "cm")

