#Data Assignment 2

rm(list=ls())
setwd("/Users/hannahtongli/Desktop/PREV MED/MS Health Policy/BIOSTAT 211A/HW/data analysis 2")
df <- read.csv("cdi_data-2.csv")

crimerate_1000 <-(df$crimes/df$pop)*1000
docrate_1000 <-(df$docs/df$pop)*1000
bedrate_1000 <-(df$beds/df$pop*1000)
popdensity <- (df$pop/df$area)

df$docrate_1000   <- docrate_1000
df$bedrate_1000   <- bedrate_1000
df$popdensity     <- popdensity
df$crimerate_1000 <- crimerate_1000

log_popdensity <- log(popdensity)
df$log_popdensity <- log_popdensity

log_docrate <- log(df$docrate_1000)
df$log_docrate <- log_docrate

df$region <-factor(df$region, levels = 1:4, labels = c("Northeast", "North Central", "South", "West"))

#marginal distributions
hist(crimerate_1000, seq(0, 300, by=25), xlab = "Crime Rate per 1000 Persons", main = "Crime Rate Across Cities")
boxplot(crimerate_1000, main = "Crime Rate Across Cities", ylab = "Crime Rate per 1000 Persons")
boxplot(crimerate_1000 ~ df$region, main = "Crime Rate Across Cities, by Region", ylab = "Crime Rate per 1000 Persons", xlab= "Region of U.S.")

#add to paper
hist(popdensity, seq(0, 35000, by=1000), xlab = "Population per Square Mile of Land Area", main = "Distribution of Population Density")

hist(df$pop18, xlab= "Percent of total population in age range 18-34", main="% Population Age 18-34 Across Cities")
boxplot(df$pop18, ylab= "Percent of total population in age range 18-34", main="% Population Age 18-34 Across Cities")

hist(df$pop65, xlab= "Percent of total population age 65+", main="% Population Age 65+ Across Cities")
boxplot(df$pop65, ylab= "Percent of total population age 65+", main="% Population Age 65+ Across Cities")

#pairwise relationships
install.packages("GGally")
library(GGally)

ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), columnLabels = c("pop density", "pop age 18-34", "pop age 65+", "% hsgrad", "% bagrad", "% poverty", "% unemp", "per capita income", "physician rate", "hosp bed rate", "crime rate"))

#add loess curve
ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#log pop denisty less skewed than pop density
ggpairs(df, columns = c("crimerate_1000", "log_popdensity", "popdensity"))

#included log terms
ggpairs(df, columns = c("crimerate_1000", "pop18", "log_popdensity", "log_docrate", "bedrate_1000", "hsgrad", "bagrad", "poverty", "unemp", "pcincome"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#models
library(dplyr) 
library(ggplot2)
library(MASS)
library(olsrr) #alternate leverage vs residuals plot
library(car) #VIF function

#model 1 with all variables
model_all <- lm(crimerate_1000~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome, data=df)
summary (model_all)
vif(model_all) #VIF 5.72 for pcincome, 6.7 for bagrad
stepAIC(model_all,direction="backward") 
#lowest AIC=2684.59 for crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp

#model 2 determined using AIC
back.model<-stepAIC(model_all,direction="backward",trace=TRUE)
nullmodel<-lm(crime_1000~1,data=df)
stepAIC(nullmodel,direction="forward", scopethi=list(lower=nullmodel,upper=~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome))

model2 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp, data=df)
summary(model2)
vif(model2) #all VIF < 2

#plot outliers and leverage for model 2
df$stud.res<-studres(model2)
df$lev<-hatvalues(model2)

ggplot(df,aes(x=lev,y=stud.res,label=cty)) + geom_point(color="blue") + geom_text(size=3) + geom_hline(yintercept=c(-2,2),linetype="dashed") + geom_vline(xintercept=c(2*mean(df$lev),3*mean(df$lev)),linetype="dashed") + theme_bw()

#remove outliers
df_nooutliers<- df %>% filter(!id %in% c(6,188,128))

> model_nooutliers <- lm(crimerate_1000 ~ log_docrate + log_popdensity + hsgrad + poverty, data = df_nooutliers)
> summary (model_nooutliers)

ggpairs(df_nooutliers,
        columns = c("crimerate_1000", "pop18", "log_popdensity", "log_docrate",
                    "bedrate_1000", "hsgrad", "bagrad", "poverty", "unemp", "pcincome"),
        lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))


#testing interactions with ancova: poverty x unemployment, poverty x hsgrad, poverty x region
summary(aov(crimerate_1000 ~poverty*unemp,data=df))
summary(aov(crimerate_1000 ~poverty*hsgrad,data=df))
summary(aov(crimerate_1000 ~poverty*region,data=df))

ancova_model<-aov(crimerate_1000 ~region*poverty,data=df)
summary(ancova_model)
#H_0: crime rate is equal in all regions after adjusting for poverty

Df Sum Sq Mean Sq F value   Pr(>F)    
region           3  59181   19727  39.377  < 2e-16 ***
  poverty          1  39730   39730  79.304  < 2e-16 ***
  region:poverty   3  12513    4171   8.326 2.15e-05 ***
  Residuals      432 216423     501                     
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

adjmeans.ancova<-lsmeans(ancova_model,~region)
summary(adjmeans.ancova)

> summary(adjmeans.ancova)
region        lsmean   SE  df lower.CL upper.CL
Northeast       50.8 2.64 432     45.6     55.9
North Central   54.3 2.22 432     49.9     58.6
South           67.9 1.91 432     64.2     71.7
West            60.4 2.57 432     55.4     65.5

#model 3 with region considered
model3 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp +region, data=df)

#model 4 with interaction between region*poverty
model4 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + pop18 + unemp +region*poverty, data=df)

#plot to show violation of slopes
ggplot(df,aes(x=poverty,y=crimerate_1000,color=as.factor(region))) + geom_point() + geom_smooth(method="lm") + theme_bw()

#irrelevant became all relationships look linear? 
#fit a regression model with quadratic and cubic trends
df$popsquared <-df$popdensity^2
df$popcubed <-df$popdensity^3

model.polynomial<-lm(crimerate_1000~popdensity+popsquared+popcubed,data=df)
summary(model.polynomial) 

model.polynomial2<-lm(crimerate_1000~popdensity,data=df)
summary(model.polynomial2)

model.polynomial3<-lm(crimerate_1000~popdensity+popsquared,data=df)
summary(model.polynomial3) 

crPlots(model.polynomial) #no polynomial trends, keep original... 
crPlots(model.polynomial2)
crPlots(model.polynomial3) 
