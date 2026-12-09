#Data Assignment 2

rm(list=ls())
setwd("~/Desktop/Work Macbook/HPM Quarter 1/Biostats 211A/Data Analysis 2")
df <- read.csv("cdi_data-2.csv")

#variable transformations
crimerate_1000 <-(df$crimes/df$pop)*1000
docrate_1000 <-(df$docs/df$pop)*1000
bedrate_1000 <-(df$beds/df$pop*1000)
popdensity <- (df$pop/df$area)

log_popdensity <- log(popdensity)
log_docrate <- log(docrate_1000)

df$region <-factor(df$region, levels = 1:4, labels = c("Northeast", "North Central", "South", "West"))
df$crimerate_1000 <- crimerate_1000
df$docrate_1000 <- docrate_1000
df$bedrate_1000 <- bedrate_1000
df$popdensity <- popdensity
df$log_popdensity <- log_popdensity
df$log_docrate <- log_docrate
#marginal distributions
hist(crimerate_1000, seq(0, 300, by=25), xlab = "Crime Rate per 1000 Persons", main = "Crime Rate Across Cities")
boxplot(crimerate_1000, main = "Crime Rate Across Cities", ylab = "Crime Rate per 1000 Persons")
boxplot(crimerate_1000 ~ df$region, main = "Crime Rate Across Cities, by Region", ylab = "Crime Rate per 1000 Persons", xlab= "Region of U.S.")

#pairwise relationships
install.packages("GGally")
library(GGally)
ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), columnLabels = c("pop density", "pop age 18-34", "pop age 65+", "% hsgrad", "% bagrad", "% poverty", "% unemp", "per capita income", "physician rate", "hosp bed rate", "crime rate"))

#add loess curve
ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#GGpairs with log-transformed variables 
ggpairs(df, columns = c("crimerate_1000", "pop18", "log_popdensity", "log_docrate", "bedrate_1000", "hsgrad", "bagrad", "poverty", "unemp", "pcincome"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#load packages 
library(dplyr) 
library(ggplot2)
library(MASS)
library(olsrr) #alternate leverage vs residuals plot
library(car) #VIF function

#model 1 with all variables
model1 <- lm(crimerate_1000~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome, data=df)
summary (model1)
vif(model1) #VIF 5.72 for pcincome, 6.7 for bagrad

#model 2 determined using AIC
stepAIC(model1,direction="backward") 
#lowest AIC=2684.59 for backward model: crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp

nullmodel<-lm(crimerate_1000~1,data=df)
stepAIC(nullmodel,direction="forward",
        scope=list(lower=nullmodel,upper=~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome))

for.model<-stepAIC(nullmodel,direction="forward",
                   scope=list(lower=nullmodel,upper=~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome),trace=FALSE)
summary(for.model)
#lowest AIC=2684.59 for forward model: crimerate_1000 ~ poverty + log_popdensity + log_docrate + pop18 + unemp

model2 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp, data=df)
summary(model2)
vif(model2) #all VIF < 2

#plot outliers and leverage for model 2
df$stud.res<-studres(model2)
df$lev<-hatvalues(model2)

ggplot(df,aes(x=lev,y=stud.res,label=cty)) + geom_point(color="blue") + geom_text(size=3) + geom_hline(yintercept=c(-2,2),linetype="dashed") + geom_vline(xintercept=c(2*mean(df$lev),3*mean(df$lev)),linetype="dashed") + theme_bw()


#testing some random interactions with ancova: poverty x unemployment, poverty x hsgrad, poverty x region
summary(aov(crimerate_1000 ~poverty*unemp,data=df))
summary(aov(crimerate_1000 ~poverty*hsgrad,data=df))
summary(aov(crimerate_1000 ~poverty*region,data=df)) #this one had the lowest p-value, so going to focus here

ancova_model<-aov(crimerate_1000 ~region*poverty,data=df)
summary(ancova_model)
#H_0: crime rate is equal in all regions after adjusting for poverty

adjmeans.ancova<-lsmeans(ancova_model,~region)
summary(adjmeans.ancova)

#model 3 with region considered
model3 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp +region, data=df)

#model 4 with interaction between region*poverty
model4 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + pop18 + unemp +region*poverty, data=df)
summary(model4)
anova(model2, model3, model4)    # F-test for the interaction
AIC(model2, model3, model4) #shows that model 4 has the lowest AIC
#plot to show violation of slopes
ggplot(df,aes(x=poverty,y=crimerate_1000,color=as.factor(region))) + geom_point() + geom_smooth(method="lm") + theme_bw()
par(mfrow=c(2,2))
plot(model4)
par(mfrow=c(1,1))
#Residuals vs. fitted with evidence of nonlinearity, residuals vs. leverage with 6 highly influential with high leverage
#and high standardized residual
#QQ-plot with departure from residual normality in upper tail, and scale-location w/ e/o heteroscedasticity.
summary(influence.measures(model4))
#6; cov.r, cookd, and hat influential. 
#sensitivity test of models 3 and 4 with obs 6 removed 
model3wo6 <- update(model3, subset=-6)
model4wo6 <- update(model4, subset=-6)
#Summary model 3wo6 and assumptions
summary(model3wo6)
par(mfrow=c(2,2))
plot(model3wo6)
par(mfrow=c(1,1))
#all  predictors statistically significant
#R^2=0.5666, AdjR^2=0.5585
#Residuals vs. fitted with evidence of nonlinearity, QQ with departure from residual normality in 
# upper tail but improved, scale-location w/ improved heteroscedasticity but still present, residuals vs. leverage with 123, 405, and 128
# possibly influential but not as influential as 6.


#Summary model 4wo6
summary(model4wo6)
#R^2=.5736, AdjR^2=0.5627
#None of the interaction terms are statistically significant after removing 6
#Statistically significant predictors; log_docrate, log_popdensity, pop18, regionS, regionW, poverty
par(mfrow=c(2,2))
plot(model4wo6)
par(mfrow=c(1,1))
#Mild evidence of nolinearity, still some deviation in tail of QQ plot from residual normality,
#scale-location with heteroscedasticity but improved, residuals vs. lvg now w/ 123, 128, 405 indicated
#Regression diagnostics similar to 3wo6 even with interaction terms
AIC(model3, model4)
anova(model3, model4)
AIC(model3wo6, model4wo6)
anova(model3wo6, model4wo6)
#A1C model 3 3853.696, 3841.191
#AIC model 4 3719.111,3717.904


#Model 5:log-transformation of outcome
log_crimerate_1000 <- log10(crimerate_1000)
model5 <- update(model4,log_crimerate_1000~. )
summary(model5)
#R^2=0.5122, AdjR^2=0.4996
#log_docrate, log_popdensity, regionNC,S,W,poverty,interaction btw S and poverty sig
par(mfrow=c(2,2))
plot(model5)
#Resid vs. fitted with improvement of nonlinearity although 
# some downward curvature at higher values, QQ now with deviation on both tails (deviation from normality
#worse on lower tail), scale-location w/ improved  heteroscedasticity
#Residuals vs. levg with 6(although smaller standardized residual), 407, and 362 and poss influentials 


#Model 6: log-transformation of outcome without poverty:region interaction
model6 <- update(model5, .~.-region:poverty)
summary(model6)
#R^2=0.5039, AdjR^2=0.4946
#logdocrate, logpopdens, unemp, NC/S/W, and poverty significant
anova(model6,model5) #F-statistic p= 0.06473; no statistically sig improvement in model fit
AIC(model6,model5)
#A1c of model5 slightly better than 6; but only diff of 1.43
plot(model6)
#continued downward curv of residual vs. fitted at higher values; more qqdeviation on lower and higher tails
#Scale-location w/ continued improvement of heteroscedasticity from original outcome
#models, res vs. lev with 6, 405, 407 as poss influentials 
vif(model5)
vif(model6)
#Reduction in multicollinearity after removal of interaction term btw region and poverty





model6allquad <- update(model6povdocquad,
                        .~.+pop18squared)

summary(model6allquad)
anova(model6povdocquad, model6allquad)
AIC(model6povdocquad, model6allquad)
vif(model6allquad)

par(mfrow=c(2,2))
plot(model6allquad)
#R^2=0.5296, AdjR^2=0.5175
#All predictors statistically significant, including all 3 quadratic terms.
#Addition of quadratic term for pop18 to model6povdocquad significantly improves fit (F=6.1263, p=0.01371).
#Reduction in AIC from 341.7721 to 337.5187.

#Structural multicollinearity, esp for pop18 and pop18squared (VIFs>50).

#Mean-centering (full sample means retained for sensitivity analyses)
poverty_mc <- df$poverty-mean(df$poverty)
pop18_mc <- df$pop18-mean(df$pop18)
log_docrate_mc <-log_docrate-mean(log_docrate)

poverty_mcsquared <- poverty_mc^2
pop18_mcsquared <- pop18_mc^2
log_docrate_mcsquared <- log_docrate_mc^2

df$poverty_mc <- poverty_mc
df$pop18_mc <- pop18_mc
df$log_docrate_mc <- log_docrate_mc
df$poverty_mcsquared <- poverty_mcsquared
df$pop18_mcsquared <- pop18_mcsquared
df$log_docrate_mcsquared <- log_docrate_mcsquared

#Mean-centered with all quadratic terms

model6mc <- update(model6allquad, .~.
                   -poverty -povertysquared 
                   -pop18squared -pop18
                   -log_docrate -log_docratesquared
                   +poverty_mc +poverty_mcsquared
                   +pop18_mc +pop18_mcsquared
                   +log_docrate_mc +log_docrate_mcsquared)
                   
                   
summary(model6mc)
vif(model6mc)
AIC (model6allquad, model6mc)
plot(model6mc)

#R^2=0.5296, AdjR^2=0.5175
#All slope coefficients statistically sig; reduced VIFs following mean-centering

#R^2, AdjR^2, AIC, regression diagnostics all the same
#Sensitivity analysis of influential observations
par(mfrow=c(1,1))

cook <- cooks.distance(model6mc)
top5cook <- order(cook, decreasing=TRUE)[1:5]
top5cook

plot(cook, type="h",
     main="Cook's Distance",
     xlab="Observation",
     ylab="Cook's Distance",
     ylim=c(0,max(cook)*1.2))

abline(h=4/nobs(model6mc), col="red", lty=2) #screening threshold

text(top5cook, cook[top5cook],
     labels=top5cook, pos=3, cex=0.8)

#Five observations with largest Cook's distances:
#405, 6, 337, 407, 362
df[top5cook,]


#Sensitivity analyses

model6mcwo6 <- update(model6mc, subset=-6)
summary(model6mcwo6)
#R^2=.5292, AdjR^2=0.517
model6wot5cook <- update(model6mc, subset=-top5cook)
summary(model6wot5cook)

par(mfrow=c(2,2))
plot(model6wot5cook)
par(mfrow=c(1,1))


#Final model selection
model7 <- update(model6mc, .~.-pop18_mcsquared)
summary(model7)
vif(model7)
par(mfrow=c(2,2))
plot(model7)
AIC(model6mc, model7)
#R^2=0.5229, AdjR^2=0.5118; AIC=341.7721
#Higher AIC (+4.25) and lower AdjR^2 (-0.0057) vs model6mc
#Similar diagnostics: some curvature, QQ lower tail departure, mild heteroscedasticity
#Low VIFs; favor parsimony and robustness given sensitivity of quadratic pop18
#Retain all 440 obs in final model
par(mfrow=c(1,1))
#Sensitivity analysis
model7wo6 <- update(model7, subset=-6)
model7sens <- update(model7, subset=-top5cook)

summary(model7wo6)
summary(model7sens)


###Final Model
model_final <- model7

summary(model_final)
confint(model_final)
vif(model_final)


