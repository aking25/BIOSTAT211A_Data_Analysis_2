#Data Assignment 2

rm(list=ls())
setwd("~/Desktop/Work Macbook/HPM Quarter 1/Biostats 211A/Data Analysis 2")
df <- read.csv("cdi_data-2.csv")

#Assessment of missingness
dim(df)
colSums(is.na(df))
#440 obs, 17 variables, no missing data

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

#Check positivity of log-transformed variables
stopifnot(all(crimerate_1000 > 0), all(docrate_1000 > 0),
          all(popdensity > 0), !anyNA(df$region))
#marginal distributions
hist(crimerate_1000, seq(0, 300, by=25), xlab = "Crime Rate per 1000 Persons", main = "Crime Rate Across Counties")
boxplot(crimerate_1000, main = "Crime Rate Across Counties", ylab = "Crime Rate per 1000 Persons")
boxplot(crimerate_1000 ~ df$region, main = "Crime Rate Across Counties, by Region", ylab = "Crime Rate per 1000 Persons", xlab= "Region of U.S.")

#Marginal distributions of continuous predictors
predictors <- df[,c("popdensity", "pop18", "pop65", "hsgrad", "bagrad",
                    "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000")]
summary(predictors)
sapply(predictors, sd)
summary(crimerate_1000)
sd(crimerate_1000)
par(mfrow=c(2,5), mar=c(3,3,2,1))
for (i in names(predictors)) {
  hist(predictors[[i]], main=i, xlab=i)
}
for (i in names(predictors)) {
  boxplot(predictors[[i]], main=i)
}
par(mfrow=c(1,1), mar=c(5.1,4.1,4.1,2.1))

#pairwise relationships
#install.packages("GGally")
library(GGally)
ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), columnLabels = c("pop density", "pop age 18-34", "pop age 65+", "% hsgrad", "% bagrad", "% poverty", "% unemp", "per capita income", "physician rate", "hosp bed rate", "crime rate"))

#add loess curve
ggpairs(df, columns = c("popdensity", "pop18", "pop65", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "docrate_1000", "bedrate_1000", "crimerate_1000"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#GGpairs with log-transformed variables
ggpairs(df, columns = c("pop18", "pop65", "log_popdensity", "log_docrate", "bedrate_1000", "hsgrad", "bagrad", "poverty", "unemp", "pcincome", "crimerate_1000"), lower = list(continuous = wrap("smooth_loess", alpha = 0.3, size = 0.8, color = "blue")))

#load packages
library(dplyr)
library(ggplot2)
library(MASS)
##library(olsrr) #alternate leverage vs residuals plot (not used)
library(car) #VIF function
library(lsmeans) #Adjusted regional means

#model 1 with all variables
model1 <- lm(crimerate_1000~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome, data=df)
summary (model1)
vif(model1) #VIF 5.72 for pcincome, 6.7 for bagrad

#model 2 determined using AIC
back.model <- stepAIC(model1,direction="backward")
summary(back.model)
#lowest stepAIC criterion=2684.59 for backward model: crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp

nullmodel<-lm(crimerate_1000~1,data=df)
for.model<-stepAIC(nullmodel,direction="forward",
                   scope=list(lower=nullmodel,upper=~log_docrate+bedrate_1000+log_popdensity+hsgrad+poverty+pop18+pop65+bagrad+unemp+pcincome),trace=FALSE)
summary(for.model)
#lowest stepAIC criterion=2684.59 for forward model: crimerate_1000 ~ poverty + log_popdensity + log_docrate + pop18 + unemp

model2 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp, data=df)
summary(model2)
vif(model2) #all VIF < 2

#plot outliers and leverage for model 2
df$stud.res<-rstudent(model2)
df$lev<-hatvalues(model2)

ggplot(df,aes(x=lev,y=stud.res,label=cty)) + geom_point(color="blue") + geom_text(size=3) + geom_hline(yintercept=c(-2,2),linetype="dashed") + geom_vline(xintercept=c(2*mean(df$lev),3*mean(df$lev)),linetype="dashed") + theme_bw()


#ANOVA: differences in mean crime rate across regions
region_anova <- aov(crimerate_1000~region,data=df)
summary(region_anova)
TukeyHSD(region_anova)

#Exploring interactions: poverty x unemployment, poverty x hsgrad, poverty x region
summary(aov(crimerate_1000 ~poverty*unemp,data=df))
summary(aov(crimerate_1000 ~poverty*hsgrad,data=df))
summary(aov(crimerate_1000 ~poverty*region,data=df)) #this one had the lowest p-value, so going to focus here

ancova_model<-aov(crimerate_1000 ~region*poverty,data=df)
summary(ancova_model)
#H_0 for interaction: equal poverty slopes across regions

#Adjusted regional means at mean poverty; region differences depend on poverty
adjmeans.ancova<-lsmeans(ancova_model,~region, at=list(poverty=mean(df$poverty)))
summary(adjmeans.ancova)

#model 3 with region considered
model3 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + poverty + pop18 + unemp +region, data=df)

#model 4 with interaction between region*poverty
model4 <- lm(crimerate_1000 ~ log_docrate + log_popdensity + pop18 + unemp +region*poverty, data=df)
summary(model4)
anova(model2, model3)    # F-test for addition of region
anova(model3, model4)    # F-test for the interaction
AIC(model2, model3, model4) #shows that model 4 has the lowest AIC
#plot to assess differences in slopes by region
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
AIC(model3wo6, model4wo6)
#AIC models 3 and 4: 3853.696, 3841.191
#AIC models 3wo6 and 4wo6: 3719.111, 3717.904
anova(model3wo6, model4wo6)
#Interaction significant with all obs (p=0.0004354), not after exclusion of 6 (p=0.07132)
#Sensitivity of interaction to obs 6


#Model 5: natural log-transformation of outcome
log_crimerate_1000 <- log(crimerate_1000)
model5 <- update(model4,log_crimerate_1000~. )
summary(model5)
#R^2=0.5122, AdjR^2=0.4996
#log_docrate, log_popdensity, regionNC,S,W,poverty,interaction btw S and poverty sig
#Region main effects evaluated at poverty=0; poverty coefficient for Northeast
par(mfrow=c(2,2))
plot(model5)
#Resid vs. fitted with improvement of nonlinearity although
# some downward curvature at higher values, QQ now with deviation on both tails (deviation from normality
#worse on lower tail), scale-location w/ improved  heteroscedasticity
#Residuals vs. levg with 6(although smaller standardized residual), 407, and 362 and poss influentials


#Model 6: log-transformation of outcome without poverty interaction
model6 <- update(model5, .~.-region:poverty)
summary(model6)
#R^2=0.5039, AdjR^2=0.4946
#logdocrate, logpopdens, unemp, NC/S/W, and poverty significant
anova(model6, model5) #Partial F-test p=0.06473; no statistically sig improvement in fit w/ interaction
AIC(model6,model5)
#AIC of model5 slightly better than 6 (353.5509 vs 354.9818); only diff of 1.43
plot(model6)
#continued downward curve of residual vs. fitted at higher values; more qq deviation on lower and higher tails
#Scale-location w/ continued improvement of heteroscedasticity from original outcome
#models, res vs. lev with 6, 405, 407 as poss influentials
vif(model5)
vif(model6)
#Reduction in multicollinearity after removal of interaction term btw region and poverty


###Polynomial term analysis
#Possible candidates for quadratic term: log_popdensity, log_docrate, pop18 (less so?), poverty
#Exploring quadratic log_popdensity
logpopsquared <-log_popdensity^2
model6popquad <- update(model6, .~.+logpopsquared)
summary(model6popquad)
#R^2=.5048, AdjR^2=0.4945
anova(model6, model6popquad)
#Partial F-test=0.8591, p=0.3545
AIC (model6, model6popquad)
#AIC slightly increases with model6popquad (354.9818 to 356.1035)
par(mfrow= c(2,2))
plot(model6popquad)
#Worsened curvature of residual vs. fitted; more QQ lower tail deviation compared to model 6
vif(model6popquad)
#Increased structural multicollinearity btw log_popdensity and logpopsquared

#Do not retain quadratic log_popdensity

#Exploring quadratic log_docrate
log_docratesquared <- log_docrate^2
model6docquad <- update(model6, .~.+log_docratesquared)
summary(model6docquad)
anova(model6, model6docquad)
AIC (model6, model6docquad)
vif (model6docquad)

par(mfrow=c(2,2))
plot(model6docquad)

#AIC improves; VIFs still less than 5, partial F-test significant F=9.0006 with p of 0.002856
#Improvement of residual vs. fitted; QQ-residuals now with lower tail significant deviation of normality,
#somewhat improved heteroscedasticity, continued poss influential obs 405, 407, 6. High lev obs with low residual also noted.
#Consider retaining quadratic log_docrate

#Exploring quadratic poverty
povertysquared <- df$poverty^2
model6povquad <- update(model6, .~.+povertysquared)
summary(model6povquad)
anova(model6, model6povquad)
#Partial f-test with F-stat 10.123, p-value of 0.001571
AIC (model6, model6povquad)
#AIC improves with model6povquad
vif(model6povquad)
#VIF >5 but expected 2/2 structural multicollinearity btw pov and pov^2
par(mfrow=c(2,2))
plot(model6povquad)
#Similar to last plot, still dev of normality and curvature with higher vals of resid vs. fitted,
#persistent heteroscedasticity
#several obs with increased leverage in resid vs. levg
#Consider retaining quadratic poverty



#Model with both quadratic terms
model6povdocquad <- update(model6, .~.+povertysquared +log_docratesquared)
summary(model6povdocquad)
#R^2=0.5229, AdjR^2=0.5118
anova(model6, model6povdocquad)
anova(model6povquad, model6povdocquad)
anova(model6docquad, model6povdocquad)
#Joint partial F-test=8.5559, p=0.0002272
#Sig improvement w/ addition of each quadratic term to model w/ other term
#p=0.0091712 for log_docrate squared, p=0.0049894 for poverty squared

AIC(model6, model6povquad, model6docquad, model6povdocquad)
#AIC improves with both quadratic terms compared to either individually and against model 6
vif(model6povdocquad)
#VIFs for poverty and povertysquared >5; structural multicollinearity
par(mfrow=c(2,2))
plot(model6povdocquad)
#Still maintained curvature on upper tail in res vs. fitted but improved; lower tails residual violate normality, cont high levg, mild
#heteroscedasticity improved
#Consider retaining both quadratic terms and mean-centering


#Exploring pop18
pop18squared <- df$pop18^2
model6agequad <- update(model6, .~.+pop18squared)

summary(model6agequad)
anova(model6, model6agequad)
#Significant p-value of partial-F test with F=5.256, p=0.02235
AIC(model6, model6agequad)
#AIC improves to 351.6361
vif(model6agequad)
#VIF for pop18square and pop18 high as expected
par(mfrow=c(2,2))
plot(model6agequad)
#Pretty similar to other quadratic models; continued departure from linearity and normal distrib
#of residuals, a little better in terms of homoscedasticity. Resid vs. levg IDs continued inf obs 6, 337, 405, and mult
#higher leverage obs.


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

#Mean-centering
poverty_mc <- df$poverty-mean(df$poverty)
pop18_mc <- df$pop18-mean(df$pop18)
log_docrate_mc <-log_docrate-mean(log_docrate)

poverty_mcsquared <- poverty_mc^2
pop18_mcsquared <- pop18_mc^2
log_docrate_mcsquared <- log_docrate_mc^2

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
#All predictors statistically significant, including all 3 quadratic terms; reduction
#in VIFs following mean-centering; decreased structural multicollinearity

#R^2, AdjR^2, AIC, fitted values and regression diagnostics all the same
#Favor this model; to attempt sensitivity analysis of influential observations

cook <- cooks.distance(model6mc)
top5cook <- order(cook, decreasing=TRUE)[1:5]
top5cook

plot(cook, type="h",
     main="Cook's Distance",
     xlab="Observation",
     ylab="Cook's Distance",
     ylim=c(0,max(cook)*1.2))

abline(h=4/nobs(model6mc), col="red", lty=2) #Screening guideline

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

plot(model6wot5cook)


cbind(coef(model6mc),
      coef(model6mcwo6),
      coef(model6wot5cook))
#All coefficients in same direction following exclusion of observation 6 and 5 observations with largest Cook's
#distances, but quadratic term for pop18 dec in magnitude by 44% and no longer stat significant
#p=0.143748 after exclusion of top 5 cook's d; so may favor model without this term and with the other 2 mean-centered
#quadratic terms.


#Final model selection
model7 <- update(model6mc, .~.-pop18_mcsquared)
summary(model7)
vif(model7)
par(mfrow=c(2,2))
plot(model7)
AIC(model6mc, model7)
#VIFs <2.5 for continuous predictors; low adjusted GVIF for region
#Plot continues to show some nonlinearity, non-normality of residuals and mild heteroscedasticity
#R^2=0.5229, AdjR^2=0.5118; increase in AIC of 4.25 (337.5187 to 341.7721)
#Given sensitivity of quadratic pop18 term to influential obs, favor more parsimonious model
#Retain all 440 obs
#Sensitivity analysis
model7wo6 <- update(model7, subset=-6)
model7sens <- update(model7, subset=-top5cook)

summary(model7wo6)
summary(model7sens)

cbind(coef(model7),
      coef(model7wo6),
      coef(model7sens))
#All slope coefficients in same direction and remain statistically significant
#Relatively robust findings following exclusion of influential obs

########################Final Model#############################################

model_final <- model7

summary(model_final)
confint(model_final)
vif(model_final)

#Percentage difference in geometric mean crime rate

#Unemployment
100*(exp(coef(model_final)["unemp"])-1)
#2.104324
#Population aged 18-34
100*(exp(coef(model_final)["pop18_mc"])-1)
#0.9180354
#Geographic region (reference: Northeast)
100*(exp(coef(model_final)["regionNorth Central"])-1)
100*(exp(coef(model_final)["regionSouth"])-1)
100*(exp(coef(model_final)["regionWest"])-1)

#Percentage difference associated with doubling
#of population density

100*(exp(coef(model_final)["log_popdensity"]*log(2))-1)
#9.5275

#Turning point for poverty
pov_turn <- mean(df$poverty) -
  coef(model_final)["poverty_mc"]/
  (2*coef(model_final)["poverty_mcsquared"])
pov_turn
#26.66%; fitted crime rate increases up to peak, decreases beyond

#Turning point for physician rate
doc_turn <- exp(mean(log_docrate) -
      coef(model_final)["log_docrate_mc"]/
      (2*coef(model_final)["log_docrate_mcsquared"]))
doc_turn
#5.533857


#Interpretations (holding other predictors constant):
#Doubling of population density assoc w/ ~9.53% higher geometric mean crime rate.
#1 percentage-point increase in unemployment  assoc w/ ~2.10% higher geometric mean crime rate
#1 percentage-point increase in pop18 is assoc w/ ~0.92% higher geometric mean crime rate.

#Both poverty and physician rate have nonlinear relationships with crime rate
#Positive associations across most observed values, with diminishing slopes on log-crime-rate scale before peaks

#Estimated turning point for poverty is 26.66%,
#and for physician rate is 5.53 physicians/1000 population.


sum(df$poverty > pov_turn)
#4 obs
sum(docrate_1000 > doc_turn)
#14 obs
mean(df$poverty > pov_turn)*100
#0.91% of obs
mean(docrate_1000 > doc_turn)*100
#3.18% of obs

### Few obs beyond turning points
#Fitted crime rates decrease beyond peaks; caution interpreting declining portions
#Given few obs at extremes of predictor distributions
