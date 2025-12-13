# Group 17
# Anova Project
library(car)
library(MASS)
library(lsr)

raw_data <- read.table("Data/kidney_data.txt", header = F)
df <- raw_data[, 1:3] # dropping the last column

colnames(df) <- c("num_days_hospitalized", "duration", "avg_weight_gain")

head(df)
tail(df)

# converting the numeric codes to factors. I'm not sure if it's gonna help
# with the analysis, but perhaps it will make interpretation and visualization easier?

df$duration <- factor(df$duration, levels = c(1, 2), labels = c("short", "long"))
df$avg_weight_gain <- factor(
  df$avg_weight_gain,
  levels = c(1, 2, 3),
  labels = c("slight", "moderate", "substantial")
)

str(df)
summary(df)

interactions_counts <- table(df$duration, df$avg_weight_gain)
interactions_counts
# our treatment groups (duration * avg_weight_gain) are of equal sizes. (balanced)

# let's do some data visualization to check the spread of the data
bp <- boxplot(
  num_days_hospitalized ~ duration + avg_weight_gain,
  data = df,
  main = "Number of Days Hospitalized by Treatment Group",
  col = c("lightblue", "lightgreen"),
  ylab = "Number of Days Hospitalized",
  xaxt = "n",
  xlab = ""
)

tick <- seq_along(bp$names)
axis(1, at = tick, labels = F)
text(tick, par("usr")[3] - 1.5, bp$names, srt = 45, adj = 1, xpd = T, cex = 0.8)

# from the box plot, we can see that the homoscedasticity and normality can be rejected.
# running some tests to officially confirm this

# checking for normality (Shapiro-Wilk test)
model <- aov(num_days_hospitalized ~ duration + avg_weight_gain, data = df)
shapiro_test <- shapiro.test(residuals(model))
print(shapiro_test)

qqnorm(residuals(model))
qqline(residuals(model), col = "red")
# we can reject the normality assumption based on the obtained p-value and Q-Q plot

# checking for homoscedasticity (Levene's test)
levene_test <- leveneTest(num_days_hospitalized ~ duration * avg_weight_gain, data = df)
print(levene_test)
# based on the obtained p-value, the homoscedasticity is also rejected

# since the assumptions of ANOVA are rejected, we can transform the data to mitigate
# the effect of outliers. based on the Q-Q plot, the outliers are then ones that 
# skew our data.

# we use the Box-Cox procedure to find the most suitable transformation.
# since there are zeros in the num_days_hospitalized, and the procedure requires
# all the values to be positive, we increment the column by 1; otherwise we'll
# encounter an error.
bc <- boxcox(num_days_hospitalized + 1 ~ duration * avg_weight_gain, data = df)
best_lambda <- bc$x[which.max(bc$y)]
cat("Optimal Lambda:", round(best_lambda, 3), "\n")

# our best lambda is close to zero, which suggests taking the log transformation
# let's see whether this transformation improves the results of the two tests.
df$days_log <- log(df$num_days_hospitalized + 1)

# checking the Shapiro-Wilk test
model_log <- aov(days_log ~ duration * avg_weight_gain, data = df)
shapiro_log_test <- shapiro.test(residuals(model_log))
print(shapiro_log_test)

# checking Levene's test
levene_log_test <- leveneTest(days_log ~ duration * avg_weight_gain, data = df)
print(levene_log_test)

par(mfrow = c(1, 2))
qqnorm(residuals(model_log), main = "Q-Q Plot (Log Data)")
qqline(residuals(model_log), col = "red")
plot(
  fitted(model_log),
  residuals(model_log),
  main = "Residuals vs Fitted (Log)",
  xlab = "Fitted",
  ylab = "Residuals"
)
abline(h = 0, col = "red")
par(mfrow = c(1, 1))

# by looking at the obtained p-values, and the plots, we can see that by taking
# the log transformation, we can validate the ANOVA assumptions, and trust the
# results of ANOVA on the days_log variable

# checking for interaction effect between duration and avg_weight_gain
summary(model_log)

print(etaSquared(model_log)) # proportion of variance explained by the predictors

# based on the results, the two factors don't have a significant interaction effect
# so we can analyze their effects independently. However, I think it's better to 
# leave the interaction term in the model, since we are working on a medical data set

# by looking at the summary table, we can conclude that the two predictors are significant
# Since there are only two levels for duration, we can compare the mean of the groups
# to see which one results in higher number of days of hospitalization.

# for the avg_weight_gain, with 3 different levels, we should run a Tukey test
# for a pair-wise comparison between the different levels.

tukey_weight <- TukeyHSD(model_log, "avg_weight_gain")
print(tukey_weight)

par(mar = c(5, 8, 4, 2))
plot(tukey_weight,
     las = 1,
     col = "blue",
     cex.axis = 0.8)
par(mar = c(5, 4, 4, 2) + 0.1)

# none of the intervals contain zero, so it means there is a difference between 
# all levels.

# now we just have to check the means of the groups for the different factors.
# but, we should note that this is the arithmetic mean, and we calculated our
# anova based on the log transform, which gives the geometric mean. The interpretation
# remains the same, because logarithm is a strictly increasing function,
# so the comparisons hold, across different scales.
# using the arithmetic mean is more intuitive and meaningful

mean_duration <- aggregate(num_days_hospitalized ~ duration, data = df, mean)
mean_weight <- aggregate(num_days_hospitalized ~ avg_weight_gain, data = df, mean)

means <- aggregate(num_days_hospitalized ~ duration + avg_weight_gain, data = df, mean)
log_means <- aggregate(days_log ~ duration + avg_weight_gain, data = df, mean)

# reverting back (exp(x) - 1 because we did log(x + 1))
log_means$Geometric_Mean <- exp(log_means$days_log) - 1

plot(as.numeric(mean_duration$duration), mean_duration$num_days_hospitalized, 
     type = "b", pch = 19, lwd = 2, col = "navyblue",
     xaxt = "n",
     xlab = "Treatment Duration",
     ylab = "Average Days Hospitalized",
     main = "Main Effect: Duration")
axis(1, at = 1:2, labels = levels(df$duration))

plot(as.numeric(mean_weight$avg_weight_gain), mean_weight$num_days_hospitalized, 
     type = "b", pch = 19, lwd = 2, col = "darkgreen",
     xaxt = "n",
     xlab = "Weight Gain",
     ylab = "Average Days Hospitalized",
     main = "Main Effect: Weight Gain")
axis(1, at = 1:3, labels = levels(df$avg_weight_gain))

print(mean_duration)
print(mean_weight)

print(log_means)
print(means)
# so, we have concluded that the two factors are statistically significant
# and by looking at the results of Tukey test, that there is difference across
# all the levels of weight gain

# by looking at the means we can see that those who received shorter treatment, on average,
# were hospitalized for more days

# Also, weight gain has a positive effect on hospitalization, as we can see from the plot.


# since ANOVA assumes the dependent variable is continuous, and this is not the case
# here since number of days is non-negative and discrete, we can also use a glm
# to confirm our results.

# by taking the log-transform, we have made an approximation of the data so that
# we can satisfy the assumptions of ANOVA. But the glm takes into account the 
# non-normality, and non-constant nature of the data.

# we should use Poisson distribution, since we are trying to measure the number of days
# this is an standard distribution to use for counts of events happening in time intervals

glm_model_without_interaction <- glm(
  num_days_hospitalized ~ duration + avg_weight_gain,
  family = "poisson",
  data = df
)

summary(glm_model_without_interaction)


glm_model_with_interaction <- glm(
  num_days_hospitalized ~ duration * avg_weight_gain,
  family = "poisson",
  data = df
)

summary(glm_model_with_interaction)


# from the results of glm with interaction, we can see that the interaction between the two independent
# variables is insignificant, confirming our previous result

# when switching from our baseline duration (short) to long, we have a negative,
# coefficient, signifying a decrease for the average hospital stay for those 
# who received longer treatment, confirming our previous result.
# the same logic applies to avg_weight_gain

# IMPORTANT: if we want to be more exact, we have to compare the exponential of the coefficients
# this give us the rate ratio.

# also, shifting from short to long treatment for slight weight gain is insignificant,
# as both indicated by the glm model with interaction and comparison of the means. meaning that for the
# slight weight gain group, duration of treatment, doesn't have a significant effect.

# looking at the results of glm without the interaction effect, we can confirm the results
# of our log-transform analysis, as both indicate significant importance of two variables
# as well as the lack of interaction between the two.