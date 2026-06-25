# develop new epigenetic clock model using Nanopore DNA methylation data

library(glmnet)
library(ggplot2)

# load data

beta_df <- readRDS("/N/project/ICMH/Projects/project_clock/res/beta_33239_sample_info.rds")

# prepare data
y <- beta_df$Age
x <- as.matrix(beta_df[, 5:ncol(beta_df)])

glm.fit <- cv.glmnet(x, y, alpha = 0.5, nfolds = 10)

# predict value
pred_min <- predict(glm.fit, newx = x, s = "lambda.min")
pred_1se <- predict(glm.fit, newx = x, s = "lambda.1se")

ggplot() +
  geom_point(aes(x = y, y = pred_min)) +
  geom_smooth(aes(x = y, y = pred_min), method = "lm", color = "blue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Chronological Age", y = "Predicted Age") +
  theme_minimal()


ggplot() +
  geom_point(aes(x = y, y = pred_1se)) +
  geom_smooth(aes(x = y, y = pred_1se), method = "lm", color = "blue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Chronological Age", y = "Predicted Age") +
  theme_minimal()


# leave one out cross validation
set.seed(123)
n <- nrow(x)
pred_loocv_min <- rep(NA, n)
pred_loocv_1se <- rep(NA, n)
for (i in 1:n) {
  print(i)
  x_train <- x[-i, ]
  y_train <- y[-i]
  x_test <- x[i, , drop = FALSE]
  
  glm.fit_loocv <- cv.glmnet(x_train, y_train, alpha = 0.5, nfolds = 10)
  pred_loocv_min[i] <- predict(glm.fit_loocv, newx = x_test, s = "lambda.min")
  pred_loocv_1se[i] <- predict(glm.fit_loocv, newx = x_test, s = "lambda.1se")
}

ggplot(data.frame(age = y, epiAge = pred_loocv_min)) +
  geom_point(aes(x = age, y = epiAge)) +
  geom_smooth(aes(x = age, y = epiAge), method = "lm", color = "blue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Chronological Age", y = "Predicted Age (LOOCV)") +
  theme_minimal()

ggplot(data.frame(age = y, epiAge = pred_loocv_1se)) +
  geom_point(aes(x = age, y = epiAge)) +
  geom_smooth(aes(x = age, y = epiAge), method = "lm", color = "blue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Chronological Age", y = "Predicted Age (LOOCV)") +
  theme_minimal()

cor_test_min <- cor.test(y, pred_loocv_min)
cor_test_1se <- cor.test(y, pred_loocv_1se)

lm_min <- lm(pred_loocv_min ~ y)
lm_1se <- lm(pred_loocv_1se ~ y)



summary(lm_min)
summary(lm_1se)

# boxplot of residual for male and female
residual_min <- residuals(lm_min)
residual_1se <- residuals(lm_1se)

ggplot(data.frame(res = residual_min, sex = beta_df$Sex)) + 
  geom_boxplot(aes(x=sex, y=res)) + 
  theme_minimal()


ggplot(data.frame(res = residual_1se, sex = beta_df$Sex)) + 
  geom_boxplot(aes(x=sex, y=res)) + 
  theme_minimal()


# boxplot of residual for AUD
ggplot(data.frame(res = residual_min, AUD = beta_df$AUD)) + 
  geom_boxplot(aes(x=AUD, y=res)) + 
  theme_minimal()

ggplot(data.frame(res = residual_1se, AUD = beta_df$AUD)) + 
  geom_boxplot(aes(x=AUD, y=res)) + 
  theme_minimal()

t.test(residual_min ~ beta_df$AUD)
t.test(residual_min ~ beta_df$Sex)




# leave one out cross validation with relaxed lasso
set.seed(123)
n <- nrow(x)
pred_loocv_relaxed <- rep(NA, n)
for (i in 1:n) {
  print(i)
  x_train <- x[-i, ]
  y_train <- y[-i]
  x_test <- x[i, , drop = FALSE]
  
  glm.fit_loocv <- cv.glmnet(x_train, y_train, alpha = 0.5, nfolds = 10, relax = TRUE, gamma = 0)
  pred_loocv_relaxed[i] <- predict(glm.fit_loocv, newx = x_test, s = "lambda.min")
}

ggplot(data.frame(age = y, epiAge = pred_loocv_relaxed)) +
  geom_point(aes(x = age, y = epiAge)) +
  geom_smooth(aes(x = age, y = epiAge), method = "lm", color = "blue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Chronological Age", y = "Predicted Age (LOOCV Relaxed)") +
  theme_minimal()
cor_test_relaxed <- cor.test(y, pred_loocv_relaxed)
lm_relaxed_final <- lm(pred_loocv_relaxed ~ y)
summary(lm_relaxed_final)
residual_relaxed <- residuals(lm_relaxed_final)

ggplot(data.frame(res = residual_relaxed, sex = beta_df$Sex)) + 
  geom_boxplot(aes(x=sex, y=res)) + 
  theme_minimal()


ggplot(data.frame(res = residual_relaxed, AUD = beta_df$AUD)) + 
  geom_boxplot(aes(x=AUD, y=res)) + 
  theme_minimal()

t.test(residual_relaxed ~ beta_df$AUD)
t.test(residual_relaxed ~ beta_df$Sex)




