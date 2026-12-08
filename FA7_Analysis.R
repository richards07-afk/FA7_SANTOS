# ============================================================
# APM1205 — Formative Assessment 7
# Complete R analysis code (separate from the written report)
# Run from the folder containing this file.
# ============================================================

required_packages <- c("readxl", "ggplot2", "knitr", "kableExtra")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install these packages first: ",
       paste(missing_packages, collapse = ", "))
}

library(readxl)
library(ggplot2)
library(knitr)
library(kableExtra)
set.seed(1205)
options(scipen = 999)

data_url <- "https://archive.ics.uci.edu/static/public/165/concrete+compressive+strength.zip"
zip_file <- tempfile(fileext=".zip")
download.file(data_url, zip_file, mode="wb", quiet=TRUE)
unzip_dir <- tempfile(); dir.create(unzip_dir)
unzip(zip_file, exdir=unzip_dir)
xls <- list.files(unzip_dir, pattern="\\.xls$", recursive=TRUE, full.names=TRUE,
                  ignore.case=TRUE)
if (!length(xls)) stop("Expected Excel data file was not found in the UCI archive.")
dat <- as.data.frame(readxl::read_excel(xls[1]))
names(dat) <- c("cement","blast_furnace_slag","fly_ash","water",
                "superplasticizer","coarse_aggregate","fine_aggregate","age","strength")
stopifnot(nrow(dat)==1030, ncol(dat)==9, !anyNA(dat))
predictors <- names(dat)[1:8]
response <- "strength"
cat("Observations:", nrow(dat), "| Predictors:", length(predictors),
    "| Missing values:", sum(is.na(dat)), "\n")
kable(summary(dat), caption="Descriptive summary of the dataset")

set.seed(1205)
train_id <- sample(seq_len(nrow(dat)), size=floor(0.50*nrow(dat)))
train <- dat[train_id,,drop=FALSE]
validation <- dat[-train_id,,drop=FALSE]
cat("Training observations:", nrow(train), "\n")
cat("Validation observations:", nrow(validation), "\n")

ggplot(train, aes(x=strength)) +
  geom_histogram(bins=30, color="white") +
  labs(title="Training-sample compressive strength",
       x="Compressive strength (MPa)", y="Frequency")

full_formula <- reformulate(predictors, response="strength")
full_model <- lm(full_formula, data=train)
summary(full_model)

full_coef <- as.data.frame(coef(summary(full_model)))
full_coef$Term <- rownames(full_coef); rownames(full_coef) <- NULL
full_coef <- full_coef[,c("Term","Estimate","Std. Error","t value","Pr(>|t|)")]
kable(full_coef, digits=5, caption="Initial full-model regression coefficients")

subset_list <- unlist(lapply(0:length(predictors), function(k) {
  if (k==0) list(character(0)) else combn(predictors,k,simplify=FALSE)
}), recursive=FALSE)

fit_subset <- function(vars, data=train) {
  if (!length(vars)) lm(strength~1, data=data)
  else lm(reformulate(vars,response="strength"), data=data)
}
n_train <- nrow(train)
sigma2_full <- sum(residuals(full_model)^2)/df.residual(full_model)
model_objects <- lapply(subset_list, fit_subset)

model_table <- do.call(rbind,lapply(seq_along(subset_list),function(i) {
  m <- model_objects[[i]]
  vars <- subset_list[[i]]
  p <- length(coef(m))
  aic <- AIC(m)
  aicc <- aic + 2*p*(p+1)/(n_train-p-1)
  cp <- sum(residuals(m)^2)/sigma2_full - (n_train-2*p)
  data.frame(model_id=i,
    predictors=if(length(vars)) paste(vars,collapse=" + ") else "(Intercept only)",
    variables=length(vars), parameters=p,
    adjusted_R2=summary(m)$adj.r.squared, Mallows_Cp=cp,
    AIC=aic, AICc=aicc, BIC=BIC(m))
}))
model_table$delta_BIC <- model_table$BIC-min(model_table$BIC)

criteria <- data.frame(
 Criterion=c("Adjusted R-squared","Mallows' Cp","AIC","AICc","BIC"),
 Direction=c("Maximize","Closest to parameter count","Minimize","Minimize","Minimize"),
 Preferred_model=c(
  model_table$predictors[which.max(model_table$adjusted_R2)],
  model_table$predictors[which.min(abs(model_table$Mallows_Cp-model_table$parameters))],
  model_table$predictors[which.min(model_table$AIC)],
  model_table$predictors[which.min(model_table$AICc)],
  model_table$predictors[which.min(model_table$BIC)]
 ))
kable(criteria, caption="Preferred model under each selection criterion")
kable(head(model_table[order(model_table$BIC),],15),digits=4,
      caption="Fifteen models with the lowest BIC")

minimum_BIC <- min(model_table$BIC)
best_bic_id <- which.min(model_table$BIC)
best_bic_model <- model_objects[[best_bic_id]]
best_predictors <- subset_list[[best_bic_id]]

best_by_size <- do.call(rbind,lapply(0:8,function(k) {
  ids <- which(model_table$variables==k)
  ids[which.min(model_table$BIC[ids])]
}))
kable(model_table[best_by_size,c("variables","predictors","BIC","delta_BIC")],
      digits=4, caption="Best BIC model at each model size")

competitive_2 <- model_table[model_table$delta_BIC<=2,]
competitive_2 <- competitive_2[order(competitive_2$BIC),]
kable(competitive_2[,c("predictors","variables","BIC","delta_BIC")],
      digits=4, caption="Competing models with Delta BIC <= 2")
bma_ids <- which(model_table$delta_BIC<=6)

if (nrow(competitive_2)>0) {
 freq <- sapply(predictors,function(v) sum(vapply(competitive_2$model_id,
   function(id) v %in% subset_list[[id]], logical(1))))
 freq_table <- data.frame(Predictor=names(freq), Count=as.integer(freq),
                          Proportion=as.numeric(freq)/nrow(competitive_2))
 freq_table <- freq_table[order(-freq_table$Proportion),]
 kable(freq_table,digits=3,caption="Predictor frequency among competitive models")
}

bma <- model_table[bma_ids,]
bma$unnormalized_weight <- exp(-0.5*bma$delta_BIC)
bma$posterior_weight <- bma$unnormalized_weight/sum(bma$unnormalized_weight)
kable(bma[,c("predictors","variables","BIC","delta_BIC","posterior_weight")],
      digits=5,caption="BIC-based posterior model weights")

pip <- sapply(predictors,function(v) sum(vapply(seq_len(nrow(bma)),function(j) {
 v %in% subset_list[[bma$model_id[j]]]
},logical(1))*bma$posterior_weight))
pip_table <- data.frame(Predictor=names(pip),PIP=as.numeric(pip))
pip_table <- pip_table[order(-pip_table$PIP),]
kable(pip_table,digits=5,caption="Posterior inclusion probabilities")

terms_all <- c("(Intercept)",predictors)
avg_coef <- setNames(rep(0,length(terms_all)),terms_all)
for (j in seq_len(nrow(bma))) {
 m <- model_objects[[bma$model_id[j]]]
 b <- coef(m)
 avg_coef[names(b)] <- avg_coef[names(b)] + bma$posterior_weight[j]*b
}
kable(data.frame(Term=names(avg_coef),Model_averaged_coefficient=as.numeric(avg_coef)),
      digits=5,caption="Unconditional model-averaged coefficients")

predict_bma <- function(newdata) {
 pred <- sapply(seq_len(nrow(bma)),function(j)
   predict(model_objects[[bma$model_id[j]]],newdata=newdata))
 as.vector(pred %*% bma$posterior_weight)
}
pred_avg <- predict_bma(train)
pred_single <- predict(best_bic_model,newdata=train)
train_compare <- data.frame(
 Model=c("Single minimum-BIC model","BIC-based model average"),
 RMSE=c(sqrt(mean((train$strength-pred_single)^2)),
        sqrt(mean((train$strength-pred_avg)^2))),
 MAE=c(mean(abs(train$strength-pred_single)),mean(abs(train$strength-pred_avg)))
)
kable(train_compare,digits=4,caption="Training prediction comparison: BIC model and BMA")

cv_ids <- order(model_table$BIC)[1:10]
set.seed(1205)
fold_id <- sample(rep(1:10,length.out=nrow(train)))
cv_results <- do.call(rbind,lapply(cv_ids,function(id) {
 vars <- subset_list[[id]]
 pred <- rep(NA_real_,nrow(train))
 for (fold in 1:10) {
  test_rows <- which(fold_id==fold)
  fit_rows <- which(fold_id!=fold)
  fm <- fit_subset(vars,data=train[fit_rows,,drop=FALSE])
  pred[test_rows] <- predict(fm,newdata=train[test_rows,,drop=FALSE])
 }
 fm <- model_objects[[id]]
 p <- length(coef(fm))
 gcv <- (sum(residuals(fm)^2)/nrow(train))/(1-p/nrow(train))^2
 data.frame(model_id=id,predictors=model_table$predictors[id],
  variables=model_table$variables[id],BIC=model_table$BIC[id],
  CV_RMSE=sqrt(mean((train$strength-pred)^2)),
  CV_MAE=mean(abs(train$strength-pred)),
  CV_R2=1-sum((train$strength-pred)^2)/
    sum((train$strength-mean(train$strength))^2),GCV=gcv)
}))
cv_results <- cv_results[order(cv_results$CV_RMSE),]
kable(cv_results,digits=4,caption="Ten-fold cross-validation and GCV for leading models")

validation_model <- fit_subset(best_predictors,data=validation)
vsum <- summary(validation_model)
vcoef <- as.data.frame(coef(vsum))
vcoef$Term <- rownames(vcoef); rownames(vcoef) <- NULL
vcoef <- vcoef[,c("Term","Estimate","Std. Error","t value","Pr(>|t|)")]
vci <- confint(validation_model,level=0.95)
vcoef$CI_Lower <- vci[vcoef$Term,1]
vcoef$CI_Upper <- vci[vcoef$Term,2]
kable(vcoef,digits=5,
      caption="Validation-sample coefficients, standard errors, 95% CIs, and tests")

val_pred <- predict(best_bic_model,newdata=validation)
val_metrics <- data.frame(
 Metric=c("RMSE","MAE","R-squared"),
 Value=c(sqrt(mean((validation$strength-val_pred)^2)),
         mean(abs(validation$strength-val_pred)),
         1-sum((validation$strength-val_pred)^2)/
           sum((validation$strength-mean(validation$strength))^2))
)
kable(val_metrics,digits=4,caption="Prediction performance on untouched validation sample")

plot_data <- data.frame(Observed=validation$strength,Predicted=as.numeric(val_pred))
ggplot(plot_data,aes(x=Observed,y=Predicted)) +
 geom_point(alpha=0.65) +
 geom_abline(intercept=0,slope=1,linetype="dashed") +
 labs(title="Validation sample: observed versus predicted",
      x="Observed strength (MPa)",y="Predicted strength (MPa)")
