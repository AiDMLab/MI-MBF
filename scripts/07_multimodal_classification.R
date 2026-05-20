script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/07_multimodal_classification.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("glmnet", "pROC", "caret"))

args <- commandArgs(trailingOnly = TRUE)
feature_file <- ifelse(length(args) >= 1, args[1], path_from_root("results", "integrated_features.csv"))
output_dir <- ifelse(length(args) >= 2, args[2], path_from_root("results", "classification"))
label_column <- ifelse(length(args) >= 3, args[3], "state")

create_dir(output_dir)

features <- read.csv(feature_file, header = TRUE, check.names = FALSE)
if (!label_column %in% colnames(features)) {
  stop("Label column not found: ", label_column, call. = FALSE)
}

labels <- factor(features[[label_column]], levels = c("normal", "tumor"))
predictors <- features[, setdiff(colnames(features), c("sample", label_column)), drop = FALSE]
predictors <- predictors[, vapply(predictors, is.numeric, logical(1)), drop = FALSE]
predictors <- as.matrix(scale(predictors))

set.seed(2026)
split <- caret::createDataPartition(labels, p = 0.75, list = FALSE)
x_train <- predictors[split, , drop = FALSE]
x_test <- predictors[-split, , drop = FALSE]
y_train <- labels[split]
y_test <- labels[-split]

fit <- glmnet::cv.glmnet(
  x_train,
  y_train,
  family = "binomial",
  alpha = 0.5,
  type.measure = "auc",
  nfolds = 5
)

prob <- as.numeric(stats::predict(fit, newx = x_test, s = "lambda.min", type = "response"))
pred <- factor(ifelse(prob >= 0.5, "tumor", "normal"), levels = levels(labels))
confusion <- caret::confusionMatrix(pred, y_test, positive = "tumor")
roc <- pROC::roc(y_test, prob, levels = c("normal", "tumor"), direction = "<")

metrics <- data.frame(
  auc = as.numeric(pROC::auc(roc)),
  accuracy = confusion$overall[["Accuracy"]],
  recall = confusion$byClass[["Sensitivity"]],
  specificity = confusion$byClass[["Specificity"]],
  precision = confusion$byClass[["Precision"]]
)

utils::write.csv(metrics, file.path(output_dir, "classification_metrics.csv"), row.names = FALSE)
utils::write.csv(as.data.frame(confusion$table), file.path(output_dir, "confusion_matrix.csv"), row.names = FALSE)
utils::write.csv(
  data.frame(sample = rownames(x_test), observed = y_test, predicted = pred, tumor_probability = prob),
  file.path(output_dir, "test_predictions.csv"),
  row.names = FALSE
)

pdf(file.path(output_dir, "roc_curve.pdf"), width = 5, height = 5)
plot(roc, main = sprintf("Elastic-net logistic regression ROC (AUC = %.3f)", metrics$auc))
dev.off()

message("AUC: ", round(metrics$auc, 3), "; recall: ", round(metrics$recall, 3))
