# Core modeling workflow for MARM project

suppressPackageStartupMessages({
  library(caret)
  library(dplyr)
  library(pROC)
})

load_final_list <- function(final_list_rdata) {
  stopifnot(file.exists(final_list_rdata))
  e <- new.env(parent = emptyenv())
  load(final_list_rdata, envir = e)
  if (!exists("final_list", envir = e)) {
    stop("`final_list` not found in: ", final_list_rdata)
  }
  get("final_list", envir = e)
}

prepare_multimodal_datasets <- function(final_list) {
  df <- final_list$sample_info
  if (is.null(df) || !is.data.frame(df)) stop("final_list$sample_info is missing or not a data.frame")

  df$Group_clean2 <- df$Group_clean
  df[df$Set == "train" & df$Group == "cnv", ]$Group_clean2 <- "Unknown"
  df[df$Set == "train" & df$Group == "health_ref", ]$Group_clean2 <- "Unknown"
  df[df$Set == "train" & df$Group == "Suspect", ]$Group_clean2 <- "Suspected Malignant"
  df[df$Set == "test" & df$Group == "tumor", ]$Group_clean2 <- "Malignant"
  df[df$Set == "test" & df$Group == "benign", ]$Group_clean2 <- "Non-Malignant"
  df[df$Set == "valid" & df$Group == "cnv", ]$Group_clean2 <- "Malignant"
  df[df$Set == "valid" & df$Group == "health_ref", ]$Group_clean2 <- "Non-Malignant"

  df <- df %>%
    mutate(
      age_clean = as.numeric(age_clean),
      Micro_Shannon_species = as.numeric(Micro_Shannon_species),
      Micro_species_count = as.numeric(Micro_species_count),
      Bacteria_infection = ifelse(Bacteria_nums > 0, 1, 0),
      Virus_infection = ifelse(Virus_nums > 0, 1, 0),
      Fungus_infection = ifelse(Fungus_nums > 0, 1, 0),
      Parasite_infection = ifelse(Parasite_nums > 0, 1, 0),
      Pathogen_infection = ifelse(Pathogen_count > 0, 1, 0)
    )

  # IMPORTANT: we keep the original semantics:
  # - Set == "test"  : labeled set (SetA)
  # - Set == "train" : pseudo-label candidate set (SetB)
  # - Set == "valid" : external validation (SetC)
  df_A <- df %>% filter(Set == "test")
  df_B <- df %>% filter(Set == "train")
  df_C <- df %>% filter(Set == "valid")

  keep_cols <- c(
    "sample", "Group_clean2",
    "Micro_Shannon_species", "Micro_species_count",
    "Pathogen_infection", "Bacteria_infection", "Virus_infection", "Fungus_infection"
  )
  df_A <- df_A[, keep_cols, drop = FALSE]
  df_B <- df_B[, keep_cols, drop = FALSE]
  df_C <- df_C[, keep_cols, drop = FALSE]

  df_A$Group_clean2 <- ifelse(df_A$Group_clean2 == "Malignant", 1, 0)
  df_B$Group_clean2 <- ifelse(df_B$Group_clean2 == "Suspected Malignant", 1, 0)
  df_C$Group_clean2 <- ifelse(df_C$Group_clean2 == "Malignant", 1, 0)

  micro <- final_list$microbe_wide
  if (is.null(micro) || !is.data.frame(micro)) stop("final_list$microbe_wide is missing or not a data.frame")
  names(micro) <- gsub("\\[|\\]|\\(|\\)", "", gsub(" |/", "_", names(micro)))

  A <- merge(df_A, micro, by.x = "sample", by.y = "sample_code", all.x = TRUE)
  B <- merge(df_B, micro, by.x = "sample", by.y = "sample_code", all.x = TRUE)
  C <- merge(df_C, micro, by.x = "sample", by.y = "sample_code", all.x = TRUE)

  cnv <- final_list$cnv_wide
  if (is.null(cnv) || !is.data.frame(cnv)) stop("final_list$cnv_wide is missing or not a data.frame")
  names(cnv) <- paste0("CNV_", names(cnv))
  names(cnv) <- gsub(":|-", "_", names(cnv))

  A <- merge(A, cnv, by.x = "sample", by.y = "CNV_sample_id", all.x = TRUE)[, -1, drop = FALSE]
  B <- merge(B, cnv, by.x = "sample", by.y = "CNV_sample_id", all.x = TRUE)[, -1, drop = FALSE]
  C <- merge(C, cnv, by.x = "sample", by.y = "CNV_sample_id", all.x = TRUE)[, -1, drop = FALSE]

  names(A)[1] <- "outcome"
  names(B)[1] <- "outcome"
  names(C)[1] <- "outcome"

  list(A = A, B = B, C = C)
}

preprocess_numeric_features <- function(data) {
  data$outcome <- factor(data$outcome, levels = c(0, 1), labels = c("Benign", "Malignant"))

  feature_cols <- setdiff(names(data), "outcome")
  for (col in feature_cols) {
    if (is.factor(data[[col]])) {
      data[[col]] <- as.numeric(as.character(data[[col]]))
    } else {
      data[[col]] <- as.numeric(data[[col]])
    }
  }

  if (any(is.na(data[, feature_cols, drop = FALSE]))) {
    for (col in feature_cols) {
      if (any(is.na(data[[col]]))) {
        median_val <- median(data[[col]], na.rm = TRUE)
        if (is.na(median_val)) median_val <- 0
        data[[col]][is.na(data[[col]])] <- median_val
      }
    }
  }

  data
}

train_single_model <- function(formula, data, method, use_cv = TRUE, feature_list) {
  valid_features <- feature_list
  n_features <- length(valid_features)

  if (use_cv) {
    ctrl <- trainControl(
      method = "cv",
      number = 5,
      classProbs = TRUE,
      summaryFunction = twoClassSummary,
      verboseIter = FALSE
    )
  } else {
    ctrl <- trainControl(
      method = "none",
      classProbs = TRUE,
      summaryFunction = twoClassSummary
    )
  }

  tryCatch(
    {
      if (method == "rf") {
        if (use_cv) {
          train(formula, data = data, method = "rf", trControl = ctrl, metric = "ROC", ntree = 500)
        } else {
          train(
            formula, data = data, method = "rf", trControl = ctrl, metric = "ROC",
            tuneGrid = data.frame(mtry = max(1, floor(sqrt(n_features)))), ntree = 500
          )
        }
      } else if (method == "xgb") {
        if (use_cv) {
          train(formula, data = data, method = "xgbTree", trControl = ctrl, metric = "ROC", verbosity = 0, nthread = 1)
        } else {
          train(
            formula, data = data, method = "xgbTree", trControl = ctrl, metric = "ROC",
            tuneGrid = data.frame(
              nrounds = 100, max_depth = 6, eta = 0.3,
              gamma = 0, colsample_bytree = 1,
              min_child_weight = 1, subsample = 1
            ),
            verbosity = 0, nthread = 1
          )
        }
      } else if (method == "glm") {
        train(formula, data = data, method = "glm", family = "binomial", trControl = ctrl, metric = "ROC")
      } else {
        stop("Unsupported method: ", method)
      }
    },
    error = function(e) {
      message("Training failed (", method, "): ", e$message)
      NULL
    }
  )
}

select_pseudo_label_idx <- function(prob_malignant, quantile_threshold = 0.20) {
  q <- as.numeric(quantile_threshold)
  if (is.na(q) || q <= 0 || q >= 0.5) stop("quantile_threshold must be in (0, 0.5)")
  lo <- stats::quantile(prob_malignant, probs = q, na.rm = TRUE)
  hi <- stats::quantile(prob_malignant, probs = 1 - q, na.rm = TRUE)
  which(prob_malignant <= lo | prob_malignant >= hi)
}

evaluate_on_validation <- function(model, data) {
  pred_prob <- predict(model, data, type = "prob")
  pred_class <- predict(model, data)
  roc_obj <- roc(data$outcome, pred_prob$Malignant, quiet = TRUE)
  cm <- confusionMatrix(pred_class, data$outcome, positive = "Malignant")

  list(
    auc = as.numeric(auc(roc_obj)),
    accuracy = as.numeric(cm$overall["Accuracy"]),
    sensitivity = as.numeric(cm$byClass["Sensitivity"]),
    specificity = as.numeric(cm$byClass["Specificity"]),
    f1 = as.numeric(cm$byClass["F1"]),
    roc = roc_obj
  )
}

run_multimodal_experiment <- function(dataset_A, dataset_B, dataset_C, iteration, quantile_threshold = 0.20) {
  set.seed(iteration * 100)

  cnv_features <- grep("CNV", names(dataset_A), value = TRUE)
  microbiome_features <- setdiff(names(dataset_A), cnv_features)
  microbiome_features <- setdiff(microbiome_features, "outcome")
  all_features <- c(cnv_features, microbiome_features)

  methods <- c("rf", "xgb", "glm")
  method_names <- c("Random Forest", "XGBoost", "GLM")

  all_results <- list()

  for (m in seq_along(methods)) {
    method <- methods[m]
    method_name <- method_names[m]

    # Strategy 1: CNV only
    formula_cnv <- as.formula(paste("outcome ~", paste(cnv_features, collapse = " + ")))
    model_cnv_A <- train_single_model(formula_cnv, dataset_A, method, use_cv = TRUE, feature_list = cnv_features)
    pred_B_cnv <- predict(model_cnv_A, dataset_B, type = "prob")
    idx_cnv <- select_pseudo_label_idx(pred_B_cnv$Malignant, quantile_threshold)
    B_pseudo_cnv <- dataset_B[idx_cnv, , drop = FALSE]
    if (nrow(B_pseudo_cnv) > 0) B_pseudo_cnv$outcome <- predict(model_cnv_A, B_pseudo_cnv)
    model_cnv_AB <- if (nrow(B_pseudo_cnv) > 0) {
      train_single_model(formula_cnv, rbind(dataset_A, B_pseudo_cnv), method, use_cv = FALSE, feature_list = cnv_features)
    } else {
      model_cnv_A
    }

    # Strategy 2: Microbiome only
    formula_micro <- as.formula(paste("outcome ~", paste(microbiome_features, collapse = " + ")))
    model_micro_A <- train_single_model(formula_micro, dataset_A, method, use_cv = TRUE, feature_list = microbiome_features)
    pred_B_micro <- predict(model_micro_A, dataset_B, type = "prob")
    idx_micro <- select_pseudo_label_idx(pred_B_micro$Malignant, quantile_threshold)
    B_pseudo_micro <- dataset_B[idx_micro, , drop = FALSE]
    if (nrow(B_pseudo_micro) > 0) B_pseudo_micro$outcome <- predict(model_micro_A, B_pseudo_micro)
    model_micro_AB <- if (nrow(B_pseudo_micro) > 0) {
      train_single_model(formula_micro, rbind(dataset_A, B_pseudo_micro), method, use_cv = FALSE, feature_list = microbiome_features)
    } else {
      model_micro_A
    }

    # Strategy 3: Combined
    formula_comb <- as.formula(paste("outcome ~", paste(all_features, collapse = " + ")))
    model_comb_A <- train_single_model(formula_comb, dataset_A, method, use_cv = TRUE, feature_list = all_features)
    pred_B_comb <- predict(model_comb_A, dataset_B, type = "prob")
    idx_comb <- select_pseudo_label_idx(pred_B_comb$Malignant, quantile_threshold)
    B_pseudo_comb <- dataset_B[idx_comb, , drop = FALSE]
    if (nrow(B_pseudo_comb) > 0) B_pseudo_comb$outcome <- predict(model_comb_A, B_pseudo_comb)
    model_comb_AB <- if (nrow(B_pseudo_comb) > 0) {
      train_single_model(formula_comb, rbind(dataset_A, B_pseudo_comb), method, use_cv = FALSE, feature_list = all_features)
    } else {
      model_comb_A
    }

    # Evaluation on SetC
    res_cnv_A <- evaluate_on_validation(model_cnv_A, dataset_C)
    res_cnv_AB <- evaluate_on_validation(model_cnv_AB, dataset_C)
    res_micro_A <- evaluate_on_validation(model_micro_A, dataset_C)
    res_micro_AB <- evaluate_on_validation(model_micro_AB, dataset_C)
    res_comb_A <- evaluate_on_validation(model_comb_A, dataset_C)
    res_comb_AB <- evaluate_on_validation(model_comb_AB, dataset_C)

    all_results[[method]] <- list(
      method = method_name,
      n_pseudo_cnv = nrow(B_pseudo_cnv),
      n_pseudo_micro = nrow(B_pseudo_micro),
      n_pseudo_combined = nrow(B_pseudo_comb),

      cnv_A_auc = res_cnv_A$auc,
      cnv_A_accuracy = res_cnv_A$accuracy,
      cnv_A_sensitivity = res_cnv_A$sensitivity,
      cnv_A_specificity = res_cnv_A$specificity,
      cnv_A_f1 = res_cnv_A$f1,
      cnv_AB_auc = res_cnv_AB$auc,
      cnv_AB_accuracy = res_cnv_AB$accuracy,
      cnv_AB_sensitivity = res_cnv_AB$sensitivity,
      cnv_AB_specificity = res_cnv_AB$specificity,
      cnv_AB_f1 = res_cnv_AB$f1,

      micro_A_auc = res_micro_A$auc,
      micro_A_accuracy = res_micro_A$accuracy,
      micro_A_sensitivity = res_micro_A$sensitivity,
      micro_A_specificity = res_micro_A$specificity,
      micro_A_f1 = res_micro_A$f1,
      micro_AB_auc = res_micro_AB$auc,
      micro_AB_accuracy = res_micro_AB$accuracy,
      micro_AB_sensitivity = res_micro_AB$sensitivity,
      micro_AB_specificity = res_micro_AB$specificity,
      micro_AB_f1 = res_micro_AB$f1,

      combined_A_auc = res_comb_A$auc,
      combined_A_accuracy = res_comb_A$accuracy,
      combined_A_sensitivity = res_comb_A$sensitivity,
      combined_A_specificity = res_comb_A$specificity,
      combined_A_f1 = res_comb_A$f1,
      combined_AB_auc = res_comb_AB$auc,
      combined_AB_accuracy = res_comb_AB$accuracy,
      combined_AB_sensitivity = res_comb_AB$sensitivity,
      combined_AB_specificity = res_comb_AB$specificity,
      combined_AB_f1 = res_comb_AB$f1,

      roc_cnv_A = res_cnv_A$roc,
      roc_cnv_AB = res_cnv_AB$roc,
      roc_micro_A = res_micro_A$roc,
      roc_micro_AB = res_micro_AB$roc,
      roc_comb_A = res_comb_A$roc,
      roc_comb_AB = res_comb_AB$roc
    )
  }

  list(iteration = iteration, rf = all_results[["rf"]], xgb = all_results[["xgb"]], glm = all_results[["glm"]])
}

run_n_iterations <- function(final_list_rdata, n_iter = 10, quantile_threshold = 0.20) {
  final_list <- load_final_list(final_list_rdata)
  ds <- prepare_multimodal_datasets(final_list)

  A <- preprocess_numeric_features(ds$A)
  B <- preprocess_numeric_features(ds$B)
  C <- preprocess_numeric_features(ds$C)

  results <- vector("list", n_iter)
  for (i in seq_len(n_iter)) {
    results[[i]] <- run_multimodal_experiment(A, B, C, iteration = i, quantile_threshold = quantile_threshold)
  }
  results
}

results_to_dataframes <- function(all_results, n_iter = length(all_results)) {
  rows <- list()
  for (i in seq_len(n_iter)) {
    for (method in c("rf", "xgb", "glm")) {
      res <- all_results[[i]][[method]]
      rows[[length(rows) + 1]] <- data.frame(
        iteration = i,
        method = res$method,
        cnv_A_auc = res$cnv_A_auc,
        cnv_AB_auc = res$cnv_AB_auc,
        micro_A_auc = res$micro_A_auc,
        micro_AB_auc = res$micro_AB_auc,
        combined_A_auc = res$combined_A_auc,
        combined_AB_auc = res$combined_AB_auc,
        cnv_A_sensitivity = res$cnv_A_sensitivity,
        cnv_AB_sensitivity = res$cnv_AB_sensitivity,
        micro_A_sensitivity = res$micro_A_sensitivity,
        micro_AB_sensitivity = res$micro_AB_sensitivity,
        combined_A_sensitivity = res$combined_A_sensitivity,
        combined_AB_sensitivity = res$combined_AB_sensitivity,
        cnv_A_specificity = res$cnv_A_specificity,
        cnv_AB_specificity = res$cnv_AB_specificity,
        micro_A_specificity = res$micro_A_specificity,
        micro_AB_specificity = res$micro_AB_specificity,
        combined_A_specificity = res$combined_A_specificity,
        combined_AB_specificity = res$combined_AB_specificity,
        cnv_A_accuracy = res$cnv_A_accuracy,
        cnv_AB_accuracy = res$cnv_AB_accuracy,
        micro_A_accuracy = res$micro_A_accuracy,
        micro_AB_accuracy = res$micro_AB_accuracy,
        combined_A_accuracy = res$combined_A_accuracy,
        combined_AB_accuracy = res$combined_AB_accuracy
      )
    }
  }

  results_df <- do.call(rbind, rows)

  summary_detailed <- results_df %>%
    group_by(method) %>%
    summarise(
      CNV_A_mean = mean(cnv_A_auc), CNV_A_sd = sd(cnv_A_auc),
      CNV_AB_mean = mean(cnv_AB_auc), CNV_AB_sd = sd(cnv_AB_auc),
      Micro_A_mean = mean(micro_A_auc), Micro_A_sd = sd(micro_A_auc),
      Micro_AB_mean = mean(micro_AB_auc), Micro_AB_sd = sd(micro_AB_auc),
      Combined_A_mean = mean(combined_A_auc), Combined_A_sd = sd(combined_A_auc),
      Combined_AB_mean = mean(combined_AB_auc), Combined_AB_sd = sd(combined_AB_auc),
      .groups = "drop"
    )

  list(results_df = results_df, summary_detailed = summary_detailed)
}

