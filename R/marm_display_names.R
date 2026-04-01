get_display_method_name <- function(feature_type, method_key) {
  method_key <- tolower(method_key)

  name_map <- list(
    CNV = c(
      glm = "MARM-CG",
      rf = "MARM-CR",
      xgb = "MARM"
    ),
    Microbiome = c(
      glm = "Micro-MG",
      rf = "Micro-MR",
      xgb = "Micro-MX"
    ),
    Combined = c(
      glm = "MC-XG",
      rf = "MC-XR",
      xgb = "MC-XX"
    )
  )

  name_map[[feature_type]][[method_key]]
}

