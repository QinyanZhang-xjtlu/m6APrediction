#' @title Encode DNA sequences to one-hot encoding
#' @description Convert DNA strings to a data frame with one-hot encoded nucleotide positions
#' @param dna_strings A character vector of DNA sequences
#' @return A data frame with one-hot encoded nucleotide positions
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix( unlist( strsplit(dna_strings, "") ), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' @title Predict m6A sites for multiple sequences
#' @description Use a trained machine learning model to predict m6A sites from input features
#' @param ml_fit A trained machine learning model object
#' @param feature_df A data frame containing input features
#' @param positive_threshold Probability threshold for positive classification (default: 0.5)
#' @return The input data frame with added prediction columns
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' prediction_multiple(model, example_data)
#' @export
#' @import randomForest
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length", "distance_to_junction", "evolutionary_conservation", "DNA_5mer") %in% colnames(feature_df)))

  dna_encoded <- dna_encoding(feature_df$DNA_5mer)
  feature_encoded <- cbind(feature_df[, -which(colnames(feature_df) == "DNA_5mer")], dna_encoded)
  feature_encoded$RNA_type <- factor(feature_encoded$RNA_type, levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_encoded$RNA_region <- factor(feature_encoded$RNA_region, levels = c("CDS", "intron", "3'UTR", "5'UTR"))
  feature_encoded[, c("nt_pos1", "nt_pos2", "nt_pos3", "nt_pos4", "nt_pos5")] <-
    lapply(feature_encoded[, c("nt_pos1", "nt_pos2", "nt_pos3", "nt_pos4", "nt_pos5")],
           factor, levels = c("A", "T", "C", "G"))
  pred_prob <- predict(ml_fit, newdata = feature_encoded, type = "prob")[, "Positive"]
  pred_status <- ifelse(pred_prob > positive_threshold, "Positive", "Negative")
  feature_df$predicted_m6A_prob <- pred_prob
  feature_df$predicted_m6A_status <- pred_status
  return(feature_df)
}

#' @title Predict m6A site for a single sequence
#' @description Use a trained machine learning model to predict m6A site from single input features
#' @param ml_fit A trained machine learning model object
#' @param gc_content GC content value (0-1)
#' @param RNA_type Type of RNA (mRNA, lincRNA, lncRNA, pseudogene)
#' @param RNA_region Region of RNA (CDS, intron, 3'UTR, 5'UTR)
#' @param exon_length Exon length
#' @param distance_to_junction Distance to junction
#' @param evolutionary_conservation Evolutionary conservation score (0-1)
#' @param DNA_5mer DNA 5-mer sequence
#' @param positive_threshold Probability threshold for positive classification (default: 0.5)
#' @return A named vector with predicted probability and status
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' prediction_single(model, 0.5, "mRNA", "CDS", 10, 8, 0.5, "GGACA")
#' @export
#' @import randomForest
#' @importFrom stats predict
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length, distance_to_junction, evolutionary_conservation, DNA_5mer, positive_threshold = 0.5){
  single_df <- data.frame(
    gc_content = gc_content,
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer,
    stringsAsFactors = FALSE
  )

  single_pred_result <- prediction_multiple(ml_fit, single_df, positive_threshold)
  returned_vector <- c(
    predicted_m6A_prob = single_pred_result$predicted_m6A_prob,
    predicted_m6A_status = single_pred_result$predicted_m6A_status
  )
  return(returned_vector)
}
