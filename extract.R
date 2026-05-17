# --- Environment Configuration ---
setwd("C:/Users/tanis/Documents/BEE/Gene2Protein")
options(timeout = 10000)

library(IRanges)
library(ensembldb)
library(AnnotationHub)

# Directing AnnotationHub cache to a local directory
setAnnotationHubOption("CACHE", "C:/Users/tanis/Documents/BEE/Gene2Protein/AH_cache")

# Initialize connection and retrieve the specific Ensembl database release
hub_instance <- AnnotationHub()
ensembl_db   <- hub_instance[["AH119325"]]

print("Environment successfully set up!")

# --- Data Retrieval Configuration ---
target_gene <- "STAT3" 

# Isolate all transcript records linked to the target gene symbol
transcript_records <- transcripts(ensembl_db, filter = ~ symbol == target_gene)
target_tx_ids      <- transcript_records$tx_id

print("List of Transcripts:")
print(target_tx_ids)

# Pull all protein-coding entries linked to the target gene symbol
protein_records   <- proteins(ensembl_db, filter = ~ symbol == target_gene)
target_protein_ids <- na.omit(protein_records$protein_id)

print("List of Proteins:")
print(target_protein_ids)

# --- Coordinate Mapping Logic ---

# Iteratively map each protein's amino acid span back to genomic coordinates
coordinate_mappings <- lapply(target_protein_ids, function(current_pid) {
  
  # Extract metadata block for the active protein ID to determine sequence length
  single_protein_data <- proteins(ensembl_db, filter = ~ protein_id == current_pid)
  amino_acid_count    <- nchar(single_protein_data$protein_sequence)
  
  # Construct an IRanges boundary covering the entire amino acid length
  peptide_bounds        <- IRanges(start = 1, end = amino_acid_count)
  names(peptide_bounds) <- current_pid
  
  # Execute the conversion from protein space to genomic space
  genomic_coordinates <- proteinToGenome(peptide_bounds, ensembl_db)
  
  # Format the resulting GRangesList element into a standard data frame
  return(as.data.frame(genomic_coordinates[[1]]))
})

# Bind individual data frames together into a comprehensive mapping table
names(coordinate_mappings) <- target_protein_ids
combined_mapping_output     <- do.call(rbind, coordinate_mappings)

# --- File Export Operations ---

# Export the extracted transcript list
write.table(target_tx_ids, 
            file = paste0(target_gene, "_transcripts.tsv"), 
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Export the cleaned protein list
write.table(target_protein_ids, 
            file = paste0(target_gene, "_proteins.tsv"), 
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Export the final calculated genomic coordinate mapping matrix
write.table(combined_mapping_output, 
            file = paste0(target_gene, "_protein_to_genome_map.tsv"), 
            sep = "\t", row.names = FALSE, quote = FALSE)

print("Mapping complete! All files successfully written to the working directory.")