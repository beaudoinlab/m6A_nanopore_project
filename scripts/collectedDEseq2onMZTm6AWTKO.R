#set the working directory where the results will be written
myWorkingDir="/YOUR/PATH/HERE/"
setwd(myWorkingDir)

library("DESeq2")

# file to use
file_name = "combined_ythdf2KOWT_genewise_read_counts"
JD_Data=read.csv(paste("/path/CountTables/gene/", file_name, ".csv",sep=""))

# Specify the columns to sum for filtering
filter_columns <- c("read_count_r1_WT2hpf", "read_count_r2_WT2hpf",
                    "read_count_r1_WT6hpf", "read_count_r2_WT6hpf",
                    "read_count_r1_KO2hpf", "read_count_r2_KO2hpf",
                    "read_count_r1_KO6hpf", "read_count_r2_KO6hpf")

# Subset the data based on the specified columns
filter_data <- JD_Data[, filter_columns]

# Filter rows where the sum of specified columns is >= 
filtered_rows <- rowSums(filter_data) >= 10
JD_Data_filtered <- JD_Data[filtered_rows, ]

# Define replicates and conditions for DESeq2
replicates <- c("read_count_r1_", "read_count_r2_")
cd1 <- "KO2hpf"
cd2 <- "KO6hpf"
Condition1 <- paste(replicates, cd1, sep = "")
Condition2 <- paste(replicates, cd2, sep = "")

# Prepare data matrix for DESeq2 using filtered data
myData <- as.matrix(ceiling(cbind(JD_Data_filtered[, Condition1], JD_Data_filtered[, Condition2])), ncol = 2 * length(replicates))
DataCond <- factor(rep(1:2, each = length(replicates)))

# Create DESeq dataset from the filtered data
DESeq_Data <- DESeqDataSetFromMatrix(myData, DataFrame(DataCond), ~ DataCond)

# Run DESeq analysis
DESeq_results <- DESeq(DESeq_Data)

# Store the results
DESeq_resAnalyzed <- list()
DESeq_resAnalyzed$default <- results(DESeq_results)
rownames(DESeq_resAnalyzed$default) <- as.character(JD_Data_filtered[, 1])

# Plot MA plot
pdf(paste("Results_", cd2, "vs_", cd1, ".pdf", sep = ""), width = 25, height = 15)
par(mfrow = c(2, 2))
plotMA(DESeq_resAnalyzed$default, main = paste(cd2, "vs.", cd1, "defaultFit", sep = ""))
dev.off()

# PCA plot
rld <- rlog(DESeq_Data, blind = FALSE)  # Regularized log transformation for PCA
pdf(paste("PCA_", cd2, "vs_", cd1, "Compare.pdf", sep = ""), width = 10, height = 7)
plotPCA(rld, intgroup = "DataCond")
dev.off()

write.csv(DESeq_resAnalyzed$default, file = paste("", file_name, "_",cd2,"vs_", cd1,"Filtered10_defaultFit_DESeq_WTythdf2KO_output_count.csv", sep = ""))


