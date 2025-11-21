shh <- suppressPackageStartupMessages
shh(library("iBET"))
shh(library("msigdbr"))
shh(library("SummarizedExperiment"))
shh(library("DESeq2"))

# Load data
dds <- readRDS("T720A_15_dds.RDS")
dds.meta <- metadata(dds)

#Filter low counts genes, summary statistics

dds <- dds
counts_dds<-counts(dds)
dim(counts(dds)) 
summary(counts(dds))

#Boxplot
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds[, 1:26],
        log = "y", 
        ylim = c(1, 5e+06),
        las = 2, # Rotate x-axis labels for readability
        col = "lightblue", # Add color
        main = "Distribution of Counts (Log Scale)",
        ylab = "Counts",
        xlab = "Samples")

#Library size 
library_size <- colSums(counts_dds)

# Barplot
barplot(library_size, 
        col = "steelblue", 
        main = "Library Size Before Filtering", 
        ylab = "Total Counts", 
        xlab = "Samples", 
        las = 2)

mean_counts <- apply(counts_dds, 2, mean)  # Mean for each sample
median_counts <- apply(counts_dds, 2, median)  # Median for each sample

# Combine mean and median into a data frame
summary_stats <- data.frame(
  Sample = colnames(counts_dds),
  Mean = mean_counts,
  Median = median_counts)

# View the data frame
print(summary_stats)

library(reshape2)
library(ggplot2)
summary_melt <- melt(summary_stats, id.vars = "Sample", variable.name = "Statistic")
ggplot(summary_melt, aes(x = Sample, y = value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean and Median Counts per Sample",
       x = "Sample",
       y = "Counts",
       fill = "Statistic")

#cutoff 3
dds <- dds
keep <- rowSums(counts(dds) >= 10) >= 3
dds_3 <- dds[keep,]
counts_dds_3<-counts(dds_3)
dim(counts_dds_3)
summary(counts_dds_3)

#Boxplot
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_3[, 1:26],
        log = "y", 
        ylim = c(1, 5e+06),
        las = 2, # Rotate x-axis labels for readability
        col = "lightblue", # Add color
        main = "Distribution of Filtered Counts (Log Scale)",
        ylab = "Counts",
        xlab = "Samples")

#Boxplot by genotype
conditions <- colData(dds_3)$genotype
boxplot(split(log2(counts_dds_3+1), conditions),
        las = 2, col = c("lightblue", "pink"), # Customize colors
        main = "Counts by Condition",
        ylab = "Log2(Counts + 1)")

#Boxplot by genotype_2
conditions <- colData(dds_3)$genotype_2
boxplot(split(log2(counts_dds_3+1), conditions),
        las = 2, col = c("lightblue", "pink"), # Customize colors
        main = "Counts by Condition",
        ylab = "Log2(Counts + 1)")

#Library size 
library_size_3 <- colSums(counts_dds_3)

# Barplot
barplot(library_size_3, 
        col = "steelblue", 
        main = "Library Size After Filtering", 
        ylab = "Total Counts", 
        xlab = "Samples", 
        las = 2)

mean_counts_3 <- apply(counts_dds_3, 2, mean)  # Mean for each sample
median_counts_3 <- apply(counts_dds_3, 2, median)  # Median for each sample

# Combine mean and median into a data frame
summary_stats_3 <- data.frame(
  Sample = colnames(counts_dds_3),
  Mean = mean_counts_3,
  Median = median_counts_3)

# View the data frame
print(summary_stats_3)

library(reshape2)
library(ggplot2)
summary_melt_3 <- melt(summary_stats_3, id.vars = "Sample", variable.name = "Statistic")
ggplot(summary_melt_3, aes(x = Sample, y = value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean and Median Counts per Sample",
       x = "Sample",
       y = "Counts",
       fill = "Statistic")

#cutoff 5
dds <- dds
keep <- rowSums(counts(dds) >= 10) >= 5
dds_5 <- dds[keep,]
counts_dds_5<-counts(dds_5)
dim(counts_dds_5)
summary(counts_dds_5)
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_5[,1:26],
        log = "y", 
        ylim = c(1, 5e+06)) 

#Boxplot
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_5[, 1:26],
        log = "y", 
        ylim = c(1, 5e+06),
        las = 2, # Rotate x-axis labels for readability
        col = "lightblue", # Add color
        main = "Distribution of Filtered Counts (Log Scale)",
        ylab = "Counts",
        xlab = "Samples")

#Boxplot by genotype
conditions <- colData(dds_5)$genotype
boxplot(split(log2(counts_dds_5+1), conditions),
        las = 2, col = c("lightblue", "pink"), # Customize colors
        main = "Counts by Condition",
        ylab = "Log2(Counts + 1)")

#Library size 
library_size_5 <- colSums(counts_dds_5)

# Barplot
barplot(library_size_5, 
        col = "steelblue", 
        main = "Library Size After Filtering", 
        ylab = "Total Counts", 
        xlab = "Samples", 
        las = 2)

mean_counts_5 <- apply(counts_dds_5, 2, mean)  # Mean for each sample
median_counts_5 <- apply(counts_dds_5, 2, median)  # Median for each sample

# Combine mean and median into a data frame
summary_stats_5 <- data.frame(
  Sample = colnames(counts_dds_5),
  Mean = mean_counts_5,
  Median = median_counts_5)

# View the data frame
print(summary_stats_5)

summary_melt_5 <- melt(summary_stats_5, id.vars = "Sample", variable.name = "Statistic")
ggplot(summary_melt_5, aes(x = Sample, y = value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean and Median Counts per Sample",
       x = "Sample",
       y = "Counts",
       fill = "Statistic")


#cutoff 5 20
dds <- dds
keep <- rowSums(counts(dds) >= 20) >= 5
dds_5_20 <- dds[keep,]
counts_dds_5_20<-counts(dds_5_20)
dim(counts_dds_5_20)
summary(counts_dds_5_20)
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_5_20[,1:26],
        log = "y", 
        ylim = c(1, 5e+06)) 

#Boxplot
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_5_20[, 1:26],
        log = "y", 
        ylim = c(1, 5e+06),
        las = 2, # Rotate x-axis labels for readability
        col = "lightblue", # Add color
        main = "Distribution of Filtered Counts (Log Scale)",
        ylab = "Counts",
        xlab = "Samples")

#Boxplot by genotype
conditions <- colData(dds_5_20)$genotype
boxplot(split(log2(counts_dds_3+1), conditions),
        las = 2, col = c("lightblue", "pink"), # Customize colors
        main = "Counts by Condition",
        ylab = "Log2(Counts + 1)")

#Library size 
library_size_5_20 <- colSums(counts_dds_5_20)

# Barplot
barplot(library_size_5_20, 
        col = "steelblue", 
        main = "Library Size After Filtering", 
        ylab = "Total Counts", 
        xlab = "Samples", 
        las = 2)

mean_counts_5_20 <- apply(counts_dds_5_20, 2, mean)  # Mean for each sample
median_counts_5_20 <- apply(counts_dds_5_20, 2, median)  # Median for each sample

# Combine mean and median into a data frame
summary_stats_5_20 <- data.frame(
  Sample = colnames(counts_dds_5_20),
  Mean = mean_counts_5_20,
  Median = median_counts_5_20)

# View the data frame
print(summary_stats_5_20)

summary_melt_5_20 <- melt(summary_stats_5_20, id.vars = "Sample", variable.name = "Statistic")
ggplot(summary_melt_5_20, aes(x = Sample, y = value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean and Median Counts per Sample",
       x = "Sample",
       y = "Counts",
       fill = "Statistic")


#cutoff 10
dds <- dds
keep <- rowSums(counts(dds) >= 10) >= 10
dds_10 <- dds[keep,]
counts_dds_10<-counts(dds_10)
dim(counts_dds_10)
summary(counts_dds_10)
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_10[,1:26],
        log = "y", 
        ylim = c(1, 5e+06))

#Boxplot
par(mar = c(5, 5, 4, 2) + 0.1, cex = 1.2)
boxplot(counts_dds_10[, 1:26],
        log = "y", 
        ylim = c(1, 5e+06),
        las = 2, # Rotate x-axis labels for readability
        col = "lightblue", # Add color
        main = "Distribution of Filtered Counts (Log Scale)",
        ylab = "Counts",
        xlab = "Samples")

#Boxplot by genotype
conditions <- colData(dds_10)$genotype
boxplot(split(log2(counts_dds_10+1), conditions),
        las = 2, col = c("lightblue", "pink"), # Customize colors
        main = "Counts by Condition",
        ylab = "Log2(Counts + 1)")

#Library size 
library_size_10 <- colSums(counts_dds_10)

# Barplot
barplot(library_size_10, 
        col = "steelblue", 
        main = "Library Size After Filtering", 
        ylab = "Total Counts", 
        xlab = "Samples", 
        las = 2)

mean_counts_10 <- apply(counts_dds_10, 2, mean)  # Mean for each sample
median_counts_10 <- apply(counts_dds_10, 2, median)  # Median for each sample

# Combine mean and median into a data frame
summary_stats_10 <- data.frame(
  Sample = colnames(counts_dds_10),
  Mean = mean_counts_10,
  Median = median_counts_10)

# View the data frame
print(summary_stats_10)

summary_melt_10 <- melt(summary_stats_10, id.vars = "Sample", variable.name = "Statistic")
ggplot(summary_melt_10, aes(x = Sample, y = value, fill = Statistic)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean and Median Counts per Sample",
       x = "Sample",
       y = "Counts",
       fill = "Statistic")


#Normalized counts
normalized_counts <- counts(dds, normalized = TRUE)
keep <- rowSums(normalized_counts >= 10) >= 3
dds_normalized_3 <- dds[keep,]

mean_counts <- rowMeans(normalized_counts)
keep <- mean_counts >= 10
dds_normalized_meancounts <- dds[keep,]




#DESeq2
dds <- dds

# Save comparisons in a list and slap onto the DDS metadata.
# Genotypes= 
dds$genotype <- as.character(dds$genotype)
dds$genotype <- as.factor(dds$genotype)
design(dds) <- formula(~ genotype)
dds <- DESeq(dds)
assay(dds, "vst") <- assay(vst(dds))

res <- results(dds)
head(res)
summary(res$baseMean)

hist(res$baseMean, breaks = 50, main = "Distribution of Mean Counts")
log_baseMean <- log2(res$baseMean + 1)

hist(log_baseMean, breaks = 50, main = "Log2-transformed Distribution of Mean Counts")

# Define a threshold for highly expressed genes
threshold <- 10000  # Example threshold for baseMean (adjust as needed)
filtered_res <- res[res$baseMean < threshold, ]

# Plot the histogram of baseMean for filtered data
hist(filtered_res$baseMean, breaks = 50, main = "Filtered Distribution of Mean Counts")

# Filter genes with baseMean < 10
filtered_res <- res[res$baseMean >= 10, ]

# Plot histogram of filtered data
hist(filtered_res$baseMean, breaks = 50, main = "Filtered Distribution of Mean Counts")