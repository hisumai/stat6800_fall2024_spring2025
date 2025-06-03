
# R Code to serve as a calling function for the findMLE() function in findMLE3D.R

## To run the code: $ Rscript --vanilla ./Maitra_code/main.R data_sim_RGB_R_v3.txt

source(file="/home/user123/STAT6800_F24_Codes/Project/Maitra_code/Kumaraswamy.R",echo=F)

source(file="/home/user123/STAT6800_F24_Codes/Project/Maitra_code/findMLE3D.R",echo=F)



# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)

# Check if a data file was provided
if (length(args) == 0) {
    stop("Please provide a data file as an argument.")
}


# Function to detect delimiter by counting occurrences in the first line
detect_delimiter <- function(line) {
    #delimiters <- c(" "=" ", "," = ",", "\t" = "\t", ";" = ";", "|" = "|")
    delimiters <- c(" ",",","\t",";",":")
    counts <- sapply(delimiters, function(delim) lengths(regmatches(line, gregexpr(delim, line))))
    print(counts)
    # Choose delimiter with the maximum count (most occurrences)
    detected <- names(which.max(counts))
    return(detected)
}



#detect_delimiter <- function(line) {
#     delimiters <- c(" ",",","\t",";","|",":")
#}


# Check the first line of the data file
file_path <- args[1]
first_line <- readLines(args[1],n = 1)

cat("First line:\n", first_line, "\n")

# Detect delimiter
delimiter <- detect_delimiter(first_line)
cat("Detected delimiter:", ifelse(delimiter == "\t", "\\t (tab)", delimiter), "\n")

# Determine if it looks like a header by checking for alphabetic characters
header_present <- grepl("[a-zA-Z]", first_line)

cat("Header present:", header_present, "\n")

# Now read the data using the detected delimiter and header presence
# Note: For tab delimiter, use sep = "\t"
if (delimiter == "\t") {
    sep_used <- "\t"
} else if (delimiter == " "){
    sep_used <- ""
} else {
    sep_used <- delimiter
}


# Read the provided data file
data <- read.table(file_path, header = header_present, sep = sep_used)

# Preview Head of data
cat("Head of Data\n")
print(head(data))
cat("Tail of Data\n")
print(tail(data))

# Compute MLE of data
findMLE3D(X=data)

