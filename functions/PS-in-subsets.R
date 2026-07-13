# Calculate PS within the subsets of a given variable

# Make subsets of variable 
subsetter <- function(data, var){
  split.data <- split(data, data[[var]])
  return(split.data)
}



# Calculate PS in each dataset
calc.ps <- function(subset.list, covs, response){
  for (i in seq_along(subset.list)){
    # fit PS model
    psmod <- glm(reformulate(covs, response = response), 
                 family = binomial(),
                 data = subset.list[[i]])
    subset.list[[i]]$PS <- predict(psmod, type = "response")
    #print(i)
  }
  return(subset.list)
}

# Function to calculate ps within subsets of given variable
  # covs are the covariates, with a -1
  # response is the trt variable
  # var is the variable that indicates the subsetting
  ps.subset <- function(data, covs, response, var) {
    splits <- subsetter(data, var)
    splits.ps <- calc.ps(splits, covs, response)
    # Rejoin the subsets 
    combined.splits <- do.call(rbind, splits.ps)
    return(combined.splits)
  }

