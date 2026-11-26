#  removeBatchEffect.R

#  A refinement would be to empirical Bayes shrink
#  the batch effects before subtracting them.

removeBatchEffect <- function(x,batch=NULL,batch2=NULL,covariates=NULL,design=NULL,group=NULL,...)
#  Remove batch effects from matrix of expression data
#  Gordon Smyth and Carolyn de Graaf
#  Created 1 Aug 2008. Last revised 7 May 2025.
{
#	Extract expression matrix and any embedded weights (without forwarding printer$ndups)
	if(inherits(x,"data.frame")) {
		x <- as.matrix(x)
		y <- list(exprs=x)
	} else {
		y <- getEAWP(x)
		x <- y$exprs
	}

#	Covariates to remove (batch effects)
	if(is.null(batch) && is.null(batch2) && is.null(covariates)) return(x)
	if(!is.null(batch)) {
		batch <- as.factor(batch)
		contrasts(batch) <- contr.sum(levels(batch))
		batch <- model.matrix(~batch)[,-1,drop=FALSE]
	}
	if(!is.null(batch2)) {
		batch2 <- as.factor(batch2)
		contrasts(batch2) <- contr.sum(levels(batch2))
		batch2 <- model.matrix(~batch2)[,-1,drop=FALSE]
	}
	if(!is.null(covariates)) {
		covariates <- as.matrix(covariates)
		covariates <- t(t(covariates) - colMeans(covariates))
	}
	X.batch <- cbind(batch,batch2,covariates)

#	Covariates to keep (experimental conditions)
	if(!is.null(group)) {
		group <- as.factor(group)
		design <- model.matrix(~group)
	}

#	Check design
	if(is.null(design)) {
		message("design matrix of interest not specified. Assuming a one-group experiment.")
		design <- matrix(1,ncol(x),1)
	}

#	Fit combined linear model
	dot_names <- names(list(...))
	has_weights_arg <- !is.null(dot_names) && any(!is.na(pmatch(dot_names,"weights")))
	if(is.null(y$weights) || has_weights_arg) {
		fit <- lmFit(x,cbind(design,X.batch),...)
	} else {
		fit <- lmFit(x,cbind(design,X.batch),weights=y$weights,...)
	}

#	Subtract batch effects adjusted for experimental conditions
	beta <- fit$coefficients[,-(1:ncol(design)),drop=FALSE]
	beta[is.na(beta)] <- 0
	x - beta %*% t(X.batch)
}
