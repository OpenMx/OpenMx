#------------------------------------------------------------------------------
# Author: Michael D. Hunter
# Date: 2020-07-09 17:20:21
# Filename: MxPredict
# Purpose: Create an S3 predict method for MxModel objects
#------------------------------------------------------------------------------



#------------------------------------------------------------------------------

#' \code{predict} method for \code{MxModel} objects
#' 
#' @param object an MxModel object from which predictions are desired
#' @param newdata an optional \code{data.frame} object. See details.
#' @param interval character indicating what kind of intervals are desired.  'none' gives no intervals, 'confidence', gives confidence intervals, 'prediction' gives prediction intervals.
#' @param method character the method used to create the predictions.  See details.
#' @param level the confidence or predictions level, ignored if not using intervals
#' @param type character the type of thing you want predicted: latent variables or manifest variables.
#' @param ... further named arguments
#' 
#' @details
#' The \code{newdata} argument is either a \code{data.frame} or \code{MxData} object.  In the latter case is replaces the data in the top level model.  In the former case, it is passed as the \code{observed} argument of \code{mxData} with \code{type='raw'} and must accept the same further arguments as the data in the model passed in the \code{object} argument.
#' 
#' The available methods for prediction are 'ML', 'WeightedML', 'Regression', and 'Kalman'.  See the help page for \code{\link{mxFactorScores}} for details on the first three of these.  The 'Kalman' method uses the Kalman filter to create predictions for state space models.
#' 
#' For RAM models, \code{method='Regression'} is used (and is the default
#' when \code{method} is omitted); other methods stop with an error.
#' Predictions are conditional expectations under the model-implied joint
#' Gaussian over manifest and latent variables, returned as an array of
#' [row, variable, c("est", "lower", "upper")] intervals at the requested
#' \code{level}. With \code{type='latent'} (the default) each row's latent
#' scores condition on that row's observed manifests -- the quantity
#' \code{\link{mxFactorScores}} computes with \code{type='Regression'}.
#' With \code{type='observed'} each manifest conditions on the row's
#' \emph{other} observed manifests, so missing entries are imputed while a
#' fully missing row returns the model-implied (marginal) means.
#' \code{newdata} is a \code{data.frame} (or raw \code{MxData}) holding
#' every manifest and definition variable; the model is not refit, so this
#' also works for models fitted on summary statistics. Multigroup models
#' return a named list with one prediction array per group.
predict.MxModel <- function(object,
                              newdata=NULL,
                              interval=c('none', 'confidence', 'prediction'),
                              method=c('ML', 'WeightedML', 'Regression', 'Kalman'),
                              level=.95,
                              type=c('latent', 'observed'),
                              ...
                             ){
	# NB: captured before match.arg() assigns the default below
	methodWasMissing <- missing(method)
	method <- match.arg(arg=tolower(method), choices=tolower(c('ML', 'WeightedML', 'Regression', 'Kalman')))
	interval <- match.arg(arg=tolower(interval), choices=c('none', 'confidence', 'prediction'))
	type <- match.arg(arg=tolower(type), choices=c('latent', 'observed'))
	# newdata and multigroup models are handled for RAM models (see
	# imxPredictRAM). The state space path below stops on newdata, and
	# multigroup state space models stop in the RAM worker's check.
	if("MxExpectationStateSpace" %in% class(object$expectation)){
		if (!is.null(newdata)) {
			stop("predict 'newdata' is not implemented for state space models; ",
				"only the data the model was fitted to can be scored")
		}
		if(method != 'kalman'){
			stop("State space model prediction is currently only implemented for method='Kalman'")
		}
		ks <- mxKalmanScores(object)
		est <- ks$xPredicted
		# TODO ensure that est is always a matrix
		se <- t(sqrt(matrix(apply(ks$PPredicted, 3, diag), nrow=dim(ks$PPredicted)[1], ncol=dim(ks$PPredicted)[3])))
	} else if ("MxExpectationRAM" %in% class(object$expectation) ||
			(is.null(object$expectation) && "MxFitFunctionMultigroup" %in% class(object$fitfunction))) {
		if (methodWasMissing) method <- 'regression'
		if (method != 'regression') {
			stop("predict method for RAM models is currently only implemented for method='Regression'")
		}
		return(imxPredictRAM(object, newdata=newdata, type=type, level=level))
	} else {
		stop("predict method is currently only implemented for simple state space models and RAM models")
	}
	pred <- array(NA, dim=c(nrow(est), ncol(est), 3))
	pred[,,1] <- est
	pred[,,2] <- est - qnorm(1 - (1-level)/2)*se
	pred[,,3] <- est + qnorm(1 - (1-level)/2)*se
	return(pred)
}

#a <- predict.MxModel(srun, method='Kalman')
#plot(a[,1,1], type='l', ylim=c(-3, 3))
#lines(1:201, a[,1,2], lty=2)
#lines(1:201, a[,1,3], lty=2)


#------------------------------------------------------------------------------



#------------------------------------------------------------------------------



#------------------------------------------------------------------------------



#------------------------------------------------------------------------------



#------------------------------------------------------------------------------

