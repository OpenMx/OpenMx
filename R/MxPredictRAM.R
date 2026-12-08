#------------------------------------------------------------------------------
# Author: Timothy C. Bates
# Date: 2026-09-04
# Filename: MxPredictRAM
# Purpose: predict() support for RAM models via conditional expectations
#------------------------------------------------------------------------------
#
# RAM prediction is conditional expectation under the model-implied joint
# Gaussian over manifest + latent variables:
#
#   type='latent'   E[latents | observed manifests]   (one call per row)
#   type='observed' E[each manifest | other manifests] (one call per target)
#
# The linear algebra lives in R/MxPredictRAMMoments.R (imxRAMImpliedMoments,
# imxGaussianConditional); this file only moves moments between the model
# and that algebra. Rows sharing a missingness pattern and definition
# variable values share one moment evaluation.


#------------------------------------------------------------------------------
#' imxPredictRAM
#'
#' This is an internal function exported for those people who know
#' what they are doing. Worker behind \code{\link{predict.MxModel}} for
#' RAM models: conditional expectations under the model-implied joint
#' Gaussian.
#'
#' @param model a run MxModel with a RAM expectation. With \code{newdata}
#'   the model need not hold raw data itself (e.g. fitted on covariances).
#' @param newdata an optional data.frame of new rows, holding every manifest
#'   and definition variable the model uses; or raw MxData. Predictions are
#'   conditioned on these rows without refitting.
#' @param type \code{'latent'} or \code{'observed'}.
#' @param level confidence level for the interval slices.
#' @return An array of dimension [row, variable, c("est","lower","upper")].
#'   Multigroup models return a named list of such arrays.
#' @seealso [predict.MxModel()], [imxGaussianConditional()], [imxRAMImpliedMoments()]
imxPredictRAM <- function(model, newdata=NULL, type=c('latent', 'observed'), level=.95) {
	type <- match.arg(type)
	warnModelCreatedByOldVersion(model)
	if (imxIsMultilevel(model)) {
		stop("Predictions from multilevel models are not supported.", call.=FALSE)
	}
	# Handling of multigroup models (mirrors mxFactorScores): one array per
	# group, named by group. Shared newdata is passed to every group, which
	# validates its own columns.
	if (is.null(model$expectation) && (class(model$fitfunction) %in% "MxFitFunctionMultigroup")) {
		submNames <- sapply(strsplit(model$fitfunction$groups, ".", fixed=TRUE), "[", 1)
		ret <- list()
		for (amod in submNames) {
			ret[[amod]] <- imxPredictRAM(model[[amod]], newdata=newdata, type=type, level=level)
		}
		return(ret)
	}
	if (!("MxExpectationRAM" %in% class(model$expectation))) {
		stop("predict worker 'imxPredictRAM' is only implemented for RAM expectations")
	}
	Fm <- mxEvalByName(model$expectation$F, model, TRUE)
	manvars <- model@manifestVars
	if (!length(manvars)) {
		manvars <- model$expectation@dims[1:nrow(Fm)]
	}
	latvars <- model@latentVars
	if (!length(latvars) && ncol(Fm) > nrow(Fm)) {
		latvars <- model$expectation@dims[(nrow(Fm)+1):ncol(Fm)]
	}
	targets <- if (type == 'latent') latvars else manvars
	if (!length(targets)) {
		stop(paste0("predict with type='", type, "' found no ",
			ifelse(type == 'latent', 'latent', 'manifest'), ' variables to predict'))
	}
	defvars <- findIntramodelDefVars(model)
	if (is.null(newdata)) {
		if (is.null(model$data) || model$data$type != 'raw') {
			stop("predict for RAM models requires raw data in the model or 'newdata' to predict onto")
		}
	} else {
		if (is(newdata, "MxData")) {
			if (newdata$type != 'raw') {
				stop("predict 'newdata' as MxData must hold raw (not summary) data")
			}
			newdata <- as.data.frame(newdata$observed)
		}
		if (!is.data.frame(newdata)) {
			stop("predict 'newdata' must be a data.frame or MxData object")
		}
		# Validated before mxModel() sees it so failures name our
		# contract, not the model builder's internals.
		imxPredictRAMCheckData(newdata, manvars, defvars, "newdata")
		# A copy: the caller's model keeps its data and run state.
		model <- mxModel(model, mxData(observed=newdata, type='raw'))
	}
	if (!single.na(model$expectation$thresholds)) {
		stop('predict for RAM models cannot be computed when there are thresholds (ordinal data).')
	}
	dat <- model@data@observed
	imxPredictRAMCheckData(dat, manvars, defvars, "data")
	n <- nrow(dat)
	allvars <- c(manvars, latvars)
	pattern <- apply(dat[, manvars, drop=FALSE], 1,
		function(r) paste(as.integer(is.na(r)), collapse=""))
	if (length(defvars)) {
		pattern <- paste(pattern, apply(dat[, defvars, drop=FALSE], 1,
			function(r) paste(r, collapse="\r")), sep="|")
	}
	z <- qnorm(1 - (1 - level)/2)
	pred <- array(NA, dim=c(n, length(targets), 3),
		dimnames=list(NULL, targets, c("est", "lower", "upper")))
	for (block in split(seq_len(n), pattern)) {
		i <- block[1]
		Am <- mxEvalByName(model$expectation$A, model, TRUE, defvar.row=i)
		Sm <- mxEvalByName(model$expectation$S, model, TRUE, defvar.row=i)
		Mm <- mxEvalByName(model$expectation$M, model, TRUE, defvar.row=i)
		ord <- imxPredictRAMOrder(Am, allvars)
		mm <- imxRAMImpliedMoments(Am[ord, ord], Sm[ord, ord],
			Mm[, ord, drop=FALSE], allvars)
		for (r in block) {
			x <- unlist(dat[r, manvars])
			if (type == 'latent') {
				got <- imxGaussianConditional(mm$mu, mm$Sigma, x, latvars)
				pred[r, , 1] <- got$est
				pred[r, , 2] <- got$est - z * got$se
				pred[r, , 3] <- got$est + z * got$se
			} else {
				for (j in seq_along(manvars)) {
					got <- imxGaussianConditional(mm$mu, mm$Sigma, x, manvars[j])
					pred[r, j, 1] <- got$est
					pred[r, j, 2] <- got$est - z * got$se
					pred[r, j, 3] <- got$est + z * got$se
				}
			}
		}
	}
	pred
}


#------------------------------------------------------------------------------
#' imxPredictRAMCheckData
#'
#' This is an internal function exported for those people who know
#' what they are doing. Checks that \code{dat} holds every manifest and
#' definition variable, and that manifests are numeric.
#'
#' @param dat data.frame of rows to condition on.
#' @param manvars manifest variable names.
#' @param defvars definition variable names (may be NULL).
#' @param where label used in error messages (\code{'newdata'} or \code{'data'}).
#' @return \code{invisible(NULL)}.
#' @seealso [imxPredictRAM()]
imxPredictRAMCheckData <- function(dat, manvars, defvars, where) {
	lost <- setdiff(c(manvars, defvars), colnames(dat))
	if (length(lost)) {
		stop(paste0("predict for RAM models needs these variables in ", where, ": ",
			paste(sQuote(lost), collapse=", ")))
	}
	notnum <- manvars[!sapply(dat[, manvars, drop=FALSE], is.numeric)]
	if (length(notnum)) {
		stop(paste0("predict for RAM models needs numeric ", where,
			" for manifest variables: ", paste(sQuote(notnum), collapse=", ")))
	}
	invisible(NULL)
}


#------------------------------------------------------------------------------
#' imxPredictRAMOrder
#'
#' This is an internal function exported for those people who know
#' what they are doing. Maps a RAM matrix onto \code{c(manifest, latent)}
#' order. Named matrices are matched by dimnames; unnamed matrices keep
#' positional order (path-specified models: manifests then latents).
#'
#' @param mat evaluated RAM matrix (A, S, or M columns).
#' @param allvars character vector \code{c(manifestVars, latentVars)}.
#' @return Integer permutation of columns/rows of \code{mat}.
#' @seealso [imxPredictRAM()], [imxRAMImpliedMoments()]
imxPredictRAMOrder <- function(mat, allvars) {
	dn <- colnames(mat)
	if (!length(dn)) {
		return(seq_along(allvars))
	}
	ord <- match(allvars, dn)
	if (any(is.na(ord))) {
		stop(paste("predict for RAM models cannot match RAM matrix columns to",
			paste(sQuote(allvars[is.na(ord)]), collapse=", ")))
	}
	ord
}
