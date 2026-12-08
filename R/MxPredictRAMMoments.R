#------------------------------------------------------------------------------
# Author: Timothy C. Bates
# Date: 2026-09-04
# Filename: MxPredictRAMMoments
# Purpose: Model-free implied moments for RAM structures (predict() support)
#------------------------------------------------------------------------------
#
# Pure base-R linear algebra: no MxModel, no compiled code, no data.
# Given numeric RAM matrices over ALL variables (manifest + latent),
# returns the model-implied joint mean vector and covariance matrix:
#
#   mu    = (I - A)^{-1} M
#   Sigma = (I - A)^{-1} S (I - A)^{-T}
#
# This mirrors the algebra already used inline by the 'Regression' method
# of mxFactorScores (see R/MxFactorScores.R), factored out so it can be
# unit-tested with plain Rscript and reused by predict() for both
# type='latent' and type='observed' conditioning.
#
# Conditioning itself lives in imxGaussianConditional() below: given joint
# moments and one row of (possibly incomplete) data, it returns the
# conditional mean and standard error of each target variable.


#------------------------------------------------------------------------------
#' imxGaussianConditional
#'
#' This is an internal function exported for those people who know
#' what they are doing. Conditional mean and standard error of
#' \code{targets} given one row of (possibly incomplete) data under a
#' joint Gaussian.
#'
#' @param mu named numeric vector of (implied) means for all variables.
#' @param Sigma named covariance matrix for all variables, conformable
#'   with \code{mu}.
#' @param x named numeric vector of observed values for a single row.
#'   Entries that are \code{NA} are treated as missing and carry no
#'   information; variables absent from \code{x} are treated likewise.
#' @param targets character vector of variables whose conditional moments
#'   are wanted. Must be names in \code{mu}.
#' @return A list with \code{est} and \code{se} (named numeric, one per target).
#' @seealso [imxRAMImpliedMoments()], [imxPredictRAM()], [predict.MxModel()]
imxGaussianConditional <- function(mu, Sigma, x, targets) {
	if (is.null(names(mu)) || any(targets %in% names(mu) == FALSE)) {
		stop("imxGaussianConditional: every target must name a variable in 'mu'")
	}
	# Note: targets are excluded from the conditioning set, so callers
	# predicting observed variables pass one target at a time and each
	# manifest is conditioned on all *other* non-missing manifests.
	avail <- intersect(names(x)[!is.na(x)], names(mu))
	obs <- setdiff(avail, targets)
	if (length(obs) == 0) {
		est <- mu[targets]
		se <- sqrt(diag(Sigma[targets, targets, drop=FALSE]))
	} else {
		Soo <- Sigma[obs, obs, drop=FALSE]
		SooInv <- tryCatch(solve(Soo), error=function(e) stop(paste(
			"imxGaussianConditional: the observed variables",
			paste(sQuote(obs), collapse=", "),
			"have a singular covariance matrix; they carry redundant information")))
		dx <- x[obs] - mu[obs]
		est <- mu[targets] + drop(Sigma[targets, obs, drop=FALSE] %*% SooInv %*% dx)
		condVar <- Sigma[targets, targets, drop=FALSE] -
			Sigma[targets, obs, drop=FALSE] %*% SooInv %*% Sigma[obs, targets, drop=FALSE]
		se <- sqrt(pmax(diag(condVar), 0))
	}
	names(est) <- names(se) <- targets
	list(est=est, se=se)
}


#------------------------------------------------------------------------------
#' imxRAMImpliedMoments
#'
#' This is an internal function exported for those people who know
#' what they are doing. Model-implied joint mean and covariance of a
#' RAM structure: \eqn{\mu = (I-A)^{-1} M},
#' \eqn{\Sigma = (I-A)^{-1} S (I-A)^{-T}}.
#'
#' @param A numeric square matrix of asymmetric (single-headed) paths over
#'   all variables (manifest + latent), in the order given by \code{vars}.
#' @param S numeric square symmetric matrix of symmetric (double-headed)
#'   paths, conformable with \code{A}.
#' @param M numeric one-row matrix (or vector) of means/intercepts, one
#'   entry per variable in \code{vars} order.
#' @param vars character vector of all variable names, in matrix order.
#' @return A list with \code{mu} (named numeric) and \code{Sigma} (named matrix).
#' @seealso [imxGaussianConditional()], [imxPredictRAM()], [predict.MxModel()]
imxRAMImpliedMoments <- function(A, S, M, vars) {
	n <- length(vars)
	if (!is.matrix(A) || nrow(A) != n || ncol(A) != n) {
		stop(paste("imxRAMImpliedMoments: 'A' must be a square matrix with",
			"one row/column per variable in 'vars'"))
	}
	if (!is.matrix(S) || nrow(S) != n || ncol(S) != n) {
		stop(paste("imxRAMImpliedMoments: 'S' must be a square matrix with",
			"one row/column per variable in 'vars'"))
	}
	M <- matrix(M, nrow=1)
	if (ncol(M) != n) {
		stop(paste("imxRAMImpliedMoments: 'M' must hold one mean per",
			"variable in 'vars'"))
	}
	if (any(!is.finite(A)) || any(!is.finite(S)) || any(!is.finite(M))) {
		stop("imxRAMImpliedMoments: 'A', 'S' and 'M' must hold finite values")
	}
	IminusA <- diag(n) - A
	IAinv <- tryCatch(solve(IminusA),
		error=function(e) stop(paste("imxRAMImpliedMoments: (I - A) is",
			"singular; the RAM structure has no finite implied moments")))
	Sigma <- IAinv %*% S %*% t(IAinv)
	mu <- drop(IAinv %*% t(M))
	names(mu) <- vars
	dimnames(Sigma) <- list(vars, vars)
	list(mu=mu, Sigma=Sigma)
}
