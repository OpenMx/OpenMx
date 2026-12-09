%
%   Copyright 2026 by the individuals mentioned in the source code history
%
\name{omxEvalFit}
\alias{omxEvalFit}
\title{Evaluate a Model's Fit Function Without Optimizing}
\description{
Evaluates the fit function of an \code{MxModel} once, at its current free-parameter values, without optimizing. Useful for Markov-chain Monte Carlo over model likelihoods, likelihood grids and profiles, score tests without refitting, start-value checks, and custom estimators built on OpenMx likelihoods.
}
\usage{
omxEvalFit(model, options = list(), return = c("model", "value"))
}
\arguments{
\item{model}{An \code{MxModel}, fitted or not. Evaluation uses the current free values; nothing is optimized.}

\item{options}{A named list of \code{mxOption} key/value pairs applied to a copy of the model before evaluation. See \code{\link[=mxOption]{mxOption}()} for the valid keys. Unknown names are an error.}

\item{return}{\code{"model"} returns the evaluated model; \code{"value"} returns the numeric fit-function value.}
}
\details{
No optimization happens: free parameters are identical before and after. Options set on the model are inherited; \code{options} overrides them on the evaluated copy (the caller's model is untouched).

The returned value is deterministic given parameters \emph{and} options: fit values for ordinal models depend on integration settings such as \code{mvnRelEps}, so comparisons across runs must hold those fixed.
}
\value{
With \code{return="model"}, the evaluated \code{MxModel}. With \code{return="value"}, the numeric fit-function value in fit-function units (e.g., -2 log-likelihood for maximum likelihood).
}
\seealso{
\code{\link[=mxRun]{mxRun}()}, \code{\link[=mxComputeOnce]{mxComputeOnce}()}, \code{\link[=mxOption]{mxOption}()}
}
\examples{
\dontrun{
library(OpenMx)
df = data.frame(x = rnorm(60), y = rnorm(60))
m1 = mxModel("t", type = "RAM", manifestVars = c("x", "y"),
	mxPath("one", to = c("x", "y")), mxPath("x", to = "y"),
	mxPath("x", arrows = 2), mxPath("y", arrows = 2),
	mxData(df, type = "raw"))
omxEvalFit(m1, return = "value")
}
}
