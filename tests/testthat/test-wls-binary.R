library(OpenMx)
library(MASS)
library(testthat)

mxOption(key='Number of Threads', value=1)

context("binary as continuous")

set.seed(1)

AA <- matrix(c(0.000000000, 0.000000000, 0.000000000, -0.093530939,
	           0.000000000, 0.000000000, 0.000000000, -0.063013490,
			   0.000000000, 0.000000000, 0.000000000, 0.002058237,
			   0.000000000, 0.000000000, 0.000000000, 0.000000000), 4, 4)

II <- diag(4)

SS <- matrix(c(0.6425661, 0.0000000, 0.0000000, 0.0000000,
               0.0000000, 0.2484829, 0.0000000, 0.0000000,
               0.0000000, 0.0000000, 0.1328543, 0.0000000,
               0.0000000, 0.0000000, 0.0000000, 0.2774592),4,4)

impCov <- solve(II - AA) %&% SS

mu <-  c(5.670912, 0.4610513, 0.177309, 1.967147)

dat <- as.data.frame(mvrnorm(1000, mu = mu, Sigma = impCov))
colnames(dat) <- c("age", "sex", "snp", "sumsc")
phenoData<- dat

phenoData$sex <- ifelse(phenoData$sex > .46, 1 , 0)  # binary but treat as continuous
covariates<- c("sex")

DepVar <- "sumsc"

snpMu     <- mxPath(from = "one", to = covariates , free = T, labels = paste0(covariates ,"Mean"))
snpBeta   <- mxPath(from = covariates, to = DepVar, labels = paste0(covariates ,"Reg"), values = 0, free = T)
snpres    <- mxPath(from = covariates, arrows=2, values=1, free = T, labels = paste(covariates, "res", sep = "_"))
resid     <- mxPath(from = DepVar, arrows=2, values=1, free = T, labels = paste(DepVar, "res", sep = "_"))
itemMean  <- mxPath(from = 'one', to = DepVar, free= T, values = 1, labels = paste0(DepVar, "Mean"))
dat       <- mxData(observed=phenoData, type="raw")
fun <- mxFitFunctionWLS(type = "WLS", allContinuousMethod= "marginals")
wlsTest4 <- mxModel("GWAS", type="RAM", manifestVars = c(covariates, DepVar), snpMu, snpBeta, snpres, resid, itemMean, dat, fun  )

test_that("binary variable treated as continuous triggers WLS rank-deficient gradient error", {
	expect_error(
		mxRun(wlsTest4),
		"the uw matrix is rank deficient as determined by LU factorization; perfectly correlated gradients: [3,1]",
		fixed = TRUE
	)
})

test_that("exact binary-as-continuous variable (p = 0.25) triggers WLS rank-deficient gradient error", {
	set.seed(1)
	nObs = 200
	binaryVar = c(rep(1, 50), rep(0, 150))
	contVar = rnorm(nObs)
	binaryData = data.frame(binaryVar = binaryVar, contVar = contVar)
	expect_error(
		omxAugmentDataWithWLSSummary(mxData(binaryData, "raw"), type = "WLS", allContinuousMethod = "marginals"),
		"the uw matrix is rank deficient as determined by LU factorization; perfectly correlated gradients: [3,1]",
		fixed = TRUE
	)
})

test_that("exact linear dependence among continuous variables triggers WLS rank-deficient uw error", {
	set.seed(1)
	nObs = 200
	x1 = rnorm(nObs)
	x2 = rnorm(nObs)
	linDepData = data.frame(x1 = x1, x2 = x2, x3 = x1 + x2)
	expect_error(
		omxAugmentDataWithWLSSummary(mxData(linDepData, "raw"), type = "WLS", allContinuousMethod = "marginals"),
		"the uw matrix is rank deficient as determined by LU factorization; perfectly correlated gradients:",
		fixed = TRUE
	)
})

test_that("well-conditioned continuous WLS satisfies asymCov and useWeight inverse invariant", {
	set.seed(1)
	nObs = 200
	x1 = rnorm(nObs)
	x2 = rnorm(nObs)
	wellCondData = data.frame(x1 = x1, x2 = x2)
	wellCondSummary = omxAugmentDataWithWLSSummary(mxData(wellCondData, "raw"), type = "WLS", allContinuousMethod = "marginals")
	invProd = (nObs^2) * (wellCondSummary$observedStats$asymCov %*% wellCondSummary$observedStats$useWeight)
	expect_equal(unname(invProd), diag(nrow(invProd)), tolerance = 1e-10)
})

mxOption(reset=TRUE)
