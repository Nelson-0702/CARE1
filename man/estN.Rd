
\name{estN}
\alias{estN}
\title{Population size estimation using capture-recapture models}

\usage{
estN(z, se = TRUE, nboot = 100, pair = TRUE)
}

\description{
Estimates population size using the sample coverage approach
and prints up to three sets of results, as specified in the
Value section.

Three population size estimators under the sample coverage
framework are:

\describe{
  \item{Nhat-0}{
    Population size estimate under the assumption of independence
    among sources; see Eq. (9) of Chao et al. (2001), or Eq. (12)
    of Chao (2015) for an explicit formula for three-list data.
  }

  \item{Nhat-1}{
    One-step population size estimate for cases with low sample
    coverage; see Eq. (17) of Chao et al. (2001), or Eq. (14)
    of Chao (2015) for an explicit formula for three-list data.
  }

  \item{Nhat}{
    Population size estimate for cases with sufficiently high
    sample coverage; see Eq. (16) of Chao et al. (2001), or Eq. (13)
    of Chao (2015) for an explicit formula for three-list data.
  }
}

Bootstrap standard errors, 95\% confidence intervals, and
parameter estimates are also provided, for each of the above estimators.

\strong{Guideline for estimator selection:}

As a rough guideline, sample coverage is considered sufficiently
high when the estimated sample coverage (\code{C^} in the output)
is at least 55\% and the estimated bootstrap standard error of
\code{Nhat} is less than one-third of the population size estimate.
Otherwise, \code{Nhat-1} is recommended.

When \code{se = FALSE}, the bootstrap standard errors of population size estimates are not
computed.

When \code{pair = TRUE} (default), population size estimates based on each pair of lists are
optionally provided, including the Petersen and Chapman
estimates, together with the standard errors and 95\%
confidence intervals of the Chapman estimates.
}



\arguments{
  \item{z}{
    A vector in the categorical input format required by CARE1,
    or an output object returned by \code{as.record}.
  }

\item{se}{
  A logical variable indicating whether to compute bootstrap
  standard errors and the corresponding 95\% confidence
  intervals for population size estimates under the sample
  coverage approach. Default is \code{TRUE}.

  This argument applies only to the sample coverage approach.
  When \code{pair = TRUE}, the standard errors and corresponding
  95\% confidence intervals of the Chapman estimates are
  computed regardless of the value of \code{se}.
}

  \item{nboot}{
    Number of bootstrap replications, an integer greater than one.
    Default is 100.
  }

  \item{pair}{
    A logical variable indicating whether to compute and print
    population size estimates based on each pair of lists along 
    with standard errors, 95\% confidence intervals. Default is \code{TRUE}.
  }
}



\value{
Returns the following objects and prints up to three sets of results (see the Details section).

\describe{
  \item{(1)}{
    \code{List_counts}: The number of identified cases in each list.
  }

  \item{(2)}{
    \code{Pair_estimates}: Population size estimates based on each pair of lists,
    including the Petersen and Chapman estimates, the standard
    errors of the Chapman estimates, and the corresponding
    95\% confidence intervals. This set is omitted when
    \code{pair = FALSE}.
  }

  \item{(3)}{
    \code{Population_estimates} and \code{Parameter_estimates}: Population size estimates Nhat-0, Nhat-1 and Nhat based on the sample coverage
    approach, including bootstrap standard errors, 95\%
    confidence intervals, and the corresponding parameter estimates.
  }
}

}

\section{Details}{
The following example illustrates the complete output of
\code{estN} for the three-list hepatitis A virus (HAV) dataset
with \code{se = TRUE} and \code{pair = TRUE}.

\preformatted{
estN(Data_HAV, se = TRUE, nboot = 100, pair = TRUE)

(1) NUMBER OF IDENTIFIED CASES IN EACH LIST:
  n1  n2  n3
 135 122 126

(2) ESTIMATES BASED ON EACH PAIR OF LISTS:
          Petersen Chapman    se    cil    ciu
pair(1,2)   336.12  333.56 28.70 288.68 403.41
pair(1,3)   378.00  374.48 35.58 318.61 460.76
pair(2,3)   334.17  331.36 29.93 284.69 404.39

Note 1: Refer to Seber (1982, pages 59 and 60) for the Petersen
        and Chapman estimators, as well as the standard error
        formula for the Chapman estimator.

Note 2: A log-transformation is used to construct the 95% confidence
        interval for the Chapman estimator so that the lower limit
        is greater than the number of distinct individuals
        ascertained in the two lists. Refer to Chao (1987,
        Biometrics, 43, 783-791) for the construction of
        the confidence interval.

(3) SAMPLE COVERAGE APPROACH:
         M      D   C^    est     se    cil     ciu
Nhat-0 271 208.67 0.51 407.00  28.67 361.38  475.66
Nhat   271 208.67 0.51 970.80 772.04 392.74 4293.73
Nhat-1 271 208.67 0.51 507.77  50.15 428.03  628.00

    Parameter estimates:
         u1   u2   u3  r12  r13  r23 r123
Nhat-0 0.33 0.30 0.31 0.21 0.08 0.22 0.73
Nhat   0.14 0.13 0.13 1.89 1.57 1.91 6.35
Nhat-1 0.27 0.24 0.25 0.51 0.34 0.52 1.11

DEFINITIONS for the sample coverage approach:

M: Number of distinct individuals ascertained in at least one list.

D: Average number of distinct cases ascertained across all
   t possible subsets of (t-1) lists. That is, the total number
   of distinct cases minus the average number of cases unique
   to a list.

C^: Estimated sample coverage.

est: Population size estimate.

se: Estimated standard error of the population size estimate based
    on bootstrap replications.

cil: Lower limit of the 95\% confidence interval using a log-transformation.

ciu: Upper limit of the 95\% confidence interval using a log-transformation.

Nhat-0: Population size estimate under the assumption of independence
        among sources; see Eq. (9) of Chao et al. (2001), or Eq. (12)
        of Chao (2015) for an explicit formula for three-list data.

Nhat-1: One-step population size estimate for cases with low sample
        coverage; see Eq. (17) of Chao et al. (2001), or Eq. (14)
        of Chao (2015) for an explicit formula for three-list data.

Nhat: Population size estimate for cases with sufficiently high
      sample coverage; see Eq. (16) of Chao et al. (2001), or Eq. (13)
      of Chao (2015) for an explicit formula for three-list data.

u1, u2, ...: Estimated mean ascertainment probabilities depending
             on the population size estimate.

r12, r13, ...: Estimated coefficients of covariation (CCV)
              depending on the population size estimate.
              For three-list data, the third-order
              coefficient r123 is also provided.

GUIDELINE FOR ESTIMATOR SELECTION:

As a rough guideline, sample coverage is considered sufficiently
high when the estimated sample coverage (C^ in the output)
is at least 55\% and the estimated bootstrap standard error of
Nhat is less than one-third of the population size estimate.
Otherwise, Nhat-1 is recommended.
}
}

\references{
Chao, A. (1987). Estimating the population size for
capture-recapture data with unequal catchability.
\emph{Biometrics}, 43: 783--791.

Chao, A. (2015). Capture-recapture for human populations.
\emph{Wiley StatsRef: Statistics Reference Online}.
W. Piegorsch, Ed. (John Wiley & Sons), 1--16.
<\doi{10.1002/9781118445112.stat04855.pub2}>.

Chao, A., Tsay, P. K., Lin, S. H., Shau, W. Y., and Chao, D. Y.
(2001). The applications of capture-recapture models to
epidemiological data. \emph{Statistics in Medicine},
20, 3123--3157. <\doi{10.1002/sim.996}>.

Seber, G. A. F. (1982).
\emph{The Estimation of Animal Abundance} (2nd ed.).
Griffin, London.
}

\examples{
# Three-list data
data(Data_HAV)
estN(Data_HAV)

# Four-list data
data(Data_diabetes)
estN(Data_diabetes)

# Five-list data
data(Data_congenital_anomaly)
estN(Data_congenital_anomaly)

# Without pairwise population size estimates
estN(Data_HAV, pair = FALSE)

}
