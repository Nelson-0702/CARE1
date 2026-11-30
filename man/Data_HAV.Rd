\name{Data_HAV}
\alias{Data_HAV}
\docType{data}
\title{A three-list dataset}
\description{
A three-list capture-recapture dataset on hepatitis A virus (HAV) cases. The data were originally analyzed by Chao et al. (2001).
The dataset consists of three incomplete lists of HAV cases at a college in Taiwan. The three sources of ascertainment were:

\enumerate{
  \item P-list: Records based on serum tests conducted by the Institute 
  of Preventive Medicine, Department of Health of Taiwan (135 cases).
  \item Q-list: Local hospital records reported by the National 
  Quarantine Service (122 cases).
  \item E-list: Records collected by epidemiologists (126 cases).
}

Across the three lists, a total of 271 distinct cases were identified.
}
\usage{
data(Data_HAV)
}
\format{
A vector of length 7 containing the numbers of cases in the 7 presence/absence ascertainment categories required by CARE1.
}

\references{
Chao, A., Tsay, P. K., Lin, S. H., Shau, W. Y., and Chao, D. Y. (2001). The applications of capture-recapture models to epidemiological data. \emph{Statistics in Medicine}, 20: 3123-3157.
<\doi{10.1002/sim.996}>}
\examples{
data(Data_HAV)
estN(Data_HAV)
}
\keyword{datasets}