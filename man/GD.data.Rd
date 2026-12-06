\name{GD.data}
\alias{GD.data}
\title{Transfer Learning using Gradient Descent with Early Stopping}
\description{
    Performs Gradient Descent with Early Stopping that takes X, y as inputs.
}
\usage{
GD.data(X,y,b=NULL,learningRate=1/50,nIter=100, returnPath=FALSE, verbose=TRUE, 
        centerX=TRUE,scaleX=FALSE,
        pctChangeRSS=0.02,earlyStop=FALSE)
}
\arguments{
    \item{X}{A matrix, genotype, with X an incidence matrix of dimension n times p.}
    \item{y}{A numeric vector of length p, phenotype.}
    \item{b}{A numeric vector of length p, with names being variant IDs. Alternatively, \code{b} can be a (p x 1) matrix or data.frame, with row names being variant IDs. Prior estimates. Default Null priors (0).}
    \item{learningRate}{(integer) Step size of the algorithm.}
    \item{nIter}{(integer) Number of iterations that the algorithm will run.}
    \item{returnPath}{(logical) if TRUE the iteration history is printed, default FASLE.}
    \item{verbose}{(logical) if TRUE the algorithm history is printed, default TRUE.}
    \item{centerX}{(logical) Whether centers the columns of X, default TRUE.}
    \item{scaleX}{(logical) Whether scales the columns of X, default FALSE.}
    \item{pctChangeRSS}{(real), defaut 0.02.}
    \item{earlyStop}{(logical), default FALSE.}
}
\value{
    If returnPath==TRUE, a (p x nIter) matrix includes the estimated effects for each predictor (rows) for each iteration.

    If returnPath==FALSE, a numeric vector of length p includes the final estimated effects for each predictor.
}
