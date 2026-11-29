\name{GD}
\alias{GD}
\title{Transfer Learning using Gradient Descent with Early Stopping}
\description{
    Performs Gradient Descent with Early Stopping that takes X, y or XX,Xy as inputs.
}
\usage{
GD(X=NULL,y=NULL, XX=NULL, Xy=NULL,...)
}
\arguments{
    \item{X}{A matrix, genotype, with X an incidence matrix of dimension n times p.}
    \item{y}{A numeric vector of length p, phenotype.}
    \item{XX}{A (p x p) matrix, with row and column names being variant IDs. XX=crossprod(X), with X an genotype matrix of dimension n times p.}
    \item{Xy}{A numeric vector of length p, with names being variant IDs. Xy=crossprod(X,y).}
    \item{...}{further arguments to pass to either GD.data or GD.SS functions.}    
}
\value{
    See the documentation of the functions GD.data or GD.SS for details.
}
