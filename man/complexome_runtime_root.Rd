\name{complexome_runtime_root}
\alias{complexome_runtime_root}
\title{Locate the private scientific pipeline runtime}
\usage{
complexome_runtime_root(root = NULL, must_work = TRUE)
}
\arguments{
\item{root}{Optional explicit runtime repository root.}
\item{must_work}{Fail when no compatible runtime can be found.}
}
\value{A normalized runtime root, or \code{NULL}.}
\description{
Locates a runtime containing \code{main/run_standardized_pipeline.R}.
}

