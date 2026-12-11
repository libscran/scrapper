\name{scrapper News}
\title{scrapper News}
\encoding{UTF-8}

\section{Version 1.10.0}{\itemize{
\item \code{aggregateAcrossGenes()} now returns a matrix instead of a list of vectors.
Each row now contains the aggregated values for a gene set.
}}

\section{Version 1.8.0}{\itemize{
\item Respect default options from the underlying C++ libraries in most functions.
Specifically, almost all R defaults are now set to \code{NULL}, and we only replace the defaults in the C++ library if a non-\code{NULL} argument is passed in R.
This eliminates the need for manual synchronization between R and C++ when updating libraries with new defaults.
We also add \code{*Defaults()} utility functions to report the C++ defaults for user inspection.
This has some additional specific consequences for individual functions:
\itemize{
\item Updated default \code{max.bias=} in \code{choosePseudoCount()} to reduce log-transformation bias. 
\item Updated default \code{extra.work=} in \code{runPca()} and \code{scoreGeneSet()} for better performance.
\item Updated default \code{compute.median=} in \code{aggregateAcrossCells()} to avoid unnecessary work.
\item Updated default \code{use.min.width=} in \code{fitVarianceTrend()} and \code{modelGeneVariances()} to improve trend fits for typical scRNA-seq datasets.
}
\item Deprecated the \code{num.neighbors=} argument in \code{runTsne()}.
Now, the number of neighbors is fully determined by \code{perplexity=}.
For precomputed KNN results, an error is thrown if there are any mismatches between the number of supplied neighbors and \code{tsnePerplexityToNeighbors(perplexity)}.
\item Optionally add column names to the dimensions for \code{runTsne.se()}, \code{runPca.se()} and \code{runUmap.se()}.
This is occasionally helpful for downstream plotting frameworks.
\item Added \code{fit.trend=} option to skip trend fitting in \code{modelGeneVariances()}.
\item Check for IRLBA convergence in \code{scoreGeneSet()} and raise a warning if the algorithm did not converge.
\item Bugfix to preserve assay names so that they match up to character \code{subsets=} in various \code{compute*QcMetrics()} functions.
\item Added \code{subsampleByPartition()} to subsample cells within each partition.
\item Improved support for experiments with spike-in transcripts:
\itemize{
\item Added \code{centerSpikeInFactors()} for convenient centering of size factors for endogenous genes and spike-in transcripts.
\item Added \code{normalizeRnaCountsWithSpikeIns.se()} for convenient normalization in the presence of spike-in transcripts.
\item Added \code{chooseRnaHvgsWithSpikeIns.se()} for convenient variance modelling against a spike-in trend.
}
\item Renamed \code{components.from.residuals=} to \code{center.scores.by.block=} in \code{runPca()}, for consistency with the C++ code.
\item Prevent an R session crash when an \code{NA} is supplied to \code{block=} and \code{group=} in functions like \code{suggestRnaQcThresholds()} and \code{scoreMarkers()}.
Now, an error is thrown if a \code{NA} value is detected.
\item Consistently overwrite existing columns when saving results in the \code{colData} or \code{rowData} of a SummarizedExperiment.
This affects \code{chooseRnaHvgs.se()}, \code{quickAdtQc.se()}, \code{quickCrisprQc.se()} and \code{quickRnaQc.se()},
where the results would be appended onto the existing DataFrame and introduce columns with duplicate names.
\item Removed the defunct \code{analyze()} and \code{convertAnalyzeResults()} functions.
\item Various improvments to \code{aggregateAcrossCells.se()}:
\itemize{
\item Added an \code{include.factors=} option to omit storage of the factor combinations in 
\item Propagate the \code{rowRanges()} of the input SummarizedExperiment to the output object.
}
\item Updated the work-sharing scheme for certain parallelized operations on matrices to improve efficiency.
This introduces some very small changes in floating-point results when a different number of threads is used, due to differences in round-off error.
Affected functions include \code{modelGeneVariances()}, \code{runPca()}, \code{scoreMarkers()}, \code{scoreGeneSet()}, \code{aggregateAcrossCells()},
\code{aggregateAcrossGenes()}, and all of the \code{compute*QcMetrics()} variants.
\item Respect the number and ordering of pre-existing factors that are passed to functions accepting categorical variables in \code{group=}, \code{block=}, etc.
This will not change any calculations but may result in some reordering of the output for functions that return a result per factor level. 
\item Added a \code{filter.cells=} option to \code{quickRnaQc.se()}, \code{quickAdtQc.se()} and \code{quickCrisprQc.se()}.
If set to \code{TRUE}, these functions will subset the output SummarizedExperiment to only retain high-quality cells.
\item More convenient specification of custom \code{thresholds=} in \code{quickRnaQc.se()}, \code{quickAdtQc.se()} and \code{quickCrisprQc.se()}.
Users can now supply partial thresholds for some metrics and the thresholds for the remaining metrics will be filled in by the appropriate suggestions.
Users can also supply a single threshold value for each metrics in a blocked analysis, which will then be used for all blocks.
\item \code{suggestRnaQcThresholds()} and \code{suggestAdtQcThreshods()} now return a list of thresholds in \code{subsets} when \code{block=NULL}.
This is more consistent with the data structure that is returned when \code{block=} is supplied.
\item Include an \code{unfiltered} object in the output of \code{analyze.se()}, to report the full distribution of QC metrics prior to any filtering.
This is not reported if \code{filter.cells=FALSE}, in which case it would be redundant with the information in \code{x}.
}}

\section{Version 1.6.0}{\itemize{
\item Multiple changes to \code{clusterGraph()}:
\itemize{
\item Updates to use the latest version of the \pkg{igraph} library.
\item \code{method="leiden"} now supports the ER objective function in \code{leiden.objective=}.
\item Non-zero status are now directly reported as errors, \code{status} is removed from the output.
}
\item Multiple additions to \code{scoreMarkers()}:
\itemize{
\item Support use of quantiles to average statistics across blocks, via the new \code{block.average.policy=} and \code{block.quantile=} arguments.
\item Allow calculation of arbitrary quantiles as a summary statistic for the effect sizes of each group, via the new \code{compute.summary.quantiles=} argument.
\item Output now contains the number of rows, row names and group IDs for easier interpretation by downstream functions.
\item Added \code{top.index.only=} argument to report only the indices of the top genes when \code{all.pairwise=} is an integer.
}
\item Added arguments to \code{summarizeEffects()} to disable calculation of certain summary statistics, e.g., by setting \code{compute.summary.median=FALSE}.
Also support calculation of arbitrary quantiles as described for \code{scoreMarkers()}.
\item \code{suggest*QcThresholds()} functions now return a \code{block.ids} field that preserves the type of \code{block=}.
This enables easier matching in the corresponding \code{filter*QcMetrics()} function.
\item Multiple changes to \code{modelGeneVariances()}:
\itemize{
\item Allow the use of quantiles to average statistics across blocks via the new \code{block.average.policy=} and \code{block.quantile=} arguments.
\item Return a \code{block.ids} field that preserves the type of \code{block=} for easier matching.
}
\item Multiple changes to \code{runPca()}:
\itemize{
\item Added a \code{subset=} argument that performs a PCA on a subset of features but still reports the full rotation matrix for all features. 
\item Return a \code{block.ids} field that preserves the type of \code{block=} for easier matching.
}
\item \code{clusterKmeans()} now emits a warning upon convergence failure.
This can be disabled by setting \code{warn=FALSE}.
\item Simplified the automatic naming performed by \code{combineFactors()} when \code{factors} is unnamed.
\item Added SummarizedExperiment-compatible wrappers for all functions.
These can be identified by their \code{*.se} suffix, e.g., \code{aggregateAcrossCells.se()}.
Some functions execute multiple steps for convenience, e.g., \code{quickRnaQc.se()} runs all of the RNA-related QC functions.
\item Added \code{analyze.se()} to replace the \code{analyze()} function.
The former is more convenient it stores most outputs in a SingleCellExperiment and formats the marker tables correctly.
The latter is now deprecated.
\item \code{compute*QcMetrics()} functions now return a DataFrame for more convenient inspection and manipulation.
\item All functions that previously returned a base data.frame will now return a DataFrame from \pkg{S4Vectors}.
This is a little prettier and we already load \pkg{S4Vectors} anyway.
\item Removed checks on \code{num.neighbors=} when pre-computed neighbor search results are supplied in \code{runUmap()}, \code{buildSnnGraph()} and \code{subsampleByNeighbors()}.
Any differences between \code{num.neighbors=} and the number of neighbors in the pre-computed results are now ignored.
\item Implemented the LogNormalizedMatrix class for delayed log-transformation.
Modified \code{normalizeCounts()} to return instances of this class when \code{log=TRUE} and \code{delayed=TRUE}.
This allows downstream C++ code to use a more efficient normalization wrapper via \code{initializeCpp()}.
Note that there are some very minor differences in the log-normalized values when computed in R via \code{extract_array()} and those in C++ via \pkg{tatami} extraction.
\item Added the \code{countGroupsByBlock()} function to count the number of cells within each combination of group and block.
This is primarily intended for diagnosing batch effects.
\item Added options to control which statistics are computed in \code{aggregateAcrossCells()}.
Also added bindings to compute the per-group medians via the \code{compute.median=} option.
}}

\section{Version 1.4.0}{\itemize{
\item Multiple changes to \code{scoreMarkers()}:
\itemize{
\item Setting \code{all.pairwise=} to an integer will now return the top markers by effect size for each pairwise comparison.
This is more efficient than creating the 3D array of effects and then ranking the genes in each comparison.
\item The min-rank summary is now limited to the top \code{min.rank.limit=} genes, for efficiency.
All other genes will have their reported min-rank set to a maximum placeholder.
\item Added \code{compute.group.mean=} and \code{compute.group.detected=} options to disable reporting of the group-wise means.
}

\item Multiple changes to \code{testEnrichment()}:
\itemize{
\item Setting \code{universe=NULL} will automatically define the universe as the union of all genes.
\item Return value is now a data frame with the number of overlapping genes and the size of each gene set.
}

\item Updated \code{correctMnn()} to the new algorithm used by the \pkg{mnncorrect} C++ library.
This aims to improve correction accuracy and reduce sensitivity to the choice of reference.

\item Bugfix to \code{runAllNeighborSteps()} to return an empty list when no step is requested.

\item Set \code{bound=0} by default in \code{chooseHighlyVariableGenes()}, for more convenient use with residuals.

\item Modified \code{scoreGeneSet()} to return \code{weights} as a data frame containing the row indices of the genes in the set.

\item Support character and logical vectors in \code{sets=} for \code{aggregateAcrossGenes()}.

\item Automatically remove empty clusters from the output of \code{clusterKmeans()}.

\item Supported blocking and related arguments for weighted averages of distances in \code{scaleByNeighbors()}.
}}

\section{Version 1.2.0}{\itemize{
\item Added the \code{aggregateAcrossGenes()} function, to compute an aggregate expression value for gene sets.

\item Added \code{compute.cohens.d=}, \code{compute.delta.mean=} and \code{compute.delta.detected=} options to \code{scoreMarkers()}.

\item Support \code{top=Inf} in \code{chooseHighlyVariableGenes()}.
Also added the \code{bound=} argument to set a hard upper/lower bound.

\item Bugfix for correct filtering with \code{block=} in the various \code{filter*QcMetrics()} functions when not all blocking levels are present.

\item Bugfix to \code{clusterKmeans()} to respect the user-supplied \code{seed=} in relevant initialization methods.

\item Added a \code{return.graph=} option to return the SNN graph from \code{runAllNeighborSteps()}.

\item Added a \code{testEnrichment()} function for quick and dirty gene set enrichment testing.

\item Modified \code{runPca()} so that it caps \code{number=} to the maximum number of available PCs.

\item Added an \code{analyze()} function that provides a one-click approach for analyzing single-cell data.

\item Added a \code{reportGroupMarkerStatistics()} function to combine all marker statistics for a single group into one data frame.

\item Switch \code{clusterGraph()} to use C++ wrappers around the igraph community detection algorithms via \pkg{Rigraphlib}.
This replaces the dependency on the igraph R package.

\item Added a \code{delayed=} option to avoid wrapping the matrix in a \code{DelayedArray} in \code{normalizeCounts()}.
}}
