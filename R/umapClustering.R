#' Prepare data for dimension reduction
#' @export
#' @usage prepareDimRedData(longDf = NULL, taxonRank = NULL, type = "taxa",
#'     taxDB = NULL, filterVar = "both", cutoff = 0, groupLabelsBy = "taxa")
#' @param longDf input phyloprofile file in long format
#' @param taxonRank taxonomy rank for labels (e.g. "phylum")
#' @param type type of clustering, either "taxa" (default) or "genes"
#' @param taxDB path to taxonomy database
#' @param filterVar choose variable (either "var1", "var2" or "both") to filter
#' the data. Default: "both"
#' @param cutoff cutoff to filter data values. Default: 0
#' @param groupLabelsBy group labels by the number of "taxa" (default) or
#' "genes"
#' @return A dataframe in wide format
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' prepareDimRedData(longDf, "phylum")

prepareDimRedData <- function(
    longDf = NULL, taxonRank = NULL, type = "taxa", taxDB = NULL,
    filterVar = "both", cutoff = 0, groupLabelsBy = "taxa"
) {
    if (is.null(longDf)) stop("Input data cannot be NULL")
    if (is.null(taxonRank)) stop("Taxon rank must be specified!")
    FAS_F <- FAS_B <- geneID <- ncbiID <- abbrName <- fullName <- NULL
    var1 <- var2 <- Freq <- Label <- NULL
    if (type == "genes") groupLabelsBy <- "genes"
    # Handle column renaming and filtering based on input dimensions
    colNames <- c("geneID", "ncbiID", "orthoID", "var1", "var2", "geneName")
    colNames <- colNames[seq_len(ncol(longDf))]
    colnames(longDf) <- colNames
    # Add default values for missing columns
    if (!"var1" %in% colnames(longDf)) longDf$var1 <- 1
    # Apply filters based on cutoff values
    filterFlag <- ifelse("var1" %in% colnames(longDf), 1, 0)
    if (filterFlag) {
        longDf <- longDf %>%
            filter(
                (filterVar == "both" & var1 >= cutoff & var2 >= cutoff) |
                    (filterVar == "var1" & var1 >= cutoff) |
                    (filterVar == "var2" & var2 >= cutoff)
            )
    }
    # calculate mean of var1 and var2 (if var2 available)
    if (all(c("var1", "var2") %in% colnames(longDf)))
        longDfSub <- longDf %>% mutate(var1 = (var1 + var2) / 2)
    longDfSub <- longDfSub %>% select(geneID, ncbiID, var1)

    # get taxon names for input taxa based on a selected supertaxon rank
    taxMatrix <- getTaxonomyMatrix(taxDB)
    nameList <- getNameList(taxDB)
    superTaxonDf <- taxMatrix %>%
        filter(abbrName %in% longDfSub$ncbiID) %>%
        select(abbrName, one_of(taxonRank))
    colnames(superTaxonDf) <- c("ncbiID", "superID")
    superTaxonDf <- dplyr::left_join(
        superTaxonDf, nameList, by = c("superID" = "ncbiID")
    )
    # transform to wide format, add taxon names and ortholog count
    # if co-orthologs present, get max value (e.g. FAS) as the representative
    if (type == "taxa") {
        wideDf <- data.table::dcast(
            setDT(longDfSub), ncbiID ~ geneID, value.var = c("var1"),
            fun.aggregate = max, fill = -1
        )
        wideDf <- dplyr::left_join(
            wideDf, superTaxonDf %>% select(ncbiID, Label = fullName),
            by = "ncbiID"
        )
        # add count (how many seed genes each taxon has, excluding co-orthologs)
        seedWithTax <- longDfSub %>% select(geneID, ncbiID)
        seedWithTax <- seedWithTax[!duplicated(seedWithTax),]
        countDf <- data.frame(table(seedWithTax$ncbiID))
        colnames(countDf) <- c("ncbiID", "Freq")
        wideDf <- dplyr::left_join(
            wideDf, countDf, by = c("ncbiID")
        )
    } else {
        wideDf <- data.table::dcast(
            setDT(longDfSub), geneID ~ ncbiID, value.var = c("var1"),
            fun.aggregate = max, fill = -1
        )
        wideDf$Label <- wideDf$geneID
        # add count (how many taxa has orthologs for each seed gene)
        seedWithTax <- longDfSub %>% select(geneID, ncbiID)
        seedWithTax <- seedWithTax[!duplicated(seedWithTax),]
        countDf <- data.frame(table(seedWithTax$geneID))
        colnames(countDf) <- c("geneID", "Freq")
        wideDf <- dplyr::left_join(
            wideDf, countDf, by = c("geneID")
        )
    }
    # calculate genes / taxa frequency for each label
    if (groupLabelsBy == "genes") {
        countFreqDf <- data.frame(
            wideDf %>% group_by(Label) %>% summarise(n = max(Freq))
        )
    } else {
        countFreqDf <- data.frame(wideDf %>% count(Label))
    }
    wideDf <- left_join(wideDf, countFreqDf, by = "Label")
    wideDf$n <- as.numeric(wideDf$n)
    wideDf$Label <- as.character(wideDf$Label)
    return(data.frame(wideDf, check.names = FALSE))
}

#' Perform dimension reduction 2D
#' @export
#' @usage dimReduction(data4dimRed = NULL, by = "taxa", type = "binary",
#'     randomSeed = 123, reductionTechnique = "umap", dimension = "2d",
#'     tsneIter = 1000, uniqueProfiles = TRUE)
#' @param data4dimRed data for dimension reduction (from prepareDimRedData)
#' @param by cluster data by "taxa" (default) or "genes"
#' @param type type of data, either "binary" (default) or "non-binary"
#' @param randomSeed random seed. Default: 123
#' @param reductionTechnique dimensionality reduction technique, either "umap"
#' (default) or "tsne"
#' @param dimension either "2d" (default) or "3d" (2 or 3 also accepted)
#' @param tsneIter number of iterations for t-SNE. Default: 1000
#' @param uniqueProfiles UMAP only: run UMAP on the unique profiles (identical
#' rows only once) and give identical rows the same position plus a small
#' jitter. Much faster if many taxa/genes share the same profile. Default: TRUE
#' @import umap tsne
#' @return A table contains coordinates of the 2D dimension reduction
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' dimReduction(data4dimRed)

dimReduction <- function(
    data4dimRed = NULL, by = "taxa", type = "binary", randomSeed = 123,
    reductionTechnique = "umap", dimension = "2d", tsneIter = 1000,
    uniqueProfiles = TRUE
) {
    if (is.null(data4dimRed)) stop("Input data cannot be NULL!")
    # Determine subset columns based on `by`
    subsetCols <- if (by == "taxa") {
        setdiff(colnames(data4dimRed), c("ncbiID", "Label", "Freq", "n"))
    } else {
        setdiff(colnames(data4dimRed), c("geneID", "Label", "Freq", "n"))
    }
    subsetDt <- data4dimRed[, subsetCols, drop = FALSE]
    # Convert to binary if required
    if (type == "binary") {
        subsetDt <- ifelse(subsetDt >= 0, 1, 0)
    }
    # Define the dimensionality
    dim <- ifelse(tolower(as.character(dimension)) %in% c("3d", "3"), 3, 2)
    # Perform dimensionality reduction
    outDf <- switch(
        reductionTechnique,
        umap = {
            if (isTRUE(uniqueProfiles)) {
                performUmapUnique(subsetDt, randomSeed, dim)
            } else performUmap(subsetDt, randomSeed, dim)
        },
        tsne = {
            tsne::tsne(subsetDt, initial_dims=dim, k=dim, max_iter = tsneIter)
        },
        pca = {performPCA(subsetDt)},
        stop("Unsupported reduction technique: ", reductionTechnique)
    )
    return(outDf)
}

#' Run UMAP on unique profiles only
#' @description Identical rows (profiles) get identical UMAP input, so UMAP is
#' run only once per unique profile and the coordinates are mapped back to all
#' rows. To keep the dots of identical profiles visible, they are spread in a
#' small fixed (non-random) spiral around their common position (radius = 2 x
#' jitter of the coordinate range; a disc in 2D, a ball in 3D).
#' If there are no duplicated rows, or fewer than 4 unique profiles, the normal
#' UMAP on all rows is used.
#' @param umapDt data matrix for UMAP
#' @param randomSeed random seed. Default: 123
#' @param dim dimension, either 2 for 2D (default) or 3 for 3D
#' @param jitter size of the spread as a fraction of the coordinate range
#' (similar to a jitter SD). Default: 0.002
#' @return A matrix contains UMAP coordinates for all rows of umapDt
#' @author Vinh Tran tran@bio.uni-frankfurt.de

performUmapUnique <- function(
    umapDt, randomSeed = 123, dim = 2, jitter = 0.002
) {
    umapDt <- as.matrix(umapDt)
    profileKey <- do.call(paste, c(as.data.frame(umapDt), sep = "|"))
    firstRow <- which(!duplicated(profileKey))
    if (length(firstRow) == nrow(umapDt) || length(firstRow) < 4)
        return(performUmap(umapDt, randomSeed, dim))
    uniqueLayout <- performUmap(
        umapDt[firstRow, , drop = FALSE], randomSeed, dim
    )
    rowIdx <- match(profileKey, profileKey[firstRow])
    layout <- uniqueLayout[rowIdx, , drop = FALSE]
    # spread rows that share their profile with other rows
    if (jitter > 0 && anyDuplicated(rowIdx)) {
        axisRange <- apply(uniqueLayout, 2, function(v) diff(range(v)))
        layout <- layout + spreadIdenticalRows(
            rowIdx, ncol(layout), jitter * 2 * axisRange
        )
    }
    rownames(layout) <- rownames(umapDt)
    return(layout)
}

#' Deterministic offsets to spread rows with identical coordinates
#' @description The k-th of m rows in a group gets an offset on a golden-angle
#' (Vogel) spiral filling a disc (2D) or a Fibonacci spiral filling a ball
#' (3D). Groups of size 1 get no offset. No random numbers are used.
#' @param groupIdx group index of each row (rows with the same index share
#' their coordinates)
#' @param dim number of dimensions (2 or 3)
#' @param radius radius of the disc/ball for each dimension
#' @return A matrix of offsets (one row per input row, dim columns)
#' @author Vinh Tran tran@bio.uni-frankfurt.de

spreadIdenticalRows <- function(groupIdx, dim = 2, radius = rep(1, dim)) {
    groupSize <- as.vector(table(groupIdx)[as.character(groupIdx)])
    k <- stats::ave(seq_along(groupIdx), groupIdx, FUN = seq_along)
    frac <- (k - 0.5) / groupSize
    angle <- k * pi * (3 - sqrt(5))
    if (dim == 3) {
        z <- 1 - 2 * frac
        r <- sqrt(pmax(0, 1 - z^2))
        offset <- cbind(r * cos(angle), r * sin(angle), z) * frac^(1 / 3)
    } else {
        offset <- cbind(cos(angle), sin(angle)) * sqrt(frac)
        if (dim > 2) offset <- cbind(offset, matrix(0, length(k), dim - 2))
    }
    offset <- offset[, seq_len(dim), drop = FALSE]
    offset[groupSize == 1, ] <- 0
    return(sweep(offset, 2, radius[seq_len(dim)], "*"))
}

#' Helper function to handle UMAP logic
#' @param umapDt data matrix for UMAP
#' @param randomSeed random seed. Default: 123
#' @param dim dimension, either 2 for 2D (default) or 3 for 3D
#' @import umap
#' @return A table contains coordinates UMAP reduction
#' @author Vinh Tran tran@bio.uni-frankfurt.de

performUmap <- function(umapDt, randomSeed = 123, dim = 2) {
    # Attempt UMAP reduction with fallback for sample size issues
    tryCatch({
        suppressWarnings(
            umap::umap(
                umapDt, random_state = randomSeed, preserve.seed = TRUE,
                n_components = dim
            )$layout
        )
    }, error = function(cond) {
        message("UMAP failed: ", conditionMessage(cond))
        fallbackUmap(umapDt, randomSeed, dim)
    }, warning = function(cond) {
        message(conditionMessage(cond))
        fallbackUmap(umapDt, randomSeed, dim)
    })
}

#' Fallback for UMAP in case of insufficient samples
#' @param umapDt data matrix for UMAP
#' @param randomSeed random seed. Default: 123
#' @param dim dimension, either 2 for 2D (default) or 3 for 3D
#' @import umap
#' @return A table contains coordinates UMAP reduction
#' @author Vinh Tran tran@bio.uni-frankfurt.de

fallbackUmap <- function(umapDt, randomSeed, dim) {
    warning("PROBLEM: Too few samples for UMAP! Adjusting n_neighbors.")
    umap::umap(
        umapDt, random_state = randomSeed, preserve.seed = TRUE,
        n_neighbors = max(1, nrow(umapDt) - 1), n_components = dim
    )$layout
}


#' Helper function to perform PCA
#' @param pcaDt data matrix for PCA
#' @return A table contains coordinates of the first 3 PCs
#' @author Vinh Tran tran@bio.uni-frankfurt.de

performPCA <- function(pcaDt) {
    if (!is.data.frame(pcaDt)) as.data.frame(pcaDt)
    # Perform PCA
    prin_comp <- stats::prcomp(pcaDt)
    
    # Extract the importance (proportion of variance explained by each PC)
    importancePCs <- as.data.frame(prin_comp$sdev^2) / sum(prin_comp$sdev^2)
    colnames(importancePCs) <- "Proportion of Variance"
    # Print the Proportion of Variance for the first 3 PCs
    importancePCs <- importancePCs[seq_len(3), , drop = FALSE]
    # Check if the first 3 PCs explain at least 80% of the variance
    sumVariance <- sum(importancePCs$`Proportion of Variance`)
    if (sumVariance < 0.8) {
        msg <- paste0(
            "The first 3 PCs can only explain ", round(sumVariance*100),
            "% of the data variance (<80%)!"
        )
        warning(msg)
    }
    
    # Extract the principal components scores
    components <- as.data.frame(prin_comp$x)
    # Return only the first 3 principal components
    return(components[, seq_len(3), drop = FALSE])
}


#' Reduce the number of labels for DIM reduction plot based on the
#' gene/taxon frequency
#' @export
#' @usage groupLabelDimRedData(data4dimRed = NULL, freqCutoff = c(0,200))
#' @param data4dimRed data for dimension reduction (from prepareDimRedData)
#' @param freqCutoff gene/taxon frequency cutoff range. Any labels that are
#' outside of this range will be assigned as [Other]
#' @return A dataframe similar to input data4dimRed, but with modified Label
#' column, where less frequent labels are grouped together as "Other"
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' groupLabelDimRedData(data4dimRed, freqCutoff = c(3,5))

groupLabelDimRedData <- function(data4dimRed = NULL, freqCutoff = c(0,200)) {
    if (is.null(data4dimRed) || length(data4dimRed) == 0)
        stop("Input data cannot be NULL or EMPTY!")
    data4dimRed$Label[
        data4dimRed$n < freqCutoff[1] | data4dimRed$n > freqCutoff[2]
    ] <- "[Other]"
    return(data4dimRed)
}

#' Generate data for dimension reduction plot
#' @export
#' @usage createDimRedPlotData(dimRedCoord = NULL, data4dimRed = NULL,
#'     freqCutoff = c(0,200), excludeTaxa = "None", currentNCBIinfo = NULL)
#' @param dimRedCoord data contains DIM reduction coordinates (from
#' dimReduction)
#' @param data4dimRed data for dimension reduction (from prepareDimRedData())
#' @param freqCutoff gene/taxon frequency cutoff range. Any labels that are
#' outside of this range will be assigned as [Other]
#' @param excludeTaxa hide taxa from plot. Default: "None"
#' @param currentNCBIinfo table/dataframe of the pre-processed NCBI taxonomy
#' data (/PhyloProfile/data/preProcessedTaxonomy.txt)
#' @importFrom utils tail
#' @return A plot as ggplot object
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}, \code{\link{dimReduction}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' dimRedCoord <- dimReduction(data4dimRed)
#' createDimRedPlotData(dimRedCoord, data4dimRed)

createDimRedPlotData <- function(
    dimRedCoord = NULL, data4dimRed = NULL, freqCutoff = c(0, 200),
    excludeTaxa = "None", currentNCBIinfo = NULL
) {
    if (is.null(dimRedCoord) || is.null(data4dimRed) ||
        length(dimRedCoord) == 0 || length(data4dimRed) == 0) {
        stop("Input data cannot be NULL or EMPTY!")
    }
    Label <- Freq <- NULL
    data4dimRed$X <- dimRedCoord[,1]
    data4dimRed$Y <- dimRedCoord[,2]
    if (ncol(dimRedCoord) == 3) data4dimRed$Z <- dimRedCoord[,3]
    # join less freq items into "other"
    data4dimRed <- groupLabelDimRedData(data4dimRed, freqCutoff)
    # exclude taxa
    if (length(excludeTaxa) > 0) {
        data4dimRed$X[data4dimRed$Label %in% excludeTaxa] <- NA
        data4dimRed$Y[data4dimRed$Label %in% excludeTaxa] <- NA
    }
    # convert tax IDs into names
    if ("ncbiID" %in% colnames(data4dimRed)) {
        if (is.null(currentNCBIinfo)) {
            dataPath <- system.file(
                "PhyloProfile", "data/",
                package = "PhyloProfile", mustWork = TRUE
            )
            nameFullFile <- paste0(dataPath, "/preProcessedTaxonomy.txt")
            if (file.exists(nameFullFile)) {
                currentNCBIinfo <-as.data.frame(data.table::fread(nameFullFile))
            }
        }
        if (!is.null(currentNCBIinfo)) {
            id2nameDf <- PhyloProfile::id2name(
                gsub("ncbi","",unique(data4dimRed$ncbiID)), currentNCBIinfo
            )
            id2nameDf$ncbiID <- paste0("ncbi", id2nameDf$ncbiID)
            data4dimRed <- merge(
                data4dimRed, id2nameDf, by = "ncbiID", all.x = TRUE
            )
        } else {
            data4dimRed$fullName <- "NA"
        }
    }
    return(data4dimRed)
}


#' Create dimension reduction plot
#' @export
#' @usage plotDimRed(plotDf = NULL, legendPos = "bottom",
#'     colorPalette = "Set2", transparent = 0, textSize = 12, font = "Arial",
#'     highlightTaxa = NULL, dotZoom = 0, autoDotZoom = TRUE, plotWidth = 900,
#'     plotHeight = 400, xlim = NULL, ylim = NULL)
#' @param plotDf data for dimension reduction 2D plot
#' @param legendPos position of legend. Default: "right"
#' @param colorPalette color palette. Default: "Set2"
#' @param transparent transparent level (from 0 to 1). Default: 0
#' @param textSize size of axis and legend text. Default: 12
#' @param font font of text. Default = Arial"
#' @param highlightTaxa list of taxa to be highlighted
#' @param dotZoom dot size zooming factor. Default: 0
#' @param autoDotZoom automatically enlarge the dots when they have room
#' around them (few dots, little overlap). The dots are never shrunk
#' automatically, and nothing is changed when dotZoom is negative.
#' Default: TRUE
#' @param plotWidth plot width in pixels, used to estimate the dot overlap.
#' Default: 900
#' @param plotHeight plot height in pixels, used to estimate the dot overlap.
#' Default: 400
#' @param xlim,ylim current zoom range of the x and y axis (e.g. from
#' coord_cartesian), used to estimate the dot overlap only for the visible
#' dots. Default: NULL (whole plot)
#' @return A plot as ggplot object
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}, \code{\link{dimReduction}},
#' \code{\link{createDimRedPlotData}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' dimRedCoord <- dimReduction(data4dimRed)
#' plotDf <- createDimRedPlotData(dimRedCoord, data4dimRed)
#' plotDimRed(plotDf, font = "sans")

plotDimRed <- function(
    plotDf = NULL, legendPos = "bottom", colorPalette = "Set2",
    transparent = 0, textSize = 12, font = "Arial", highlightTaxa = NULL,
    dotZoom = 0, autoDotZoom = TRUE, plotWidth = 900, plotHeight = 400,
    xlim = NULL, ylim = NULL
) {
    if (is.null(plotDf)) stop("Input data cannot be NULL!")
    X <- Y <- Label <- Freq <- NULL
    # add colors
    plotDf <- addDimRedTaxaColors(plotDf, colorPalette, highlightTaxa)
    if ("color" %in% colnames(plotDf)) {
        colorScheme <- structure(
            plotDf$color, .Names = plotDf$Label
        )
    } else {
        colorScheme <- structure(
            head(
                suppressWarnings(
                    RColorBrewer::brewer.pal(
                        nlevels(as.factor(plotDf$Label)), colorPalette
                    )
                ), levels(as.factor(plotDf$Label))
            ), .Names = levels(as.factor(plotDf$Label))
        )
    }
    # automatically enlarge dots if there is room (never shrink them)
    dotScale <- 1
    if (isTRUE(autoDotZoom) && !is.null(dotZoom) && dotZoom >= 0)
        dotScale <- estimateDimRedDotScale(
            plotDf, plotWidth, plotHeight, legendPos, is3D = FALSE,
            xlim = xlim, ylim = ylim
        )
    # generate plot
    plot <- ggplot(plotDf, aes(x = X, y = Y, color = Label)) +
        geom_point(aes(size = Freq), alpha = 1 - transparent) +
        geom_rug(alpha = 1) +
        theme_minimal() +
        labs(x = "", y = "")+
        scale_radius(
            range = c(1 * dotScale + dotZoom, 6 * dotScale + dotZoom),
            breaks = getDimRedSizeBreaks(plotDf, xlim, ylim)
        )
    # change legend title
    if ("ncbiID" %in% colnames(plotDf)) {
        plot <- plot + guides(
            color = guide_legend(override.aes = list(alpha = 1), ncol = 5),
            size = guide_legend(title = "Number of genes", ncol = 2)
        )
    } else
        plot <- plot + guides(
            color = guide_legend(override.aes = list(alpha = 1), ncol = 5),
            size = guide_legend(title = "Number of taxa", ncol = 1)
        )
    plot <- plot + theme(
            legend.position = legendPos,
            legend.text = element_text(size = textSize),
            legend.title = element_text(size = textSize),
            axis.text = element_text(size = textSize),
            axis.title = element_text(size = textSize),
        )
    plot <- plot + scale_color_manual(values = colorScheme)
    plot <- plot + theme(text = element_text(family = font))
    return(plot)
}


#' Create dimension reduction 3D plot
#' @export
#' @usage plotDimRed3D(plotDf = NULL, legendPos = "bottom",
#'     colorPalette = "Set2", transparent = 0,highlightTaxa = NULL,
#'     dotZoom = 0, autoDotZoom = TRUE, plotWidth = 900, plotHeight = 400)
#' @param plotDf data for dimension reduction 3D plot
#' @param legendPos position of legend. Default: "right"
#' @param colorPalette color palette. Default: "Set2"
#' @param transparent transparent level (from 0 to 1). Default: 0
#' @param highlightTaxa list of taxa to be highlighted
#' @param dotZoom dot size zooming factor. Default: 0
#' @param autoDotZoom automatically enlarge the dots when they have room
#' around them. Only used when dotZoom is 0 (default dot sizes), the dots are
#' never shrunk automatically. Default: TRUE
#' @param plotWidth plot width in pixels, used to estimate the dot overlap.
#' Default: 900
#' @param plotHeight plot height in pixels, used to estimate the dot overlap.
#' Default: 400
#' @return A plot as ggplot object
#' @rawNamespace import(plotly, except = c(last_plot, select))
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}, \code{\link{dimReduction}},
#' \code{\link{createDimRedPlotData}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' dimRedCoord3d <- dimReduction(data4dimRed, dimension = "3d")
#' plotDf <- createDimRedPlotData(dimRedCoord3d, data4dimRed)
#' plotDimRed3D(plotDf)

plotDimRed3D <- function(
    plotDf = NULL, legendPos = "bottom", colorPalette = "Set2",
    transparent = 0, highlightTaxa = NULL, dotZoom = 0, autoDotZoom = TRUE,
    plotWidth = 900, plotHeight = 400
) {
    if (is.null(plotDf)) stop("Input data cannot be NULL!")
    X <- Y <- Z <- Label <- Freq <- color <- NULL
    if (!("Z" %in% colnames(plotDf))) stop("PlotDf seems to be 2D plot!")
    # add colors
    plotDf <- addDimRedTaxaColors(plotDf, colorPalette, highlightTaxa)
    colorDf <- unique(plotDf %>% select(Label, color))
    # calculate min and max dot size
    minSize <- dotZoom
    maxSize <- (max(plotDf$Freq)*dotZoom/min(plotDf$Freq))
    # generate 3D scatter plot
    if ("ncbiID" %in% colnames(plotDf)) {
        plot <- plot_ly(
            plotDf, x = ~X, y = ~Y, z = ~Z,
            hovertemplate = ~paste0(
                "Taxon ID: ", gsub("ncbi","",ncbiID), "<br>Name: ", fullName,
                "<br>Label: ", Label, "<br>Freq: ", Freq
            )
        )
    } else {
        plot <- plot_ly(
            plotDf, x = ~X, y = ~Y, z = ~Z,
            hovertemplate = ~paste0(
                "Gene ID: ", geneID, "<br>Freq: ", Freq
            )
        )
    }

    # automatically enlarge dots if there is room (never shrink them)
    dotScale <- 1
    if (isTRUE(autoDotZoom) && dotZoom == 0)
        dotScale <- estimateDimRedDotScale(
            plotDf, plotWidth, plotHeight, legendPos, is3D = TRUE
        )
    if (dotZoom == 0 && dotScale == 1) {
        plot <- plot %>% add_markers(
            color = ~Label, colors = colorDf$color, size = ~Freq,
            alpha = 1 - transparent, span = I(0)
        )
    } else if (dotZoom == 0) {
        # marker sizes are areas, so scale them by the square of the factor
        plot <- plot %>% add_markers(
            color = ~Label, colors = colorDf$color, size = ~Freq,
            sizes = c(10, 100) * dotScale^2, alpha = 1 - transparent,
            span = I(0)
        )
    } else {
        plot <- plot %>% add_markers(
            color = ~Label, colors = colorDf$color, size = ~Freq,
            sizes = c(minSize, maxSize), alpha = 1 - transparent, span = I(0)
        )
    }
    if (legendPos == "none") plot <- plot %>% hide_legend()
    return(plot |> layout(dragmode = "lasso"))
}


#' Add colors for taxa in dimension reduction plot
#' @usage addDimRedTaxaColors(plotDf = NULL, colorPalette = "Set2",
#'     highlightTaxa = NULL)
#' @param plotDf data for dimension reduction plot
#' @param colorPalette color palette. Default: "Set2"
#' @param highlightTaxa list of taxa to be highlighted
#' @return A dataframe for dimension reduction plot with an additional column
#' for the assigned color to each taxon
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{prepareDimRedData}}, \code{\link{dimReduction}},
#' \code{\link{createDimRedPlotData}}
#' @examples
#' rawInput <- system.file(
#'     "extdata", "test.main.long", package = "PhyloProfile", mustWork = TRUE
#' )
#' longDf <- createLongMatrix(rawInput)
#' data4dimRed <- prepareDimRedData(longDf, "phylum")
#' dimRedCoord <- dimReduction(data4dimRed)
#' plotDf <- createDimRedPlotData(dimRedCoord, data4dimRed)
#' PhyloProfile:::addDimRedTaxaColors(plotDf, colorPalette = "Set2")

addDimRedTaxaColors <- function(
    plotDf = NULL, colorPalette = "Set2", highlightTaxa = NULL
) {
    if (is.null(plotDf)) stop("plotDf cannot be null!")
    allTaxa <- levels(as.factor(plotDf$Label))
    allColors <- getQualColForVector(allTaxa)
    if (checkColorPalette(allTaxa, colorPalette)) {
        allColors <-
            suppressWarnings(head(
                RColorBrewer::brewer.pal(length(allTaxa), colorPalette),
                length(allTaxa)
            ))
    }
    colorScheme <- data.frame(color = allColors, Label = allTaxa)
    if (!(is.null(highlightTaxa)))
        colorScheme$color[!(colorScheme$Label %in% highlightTaxa)] <- "#d4d6d9"
    plotDf <- merge(plotDf, colorScheme, by = "Label", all.x = TRUE)
    return(plotDf)
}


#' Estimate an automatic zoom factor for the dots of dimension reduction plot
#' @description Compute how much the dots can be enlarged, based on the
#' number of dots (how much of the plot area they cover) and on how much they
#' overlap. For each dot (or a subset of max. 1000 dots), the distance in
#' pixels to its nearest neighbor is compared with the size of both dots. The
#' factor is the largest one at which (1) at most maxOverlap more of the dots
#' touch their nearest neighbor than at the default size, and (2) the dots
#' cover at most maxCoverage of the plot area. Dots of taxa/genes with an
#' identical profile are treated as one pile. The dots are never shrunk.
#' @usage estimateDimRedDotScale(plotDf = NULL, plotWidth = 900,
#'     plotHeight = 400, legendPos = "bottom", is3D = FALSE,
#'     maxOverlap = 0.15, maxCoverage = 0.1, maxScale = 3, xlim = NULL,
#'     ylim = NULL)
#' @param plotDf data for dimension reduction plot
#' @param plotWidth plot width in pixels. Default: 900
#' @param plotHeight plot height in pixels. Default: 400
#' @param legendPos position of legend. Default: "bottom"
#' @param is3D TRUE for the 3D plotly plot, FALSE (default) for the 2D ggplot
#' @param maxOverlap max. additional fraction of the dots that are allowed to
#' touch their nearest neighbor after zooming. Default: 0.15
#' @param maxCoverage max. fraction of the plot area covered by the dots after
#' zooming. Default: 0.1
#' @param maxScale upper limit of the zoom factor. Default: 3
#' @param xlim,ylim visible range of the x and y axis when the 2D plot is
#' zoomed in. Only dots inside are used and the range is mapped to the plot
#' panel. Default: NULL (range of the data)
#' @return A zoom factor for the dot diameters (>= 1, rounded down to 0.1)
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{plotDimRed}}, \code{\link{plotDimRed3D}}
#' @examples
#' plotDf <- data.frame(
#'     X = c(1, 5, 9), Y = c(1, 5, 2), Freq = c(1, 3, 2), Label = "a"
#' )
#' PhyloProfile:::estimateDimRedDotScale(plotDf)

estimateDimRedDotScale <- function(
    plotDf = NULL, plotWidth = 900, plotHeight = 400, legendPos = "bottom",
    is3D = FALSE, maxOverlap = 0.15, maxCoverage = 0.1, maxScale = 3,
    xlim = NULL, ylim = NULL
) {
    if (is.null(plotDf) || nrow(plotDf) < 2) return(1)
    axes <- if (isTRUE(is3D)) c("X", "Y", "Z") else c("X", "Y")
    if (!all(c(axes, "Freq") %in% colnames(plotDf))) return(1)
    keep <- stats::complete.cases(plotDf[, c(axes, "Freq")])
    # zoomed 2D plot: only the dots in the visible range
    limits <- list(NULL, NULL)
    if (!isTRUE(is3D)) {
        for (i in 1:2) {
            lim <- list(xlim, ylim)[[i]]
            if (length(lim)==2 && all(is.finite(lim)) && diff(range(lim)) > 0) {
                lim <- sort(as.numeric(lim))
                v <- plotDf[[axes[i]]]
                keep <- keep & !is.na(v) & v >= lim[1] & v <= lim[2]
                limits[[i]] <- lim
            }
        }
    }
    if (sum(keep) < 2) return(1)
    coords <- as.matrix(plotDf[keep, axes])
    freq <- plotDf$Freq[keep]
    plotWidth <- suppressWarnings(as.numeric(plotWidth))
    plotHeight <- suppressWarnings(as.numeric(plotHeight))
    if (length(plotWidth) != 1 || is.na(plotWidth) || plotWidth <= 0)
        plotWidth <- 900
    if (length(plotHeight) != 1 || is.na(plotHeight) || plotHeight <= 0)
        plotHeight <- 400
    # dot sizes in [0,1] following the Freq values (linear, like the scales)
    relSize <- if (diff(range(freq)) > 0)
        (freq - min(freq)) / diff(range(freq)) else rep(0.5, length(freq))
    # convert coordinates and dot diameters into (approx.) pixels
    rescale01 <- function(v) {
        if (diff(range(v)) > 0) (v - min(v)) / diff(range(v)) else v * 0
    }
    for (i in seq_len(ncol(coords))) {
        if (i <= 2 && !is.null(limits[[i]])) {
            coords[, i] <- (coords[, i] - limits[[i]][1]) / diff(limits[[i]])
        } else coords[, i] <- rescale01(coords[, i])
    }
    if (isTRUE(is3D)) {
        # plotly cube takes ~60% of the shorter side, depth hides another ~40%
        coords <- coords * min(plotWidth, plotHeight) * 0.6 * 0.6
        panelArea <- (min(plotWidth, plotHeight) * 0.6 * 0.6)^2
        # default marker sizes 10-100 (area), diameter ~ sqrt(size)
        diameter <- sqrt(10 + 90 * relSize)
    } else {
        panelW <- plotWidth * 0.92
        panelH <- plotHeight * 0.9
        if (legendPos %in% c("bottom", "top")) panelH <- plotHeight * 0.6
        if (legendPos %in% c("left", "right")) panelW <- plotWidth * 0.7
        # ggplot expands the axes by 5% on each side
        coords[, 1] <- coords[, 1] * panelW / 1.1
        coords[, 2] <- coords[, 2] * panelH / 1.1
        panelArea <- panelW / 1.1 * panelH / 1.1
        # scale_radius range c(1,6); shape 19 diameter ~ 2.2 px per size unit
        diameter <- (1 + 5 * relSize) * 2.2
    }
    # taxa (or genes) with identical presence/absence profile lie on top of
    # each other and look like one dot: treat each such pile as one dot whose
    # size covers the whole pile
    profileCols <- setdiff(
        names(plotDf)[vapply(plotDf, is.numeric, logical(1))],
        c("X", "Y", "Z", "Freq", "n", "profileCount")
    )
    if (length(profileCols) > 0) {
        presence <- as.data.frame(plotDf[keep, profileCols, drop = FALSE] >= 0)
        pileKey <- do.call(paste, c(presence, sep = "|"))
        if (anyDuplicated(pileKey)) {
            pileIdx <- match(pileKey, unique(pileKey))
            center <- apply(coords, 2, function(v) tapply(v, pileIdx, mean))
            center <- matrix(center, ncol = ncol(coords))
            spread <- sqrt(rowSums((coords - center[pileIdx, , drop=FALSE])^2))
            diameter <- as.numeric(tapply(
                diameter + 2 * spread, pileIdx, max
            ))
            coords <- center
            if (nrow(coords) < 2) return(1)
        }
    }
    # quick exit: no room even if the dots were spread evenly over the plot
    spanPx <- apply(coords, 2, max)
    areaPx <- prod(spanPx[spanPx > 0])
    if (sqrt(areaPx / nrow(coords)) < mean(diameter)) return(1)
    nn <- dimRedNearestNeighbor(coords)
    # zoom factor at which each dot starts to touch its nearest neighbor
    touchScale <- nn$dist / ((diameter[nn$query] + diameter[nn$index]) / 2)
    # (1) overlap: at most maxOverlap more dots touching than at default size
    overlapNow <- mean(touchScale < 1)
    scaleOverlap <- stats::quantile(
        touchScale, min(1, overlapNow + maxOverlap), names = FALSE
    )
    # (2) number of dots: covered area grows with the square of the factor
    coverage <- sum(pi / 4 * diameter^2) / panelArea
    scaleCoverage <- sqrt(maxCoverage / coverage)
    scale <- floor(min(scaleOverlap, scaleCoverage, maxScale) * 10) / 10
    return(max(1, scale))
}

#' Find the nearest neighbor of the dots in dimension reduction plot
#' @usage dimRedNearestNeighbor(coords = NULL, maxQuery = 1000)
#' @param coords matrix of coordinates (one row per dot)
#' @param maxQuery max. number of dots to query. If there are more dots, an
#' evenly spaced subset of maxQuery dots is used (compared to all dots).
#' Default: 1000
#' @return A list of the queried row indices (query), their nearest neighbor
#' row indices (index) and distances (dist)
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @examples
#' PhyloProfile:::dimRedNearestNeighbor(matrix(c(0, 1, 5, 0, 1, 5), ncol = 2))

dimRedNearestNeighbor <- function(coords = NULL, maxQuery = 1000) {
    coords <- as.matrix(coords)
    n <- nrow(coords)
    query <- seq_len(n)
    if (n > maxQuery) query <- unique(round(seq(1, n, length.out = maxQuery)))
    nnIndex <- nnDist <- numeric(length(query))
    sqAll <- rowSums(coords^2)
    chunkSize <- max(1, floor(5e6 / n))
    for (start in seq(1, length(query), by = chunkSize)) {
        idx <- query[start:min(start + chunkSize - 1, length(query))]
        d2 <- outer(sqAll[idx], sqAll, "+") -
            2 * tcrossprod(coords[idx, , drop = FALSE], coords)
        d2[cbind(seq_along(idx), idx)] <- Inf
        pos <- start:(start + length(idx) - 1)
        nnIndex[pos] <- max.col(-d2, ties.method = "first")
        nnDist[pos] <- sqrt(pmax(d2[cbind(seq_along(idx), nnIndex[pos])], 0))
    }
    return(list(query = query, index = nnIndex, dist = nnDist))
}


#' Get legend breaks for the dot sizes of a zoomed dimension reduction plot
#' @description When the 2D plot is zoomed in, the size legend shows only
#' values of the visible dots (the size mapping itself stays the same).
#' @param plotDf data for dimension reduction plot
#' @param xlim,ylim visible range of the x and y axis. Default: NULL
#' @return Legend breaks, or ggplot2::waiver() (default breaks) if the plot is
#' not zoomed in
#' @author Vinh Tran tran@bio.uni-frankfurt.de

getDimRedSizeBreaks <- function(plotDf, xlim = NULL, ylim = NULL) {
    visible <- !is.na(plotDf$X) & !is.na(plotDf$Y) & !is.na(plotDf$Freq)
    zoomed <- FALSE
    if (length(xlim) == 2 && all(is.finite(xlim))) {
        visible <- visible & plotDf$X >= min(xlim) & plotDf$X <= max(xlim)
        zoomed <- TRUE
    }
    if (length(ylim) == 2 && all(is.finite(ylim))) {
        visible <- visible & plotDf$Y >= min(ylim) & plotDf$Y <= max(ylim)
        zoomed <- TRUE
    }
    if (!zoomed || sum(visible) == 0) return(ggplot2::waiver())
    freqRange <- range(plotDf$Freq[visible])
    breaks <- pretty(freqRange, n = 4)
    breaks <- breaks[breaks >= freqRange[1] & breaks <= freqRange[2]]
    if (length(breaks) < 2) breaks <- unique(freqRange)
    return(breaks)
}
