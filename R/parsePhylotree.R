# Functions for working with phylogenetic trees

#' Check the validity of input newick tree
#' @export
#' @param tree input newick tree
#' @param inputTaxonID list of all input taxon IDs for the phylogenetic profiles
#' @return Possible formatting error of input tree. 0 = suitable tree for using
#' with PhyloProfile, 1 = missing parenthesis; 2 = missing comma;
#' 3 = tree has singleton; or a list of taxa that do not exist in the input
#' phylogenetic profile.
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{getInputTaxaID}} for getting input taxon IDs,
#' \code{\link{ppTree}} for an example of input tree
#' @examples
#' data("ppTree", package="PhyloProfile")
#' checkNewick(ppTree, c("ncbi3702", "ncbi3711", "ncbi7029"))

checkNewick <- function(tree, inputTaxonID = NULL){
    if (missing(tree)) return("No tree given!")
    # get tree structure
    treeStruc <- gsub("\\w", "", as.character(tree$V1), perl = TRUE)

    open <- lengths(regmatches(treeStruc, gregexpr("\\(", treeStruc)))
    close <- lengths(regmatches(treeStruc, gregexpr("\\)", treeStruc)))
    comma <- lengths(regmatches(treeStruc, gregexpr("\\,", treeStruc)))
    singleton <- lengths(regmatches(treeStruc, gregexpr("\\(\\)", treeStruc)))

    if (singleton > 0) return(3) # tree contains singleton
    if (open != close) return(1) # missing parenthesis
    else {
        if ((comma - open) > 1 | (comma - open) < 0) {
            # return(2) # missing comma
        } else {
            # get list of tips
            nodeString <- gsub("\\W+", "#", as.character(tree$V1))
            nodeList <- unlist(strsplit(nodeString, "#"))
            # list of input taxa
            inputTaxa <- inputTaxonID
            # get missing taxa
            setdiff(inputTaxa, nodeList)
            missingTaxa <- setdiff(nodeList, inputTaxa)
            missingTaxa <- missingTaxa[lapply(missingTaxa, nchar) > 0]
            if (length(missingTaxa) > 0) {
                # contains taxa that not exist in main input
                return(paste(missingTaxa, collapse = "; "))
            } else return(0)
        }
    }
    return(0)
}

#' Create unrooted tree from a taxonomy matrix
#' @export
#' @param df data frame contains taxonomy matrix used for generating tree
#' @importFrom ape as.phylo
#' @return A unrooted taxonomy tree as an object of class "phylo".
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{taxa2dist}} for distance matrix generation from a
#' taxonomy matrix, \code{\link{getTaxonomyMatrix}} for getting taxonomy
#' matrix, \code{\link{ppTaxonomyMatrix}} for a demo taxonomy matrix data
#' @examples
#' data("ppTaxonomyMatrix", package = "PhyloProfile")
#' createUnrootedTree(ppTaxonomyMatrix)

createUnrootedTree <- function(df){
    if (missing(df)) return("No taxonomy matrix given!")
    fullName <- ncbiID <- NULL
    # prepare matrix for calculating distances
    distDf <- subset(df, select = -c(ncbiID, fullName))
    row.names(distDf) <- distDf$abbrName
    distDf <- distDf[, -1]
    # calculate distance matrix
    taxdis <- tryCatch(taxa2dist(distDf), error = function(e) e)
    # create tree
    tree <- ape::as.phylo(stats::hclust(taxdis))
    # return
    return(tree)
}

#' Get sorted supertaxon list based on a rooted taxonomy tree
#' @export
#' @param tree an "phylo" object for a rooted taxonomy tree
#' @return A list of sorted taxa obtained the input taxonomy tree.
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{ppTaxonomyMatrix}} for a demo taxonomy matrix data
#' @examples
#' data("ppTaxonomyMatrix", package = "PhyloProfile")
#' # create taxonomy tree rooted by ncbi10090
#' tree <- createUnrootedTree(ppTaxonomyMatrix)
#' rootedTree <- ape::root(tree, outgroup = "ncbi10090", resolve.root = TRUE)
#' # get taxon list sorted from tree
#' sortTaxaFromTree(rootedTree)

sortTaxaFromTree <- function(tree){
    if (missing(tree)) return("No tree given!")
    isTip <- tree$edge[, 2] <= length(tree$tip.label)
    orderedTips <- tree$edge[isTip, 2]
    taxonList <- rev(tree$tip.label[orderedTips])
    return(taxonList)
}

#' taxa2dist
#' @param x taxa matrix
#' @param varstep var-step
#' @param check check
#' @param labels labels
#' @return a distance matrix
#' @author function from taxize library

taxa2dist <- function(x, varstep = FALSE, check = TRUE, labels) {
    rich <- apply(x, 2, function(taxa) length(unique(taxa)))
    S <- nrow(x)
    if (check) {
        keep <- rich < S & rich > 1
        rich <- rich[keep]
        x <- x[, keep]
    }
    i <- rev(order(rich))
    x <- x[, i]
    rich <- rich[i]
    if (varstep) {
        add <- -diff(c(nrow(x), rich, 1))
        add <- add/c(S, rich)
        add <- add/sum(add) * 100
    }
    else {
        add <- rep(100/(ncol(x) + check), ncol(x) + check)
    }
    if (!is.null(names(add)))
        names(add) <- c("Base", names(add)[-length(add)])
    if (!check)
        add <- c(0, add)
    out <- matrix(add[1], nrow(x), nrow(x))
    for (i in seq_len(ncol(x))) {
        out <- out + add[i + 1] * outer(x[, i], x[, i], "!=")
    }
    out <- stats::as.dist(out)
    attr(out, "method") <- "taxa2dist"
    attr(out, "steps") <- add
    if (missing(labels)) {
        attr(out, "Labels") <- rownames(x)
    }
    else {
        if (length(labels) != nrow(x))
            warning("Labels are wrong: needed ", nrow(x), " got ",
                    length(labels))
        attr(out, "Labels") <- as.character(labels)
    }
    if (!check && any(out <= 0))
        warning("you used 'check=FALSE' and some distances are zero
                -- was this intended?")
    out
}

#' Sort input taxa by the NCBI taxonomy
#' @description Re-order the (super)taxa of a sorted taxon list (output of
#' sortInputTaxa) by a taxonomy tree (see getTaxonomyTree), so that every
#' taxonomic group is in adjacent columns. The first taxon (reference) stays
#' first and the groups keep their current relative order as far as possible.
#' @export
#' @param sortedTaxa sorted taxon list (output of sortInputTaxa)
#' @param taxDB path to the taxonomy database (taxonomyMatrix.txt)
#' @return The sorted taxon list with new supertaxon indices
#' @author Vinh Tran tran@bio.uni-frankfurt.de
#' @seealso \code{\link{sortInputTaxa}}, \code{\link{getTaxonomyTree}}
#' @examples
#' data("ppTaxonomyMatrix", package = "PhyloProfile")
#' taxonIDs <- c("ncbi10020", "ncbi10090", "ncbi9606", "ncbi7227")
#' sortedTaxa <- sortInputTaxa(
#'     taxonIDs, "species", "Homo sapiens", NULL, NULL, NULL
#' )
#' sortTaxaByTaxonomy(sortedTaxa)

sortTaxaByTaxonomy <- function(sortedTaxa = NULL, taxDB = NULL) {
    if (is.null(sortedTaxa) || nrow(sortedTaxa) < 3) return(sortedTaxa)
    supertaxon <- as.character(sortedTaxa$supertaxon)
    abbr <- as.character(sortedTaxa$abbrName)
    # current order of the taxa (by supertaxon index, then row order)
    curOrder <- unique(
        abbr[order(match(supertaxon, levels(as.factor(supertaxon))))]
    )
    tree <- getTaxonomyTree(curOrder, workingRank = "", taxDB = taxDB)
    nTip <- length(tree$tip.label)
    children <- split(tree$edge[, 2], tree$edge[, 1])
    # first (minimum) current position of the taxa below each node
    firstPos <- rep(Inf, nTip + tree$Nnode)
    firstPos[seq_len(nTip)] <- match(tree$tip.label, curOrder)
    po <- ape::reorder.phylo(tree, "postorder")$edge
    for (i in seq_len(nrow(po)))
        firstPos[po[i, 1]] <- min(firstPos[po[i, 1]], firstPos[po[i, 2]])
    # depth-first: children ordered by their first current position, so the
    # reference taxon stays first and groups keep their relative order
    out <- integer(0)
    stack <- nTip + 1
    while (length(stack) > 0) {
        node <- stack[1]
        stack <- stack[-1]
        if (node <= nTip) {
            out <- c(out, node)
        } else {
            ch <- children[[as.character(node)]]
            stack <- c(ch[order(firstPos[ch])], stack)
        }
    }
    newOrder <- c(tree$tip.label[out], setdiff(curOrder, tree$tip.label))
    # new index prefix of the supertaxa (e.g. 100001_) in the new order
    supOrder <- unique(supertaxon[match(newOrder, abbr)])
    newLabel <- paste0(
        100000 + seq_along(supOrder), "_",
        substr(supOrder, 8, nchar(supOrder))
    )
    sortedTaxa$supertaxon <- factor(newLabel[match(supertaxon, supOrder)])
    sortedTaxa <- sortedTaxa[order(
        as.integer(sortedTaxa$supertaxon), match(abbr, newOrder)), ]
    rownames(sortedTaxa) <- NULL
    return(sortedTaxa)
}
