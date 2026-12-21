############################################################################
# POSAC_functions.R
#
# Functions used in the comparison between the optimal map and POSAC (Partial Order Scalogram
# Analysis with base Coordinates), Appendix D of the paper. They are taken from the
# code of the supplementary material to Fattore, Avellone, De Capitani, "Bidimensional Embedding
# and Visualization of Multidimensional Ordinal Binary Data". This file is sourced by
# Digital_Divide_Italy.R.
############################################################################

# Converts an integer into its binary string (e.g. 5 -> "000101" with n_bits = 6). It is used to turn the
# profile identifiers returned by OptimalBidimensionalEmbedding into profile names, consistent with the
# profile names returned by POSAC.
int2bin <- function(x, n_bits = 8) {
  bits <- as.integer(intToBits(x))[1:n_bits]
  paste(rev(bits), collapse = "")
}

# Incidence (characteristic) matrix of the bidimensional poset induced by a map, given the profile
# names and their X, Y coordinates (used both for the POSAC and for the OBE map):
# M[i, j] = 1 if and only if X[i] <= X[j] and Y[i] <= Y[j].
intersection_incidence <- function(Structuple, X, Y, reflexive = TRUE) {
  n <- length(Structuple)
  if (length(X) != n || length(Y) != n)
    stop("Structuple, X and Y must have the same length")
  M <- (outer(X, X, "<=") & outer(Y, Y, "<=")) * 1L
  if (!reflexive) diag(M) <- 0L
  dimnames(M) <- list(as.character(Structuple), as.character(Structuple))
  M
}

# Indicators of the quality of a map (Section 3 of the supplementary material): numbers and percentages
# of the pairs of distinct profiles whose relation is correctly reproduced by the map, overall and
# separately for the comparable and the incomparable pairs of the input poset.
#   M_t   : incidence matrix of the input (observed) poset
#   M_a   : incidence matrix of the poset induced by the map
#   freqs : profile frequencies; if NULL each pair has weight 1 ("unweighted"), otherwise the pair {i, j}
#           has weight freqs[i]*freqs[j] ("weighted"). The percentages do not depend on the scale of freqs.
# Convention: M[i, j] = 1 if and only if element j dominates (or coincides with) element i.
compare_incidence <- function(M_t, M_a, freqs = NULL) {
  M_t <- as.matrix(M_t); M_a <- as.matrix(M_a)
  n <- nrow(M_t)
  if (any(dim(M_t) != n) || any(dim(M_a) != n))
    stop("M_t and M_a must be square matrices of the same dimension")
  if (!is.null(rownames(M_t)) && !is.null(rownames(M_a))) {
    if (!setequal(rownames(M_t), rownames(M_a)))
      stop("M_t and M_a do not have the same row/column names")
    M_a <- M_a[rownames(M_t), rownames(M_t)]
  }
  if (is.null(freqs)) freqs <- rep(1, n)
  if (length(freqs) != n) stop("the length of freqs must be equal to nrow(M_t)")

  # unordered pairs of distinct elements (i < j)
  idx <- which(upper.tri(M_t), arr.ind = TRUE)
  i <- idx[, 1]; j <- idx[, 2]
  w <- freqs[i] * freqs[j]

  comp_t   <- (M_t[cbind(i, j)] + M_t[cbind(j, i)]) > 0   # comparable in the input poset
  incomp_t <- !comp_t                                     # incomparable in the input poset
  correct  <- (M_t[cbind(i, j)] == M_a[cbind(i, j)]) &
    (M_t[cbind(j, i)] == M_a[cbind(j, i)])

  data.frame(
    npairs              = sum(w),
    npairscorrect       = sum(w * correct),
    pccorrect           = 100 * sum(w * correct) / sum(w),
    npairscomp          = sum(w * comp_t),
    npairscompcorrect   = sum(w * (comp_t & correct)),
    pccompcorrect       = 100 * sum(w * (comp_t & correct)) / sum(w * comp_t),
    npairsincomp        = sum(w * incomp_t),
    npairsincompcorrect = sum(w * (incomp_t & correct)),
    pcincompcorrect     = 100 * sum(w * (incomp_t & correct)) / sum(w * incomp_t)
  )
}

# Classification of the pairs of distinct profiles according to how a map represents their relation
# in the input (observed) poset (Table S2 of the supplementary material):
#   comparable pairs   -> preserved (same dominance), turned into incomparable, reversed;
#   incomparable pairs -> preserved, turned into comparable.
# The numbers of pairs are unweighted; the last two entries are the percentages of comparable pairs
# turned into incomparable ones and of incomparable pairs turned into comparable ones, each pair being
# weighted by the product of the frequencies of its two profiles.
# M_t, M_a and freqs as in compare_incidence (freqs is required here).
pair_classification <- function(M_t, M_a, freqs) {
  M_t <- as.matrix(M_t); M_a <- as.matrix(M_a)[rownames(M_t), colnames(M_t)]
  idx <- which(upper.tri(M_t), arr.ind = TRUE)
  i <- idx[, 1]; j <- idx[, 2]
  w <- freqs[i] * freqs[j]
  # relation of i and j: 1 if i is below j, -1 if j is below i, 0 if incomparable (distinct profiles)
  rel <- function(M) ifelse(M[cbind(i, j)] == 1, 1, ifelse(M[cbind(j, i)] == 1, -1, 0))
  r_t <- rel(M_t); r_a <- rel(M_a)
  comp <- r_t != 0; inc <- !comp
  c(comp_preserved      = sum(comp & r_a == r_t),
    comp_to_incomp      = sum(comp & r_a == 0),
    comp_reversed       = sum(comp & r_a == -r_t),
    incomp_preserved    = sum(inc & r_a == 0),
    incomp_to_comp      = sum(inc & r_a != 0),
    w_pc_comp_to_incomp = 100 * sum(w[comp & r_a == 0]) / sum(w[comp]),
    w_pc_incomp_to_comp = 100 * sum(w[inc & r_a != 0]) / sum(w[inc]))
}

# POSAC map, with the same graphical logic as POsetDR.plot: each observed profile is a bubble centred at
# its POSAC coordinates (X, Y), with area proportional to the profile frequency. The POSAC axes have no
# variable-based semantics, so there is no tessellation: the map is the square [0, n+1] x [0, n+1],
# n = number of observed profiles.
POSAC.plot<-function(posac_out, #output of POSAC()
                     freqs = posac_out$freqs, #profile frequencies (same order as posac_out$Patterns); internally rescaled to sum 1
                     type = "bubbles", #type of plot (only "bubbles" in this comparison)
                     title = "POSAC map", #main title of the plot
                     expandX = c(0,0), #extra space on the x-axis: c[1]=left, c[2]=right
                     expandY = c(0,0), #extra space on the y-axis: c[1]=bottom, c[2]=top
                     expand_radius = 1, #enlarge the radius of bubbles. To get bubbles comparable with a POsetDR.plot map
                     #drawn in a panel of the same size, use expand_radius_OBE*(n+1)/2^k
                     min_radius = 0, #minimum radius of the bubbles
                     points_col = "black", #color of the border of the bubbles
                     bubbles_col = "gray", #bubbles' color (a single color or one color per profile)
                     center_col = "red", #color of the points drawn at the center of the bubbles
                     center_pch = 16, #type of the points drawn at the center of the bubbles
                     center_cex = 0.5, #dimension of the points drawn at the center of the bubbles
                     Frame = TRUE, #if TRUE the border of the map is drawn
                     Frame_col = "darkgray", #color of the border
                     Frame_lwd = 2, #line width of the border
                     axes = TRUE, #if TRUE the ranks X and Y of POSAC are reported on the axes
                     axes_by = 5, #step of the ticks on the axes
                     labels = FALSE, #if TRUE the profiles' binary strings are written next to the bubbles
                     labels_cex = 0.6, #dimension of the profiles' labels
                     labels_col = "black", #color of the profiles' labels
                     cex.profile = 1, #dimension of the numbers on the axes
                     lwd_circle = 1, #line width of the border of the bubbles
                     xlim = NULL, #optional limits of the plot area (they override the default ones);
                     ylim = NULL, #e.g. to give the map the same size as an OBE map drawn in a panel of the same size
                     asp = 1){ #aspect ratio of the plot (as in plot.default); use NA together with xlim and ylim
  xcoord <- posac_out$X
  ycoord <- posac_out$Y
  n <- length(xcoord)
  if(length(freqs) != n) stop("freqs must have one value for each profile of posac_out")
  freqs <- as.numeric(freqs)/sum(freqs)

  #RADIUS OF THE BUBBLES (as in POsetDR.plot: area proportional to the frequency)
  raggi <- (freqs/pi)^0.5
  raggi <- raggi*expand_radius
  raggi[which(raggi <= min_radius)] <- min_radius

  #DIMENSIONS OF PLOT AREA
  s <- (n+1)/8
  #extra space around the frame, so that bubbles on the border are not cut and do not cover the axes
  pad <- max(0, max(c(raggi-xcoord, raggi-ycoord, xcoord+raggi-(n+1), ycoord+raggi-(n+1))))
  axes_pos <- -pad-s*0.1
  xlow <- -pad-expandX[1]-(axes == TRUE)*s*0.6
  ylow <- -pad-expandY[1]-(axes == TRUE)*s*0.6
  xup <- n+1+pad+expandX[2]
  yup <- n+1+pad+expandY[2]
  if(!is.null(xlim)){ xlow <- xlim[1]; xup <- xlim[2] }
  if(!is.null(ylim)){ ylow <- ylim[1]; yup <- ylim[2] }

  #DRAW THE PLOT AREA AND THE BUBBLES (from the largest to the smallest, so that small bubbles are not hidden)
  plot(x=NULL, xlim=c(xlow,xup), ylim=c(ylow,yup), xlab=" ", ylab=" ", main=title, yaxt="n", xaxt="n", bty="n", asp=asp)
  bubbles_col <- rep(bubbles_col, length.out = n)
  ord <- order(raggi, decreasing = TRUE)
  symbols(xcoord[ord], ycoord[ord], circles = raggi[ord], inches = FALSE, add = TRUE, fg = points_col, bg = bubbles_col[ord], lwd = lwd_circle)
  points(xcoord, ycoord, pch=center_pch, cex=center_cex, col=center_col)

  #FRAME, AXES AND (optional) PROFILES' LABELS
  if(Frame == TRUE){
    segments(c(0,0,n+1,n+1), c(0,0,0,n+1), c(0,n+1,n+1,0), c(n+1,0,n+1,n+1), lwd=Frame_lwd, col=Frame_col)
  }
  if(axes == TRUE){
    tk <- unique(c(1, seq(axes_by, n, by=axes_by), n))
    axis(1, pos=axes_pos, at=tk, labels=tk, cex.axis=cex.profile, lwd=0, lwd.ticks=1, tcl=-0.3, mgp=c(3,0.4,0))
    axis(2, pos=axes_pos, at=tk, labels=tk, cex.axis=cex.profile, lwd=0, lwd.ticks=1, tcl=-0.3, mgp=c(3,0.5,0), las=1)
  }
  if(labels == TRUE){
    text(xcoord, ycoord, labels=posac_out$Patterns, pos=4, cex=labels_cex, col=labels_col, offset=0.3)
  }
}


# Panel of POSAC "bubbles" maps, one for each selected variable, in the spirit of itemdiagram() of the
# POSAC package: in the panel of variable V, each bubble is colored according to the score of V in the
# corresponding profile (col0 if V = 0, col1 if V = 1). Figure S2 of the supplementary material.
POSAC.itemdiagram.bubbles<-function(posac_out, #output of POSAC()
                                    freqs = posac_out$freqs, #profile frequencies (bubble areas), same order as posac_out$Patterns
                                    vars = 1:ncol(posac_out$patmat), #indexes of the variables (columns of posac_out$patmat) to be plotted
                                    var_names = colnames(posac_out$patmat), #names of all the variables (character or expression vector)
                                    col0 = "blue", #bubble color when the variable scores 0
                                    col1 = "red", #bubble color when the variable scores 1
                                    legend01 = TRUE, #if TRUE a common legend (0/1 colors) is added at the bottom of the panel
                                    panel_mai = c(0.38, 0.42, 0.30, 0.16), #margins of each panel, in inches (bottom, left, top, right):
                                    #with xlim = ylim = c(0, n+1), passed through ..., the plot area of each panel coincides with its square
                                    legend_height = 0.28, #space for the legend at the bottom of the figure (inches)
                                    legend_cex = 10/12, #size of the text of the legend
                                    ...){ #further arguments passed to POSAC.plot (e.g. expand_radius, min_radius, center_cex)
  patmat <- as.matrix(posac_out$patmat)
  if(is.null(var_names)) var_names <- paste0("V", 1:ncol(patmat))
  dim1 <- ceiling(sqrt(length(vars)))
  dim2 <- ceiling(length(vars)/dim1)
  op <- par(mfrow = c(dim2, dim1), omi = c(legend_height*legend01, 0, 0, 0), mai = panel_mai, xaxs = "i", yaxs = "i", xpd = NA)
  par(cex = 1, cex.main = 1)   #after mfrow, which would reduce the font size
  for(v in vars){
    POSAC.plot(posac_out, freqs = freqs, title = var_names[v],
               bubbles_col = ifelse(patmat[, v] == 1, col1, col0), ...)
  }
  if(legend01 == TRUE){
    par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mai = c(0, 0, 0, 0), new = TRUE)
    plot.new()
    legend("bottom", legend = c("score 0", "score 1"), pt.bg = c(col0, col1), pch = 21, pt.cex = 1.5,
           horiz = TRUE, bty = "n", xpd = NA, cex = legend_cex)
  }
  par(op)
}
