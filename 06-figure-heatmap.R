###############################################################################
## 06-figure-heatmap.R
##
## Heat map of the estimated inverse working correlation matrix, averaged over
## the replications (Figure 1 of the paper).
##
## The script reads the list `matrix_inverse_lars_res` produced by 05-lars.R
## and needs ggplot2, reshape2 and scales.
###############################################################################

library(ggplot2)
library(reshape2)
library(scales)

## Average of the estimated matrices over the replications
avg_mat <- Reduce("+", matrix_inverse_lars_res) / length(matrix_inverse_lars_res)

## Note: every entry is shifted by adding 1, as in the version used for the
## figure. Comment this line out if the unshifted matrix is wanted.
corr_inv <- avg_mat + 1

n <- ncol(corr_inv)
## Long format, one row per cell of the matrix
corr_melt <- melt(as.matrix(corr_inv))
colnames(corr_melt) <- c("Row", "Col", "Value")

## Range of the values, used for the colour scale
min_val <- min(corr_inv)
max_val <- max(corr_inv)

ggplot(corr_melt, aes(x = Col, y = Row, fill = Value)) +
  geom_tile(color = "white", size = 0.3) +
  scale_fill_gradientn(
    colors = c("#00008B", "#6A5ACD", "#E6E6FA", "#F5DEB3", "#CD5C5C"),
    values = rescale(c(min_val, min_val/2, 0, max_val/2, max_val)),
    limits = c(min_val, max_val),
    trans = "asinh",
    name = "",
    guide = guide_colorbar(barheight = 20, barwidth = 1.2)
  ) +
  scale_x_continuous(breaks = 1:n, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:n, expand = c(0, 0)) +
  ## Title: add it here if the figure needs one
  labs(
    x = "",
    y = "",
    #  title = "n=10, Strong, High "
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 12),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 14),
    plot.title = element_text(size = 11, hjust = 0.5)   # centred title
  ) +
  coord_equal()