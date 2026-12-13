library(ggplot2)
library(reshape2)
library(scales)

#求平均矩阵
avg_mat <- Reduce("+", matrix_inverse_lars_res) / length(matrix_inverse_lars_res)

# 【注意】如果你不是特意整体偏移+1，请把这行注释掉
corr_inv <- avg_mat +1

n <- ncol(corr_inv)
# 转换为长格式
corr_melt <- melt(as.matrix(corr_inv))
colnames(corr_melt) <- c("Row", "Col", "Value")

# 自动计算数值范围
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
  # ==========在这里增加标题==========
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
    plot.title = element_text(size = 11, hjust = 0.5)  # 调小字号为11，居中
) +
coord_equal()

