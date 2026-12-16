library(tidyverse)
library(ggrepel)
library(umap)
library(mirt)

## Input the data
set.seed(1315)
data <- read_tsv("...data/numbers_points.tsv") |>
		mutate_all(as.integer) |>
		mutate(label = as.factor(label), type = as.factor("actual")) |>
		slice_sample(n = 5)
		
## Extend points
featureSpace <- thetaComb(theta = c(0,1), nfact = 11, intercept = FALSE)
mode(featureSpace) <- 'integer'
featureSpace <- featureSpace |> as.data.frame() |> mutate(label = ".") |>
			anti_join(data, by = c("V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9", "V10", "V11")) |>
			mutate(type = as.factor("actual")) |>
			select(label, V1, V2, V3, V4, V5, V6, V7, V8, V9, V10, V11, type) |>
			slice_sample(prop = 0.05)
# Join
data_w <- data |> bind_rows(featureSpace)

## UMAP the data, base
set.seed(1215)
numbers_umap <- umap( data |> select(-label, -type), preserve.seed = TRUE, n_neighbors = 2 )
numbers_coordinates <- data |> select(label, type) |>
													bind_cols(numbers_umap$layout |> as.data.frame()) |>
													rename(umap_1 = V1, umap_2 = V2)
													
## Plot the data
plot_umap <- ggplot(numbers_coordinates, aes(x=umap_1, y=umap_2, color=type)) +
								geom_point(size = .2) +
								geom_label_repel(data=numbers_coordinates |> filter(label!='.'), aes(label = label), color = "black") +
								theme_classic() +
								coord_fixed() +
								ggtitle("ordinary UMAP procedure", subtitle = "n_neighbors = 2") +
								theme(legend.position = "none")
plot_umap
ggsave("...pics/numbers_umap_ordinary.png", plot = plot_umap, width = 7, units = "in", dpi = 300)

## UMAP the data, extended
set.seed(1215)
numbers_umap <- umap( data_w |> select(-label, -type), preserve.seed = TRUE, n_neighbors = 10 )
numbers_coordinates <- data_w |> select(label, type) |>
													bind_cols(numbers_umap$layout |> as.data.frame()) |>
													rename(umap_1 = V1, umap_2 = V2)
													
## Plot the data
plot_umap <- ggplot(numbers_coordinates, aes(x=umap_1, y=umap_2, color=type)) +
								geom_point(size = .2) +
								geom_label_repel(data=numbers_coordinates |> filter(label!='.'), aes(label = label), color = "black") +
								theme_classic() +
								coord_fixed() +
								ggtitle("extended UMAP procedure", subtitle = "n_neighbors = 10") +
								theme(legend.position = "none")
plot_umap
ggsave("...pics/numbers_umap_extended.png", plot = plot_umap, width = 7, units = "in", dpi = 300)

### It will be interesting to test the whole set of parameters
