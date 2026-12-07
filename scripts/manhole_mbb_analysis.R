# Script header ----
# Programmed by: Kairi Tanaka
# Programmed to: analyze the plate reader growth of AW02 isolates and M. smithii PS
# Programmed on: May 6th, 2025
# Last modified by: Kairi Tanaka
# Last modified to: generate more comparative table from eggnog analysis
# Last modified on: July 11th, 2025

# Set working directory ----
setwd("~/Documents/LyuLab/sewage_methanogen")

# Load packages ----
packages <-
    c(
        "tidyverse",
        "ggtext",
        "ggh4x",
        "ggpubr",
        "ggtext",
        "xlsx",
        "cowplot",
        "ggdendro",
        "patchwork",
        "ggtree"
    )

lapply(packages, library, character.only = TRUE)

# Load data ----
# EzAAI data
ezaai_out <- read_delim(
    file = "./intermediate_data/manhole_min_ezaai_out/aai.tsv",
    delim = "\t"
) |>
    rename(
        query = `Label 1`,
        reference = `Label 2`,
    )
ezaai_out |> head()
# ezaai_out |> view()

# FastANI data
fastani_out <- read_delim(
    file = "./intermediate_data/manhole_min_fastani_out/fastani_out.txt",
    delim = "\t",
    col_names = c("query", "reference", "ANI", "frag_q", "frag_r")
)
fastani_out |> head()
# fastani_out |> view()

# Metadata
metadata <- read_delim(
    file = "./raw_data/metadata/mbb_meta3.csv",
    delim = ","
)
# view(metadata)
# Clean data ----
ezaai_clean <-
    ezaai_out |>
    mutate_at(
        c("query", "reference"),
        ~ str_remove(., ".fna$") |>
            str_remove("_contig") |>
            str_remove("_\\d+_genomic") |>
            str_remove("_genomic") |>
            str_remove("_ASM\\d+v\\d") |>
            str_remove("_IMG-taxon_\\d+_annotated_assembly")
    ) |>
    merge(
        metadata |>
            dplyr::rename(
                query = "genome_accession",
                query_taxon = "taxon",
                query_strain = "type_strain"
            ),
        by = "query"
    ) |>
    merge(
        metadata |> dplyr::rename(
            reference = "genome_accession",
            reference_taxon = "taxon",
            reference_strain = "type_strain"
        ),
        by = "reference"
    ) |>
    mutate(
        query_strain = case_when(
            str_detect(query_strain, "^Ca.") ~ str_replace(query_strain, "^Ca.", "<i>Ca.</i>"),
            str_detect(query_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
            TRUE ~ paste0("<i>", str_split_i(query_strain, " ", 1), " ", str_split_i(query_strain, " ", 2), "</i> ", str_split_i(query_strain, " ", 3))
        ),
        reference_strain = case_when(
            str_detect(reference_strain, "^Ca.") ~ str_replace(reference_strain, "^Ca.", "<i>Ca.</i>"),
            str_detect(reference_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
            TRUE ~ paste0("<i>", str_split_i(reference_strain, " ", 1), " ", str_split_i(reference_strain, " ", 2), "</i> ", str_split_i(reference_strain, " ", 3))
        )
    )
ezaai_clean |> head()
# ezaai_clean |> view()

# Visualize ----
ezaai_clean |>
    ggplot(
        mapping = aes(
            x = query,
            y = reference,
            fill = AAI
        )
    ) +
    geom_tile(color = "black") +
    geom_text(
        mapping = aes(label = round(AAI, 2)),
        color = "dodgerblue "
    ) +
    labs(
        x = "",
        y = "",
        fill = "AAI (%)"
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_fill_viridis_c("cividis") +
    theme_bw() +
    theme(
        axis.text.y = ggtext::element_markdown(color = "black", size = 12),
        axis.text.x = ggtext::element_markdown(color = "black", size = 12, angle = 30, hjust = 1),
        legend.key.height = unit(0.4, "in"),
        legend.key.width = unit(0.2, "in"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12, vjust = 1.2)
    )

# ggsave(
#     filename = "./processed_data/figures/aai_figure.png",
#     units = "in",
#     width = 8,
#     height = 6,
#     dpi = 320
# )

# Create a matrix ----
ezaai_mat <-
    ezaai_clean |>
    select(query_strain, reference_strain, AAI) |>
    pivot_wider(
        names_from = "reference_strain",
        values_from = "AAI"
    ) |>
    column_to_rownames(var = "query_strain") |>
    as.matrix()
# ezaai_mat |> view()
# Save data as table ----
# write.csv(
#     ezaai_mat,
#     file = "./processed_data/summary_tables/manhole_mbb_ezaai_matrix.csv"
# )

# Calculate distances and hierarchical cluster ----
## Methanobrevibacter aai ----
mbb_aai_dendro <- hclust(
    # dist(mbb_aai_mat, method = "euclidean"),
    dist(ezaai_mat, method = "maximum"),
    # method = "complete"
    method = "average"
) |>
    as.dendrogram()
mbb_aai_dd <- dendro_data(mbb_aai_dendro)
mbb_aai_order <- mbb_aai_dd$labels$label

# Set theme ----
font_col <- "black"
font_size <- 12
line_col <- "black"
set_theme(
    theme_bw() +
        theme(
            # axis.text.x = element_markdown(color = font_col, size = font_size - 2, angle = 30, hjust = 1),
            axis.text.x = element_markdown(color = font_col, size = font_size -2),
            axis.text.y = element_markdown(color = font_col, size = font_size),
            axis.ticks.x = element_line(color = line_col),
            axis.ticks.y = element_line(color = line_col),
            axis.line = element_line(color = line_col),
            strip.background = element_blank(),
            strip.text = element_markdown(color = font_col, size = font_size),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_blank(),
            # plot.background = element_rect(color = line_col)
        )
)

# Visualize ----
ggplot(
    data = ezaai_clean |> mutate(i = match(query_strain, mbb_aai_order), j = match(reference_strain, mbb_aai_order)),
    mapping = aes(
        x = reorder(query_strain, i),
        y = reorder(reference_strain, j)
    )
) +
    geom_tile(
        mapping = aes(fill = AAI)
    ) +
    geom_text(
        mapping = aes(label = round(AAI, 0)),
        color = "lightblue"
    ) +
    scale_fill_viridis_c(
        name = "AAI (%)",
        option = "cividis"
    ) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    # coord_fixed() +
    theme(
        legend.position = "right",
        axis.title = element_blank()
    ) -> mbb_aai_gg
# mbb_aai_gg

mbb_aai_x <- axis_canvas(
    mbb_aai_gg,
    axis = "x"
) +
    geom_segment(
        data = segment(mbb_aai_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    )

mbb_aai_y <- axis_canvas(
    mbb_aai_gg,
    axis = "y",
    coord_flip = TRUE
) +
    geom_segment(
        data = segment(mbb_aai_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    ) +
    coord_flip()

mbb_aai_gg_x <- insert_xaxis_grob(
    mbb_aai_gg, mbb_aai_x, grid::unit(.2, "null"),
    position = "top"
)

mbb_aai_gg_xy <- insert_yaxis_grob(
    mbb_aai_gg_x, mbb_aai_y, grid::unit(.2, "null"),
    position = "right"
)

mbb_aai_gg_dd <- ggdraw(mbb_aai_gg_xy)
mbb_aai_gg_dd

# ggsave(
#     filename = "processed_data/figures/uba412_mag_aai.png",
#     units = "in", width = 9, height = 6, dpi = 320
# )


# Clean data ----
fastani_clean <-
    fastani_out |>
    mutate_at(
        c("query", "reference"),
        ~ str_remove(., ".fna$") |>
            str_remove("_contig") |>
            str_remove("_\\d+_genomic") |>
            str_remove("_genomic") |>
            str_remove(pattern = "_ASM\\d+v\\d") |>
            str_remove(pattern = "_IMG-taxon_\\d+_annotated_assembly")
    ) |>
    merge(
        metadata |>
            dplyr::rename(
                query = "genome_accession",
                query_taxon = "taxon",
                query_strain = "type_strain"
            ),
        by = "query"
    ) |>
    merge(
        metadata |> dplyr::rename(
            reference = "genome_accession",
            reference_taxon = "taxon",
            reference_strain = "type_strain"
        ),
        by = "reference"
    ) |>
    mutate(
        query_strain = case_when(
            str_detect(query_strain, "^Ca.") ~ str_replace(query_strain, "^Ca.", "<i>Ca.</i>"),
            str_detect(query_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
            TRUE ~ paste0("<i>", str_split_i(query_strain, " ", 1), " ", str_split_i(query_strain, " ", 2), "</i> ", str_split_i(query_strain, " ", 3))
        ),
        reference_strain = case_when(
            str_detect(reference_strain, "^Ca.") ~ str_replace(reference_strain, "^Ca.", "<i>Ca.</i>"),
            str_detect(reference_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
            TRUE ~ paste0("<i>", str_split_i(reference_strain, " ", 1), " ", str_split_i(reference_strain, " ", 2), "</i> ", str_split_i(reference_strain, " ", 3))
        )
    )
# fastani_clean |> head()
# fastani_clean |> view()

# Visualize ----
fastani_clean |>
    ggplot(
        mapping = aes(
            x = query,
            y = reference,
            fill = ANI
        )
    ) +
    geom_tile(color = "black") +
    geom_text(
        mapping = aes(label = round(ANI, 2)),
        color = "dodgerblue "
    ) +
    labs(
        x = "",
        y = "",
        fill = "ANI (%)"
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_fill_viridis_c() +
    theme_bw() +
    theme(
        axis.text.y = ggtext::element_markdown(color = "black", size = 12),
        axis.text.x = ggtext::element_markdown(color = "black", size = 12, angle = 30, hjust = 1),
        legend.key.height = unit(0.4, "in"),
        legend.key.width = unit(0.2, "in"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12, vjust = 1.2)
    )

# ggsave(
#     filename = "./processed_data/figures/ani_figure.png",
#     units = "in",
#     width = 8,
#     height = 6,
#     dpi = 320
# )

# Create a matrix ----
fastani_mat <-
    fastani_clean |>
    select(query_strain, reference_strain, ANI) |>
    pivot_wider(
        names_from = "reference_strain",
        values_from = "ANI"
    ) |>
    column_to_rownames(var = "query_strain") |>
    as.matrix()
# fastani_mat |> view()
# Save data as table ----
# write.csv(
#     fastani_mat,
#     file = "./processed_data/summary_tables/manhole_mbb_fastani_matrix.csv"
# )

# Calculate distances and hierarchical cluster ----
## Methanobrevibacter ANI ----
mbb_ani_dendro <- hclust(
    # dist(mbb_ani_mat, method = "euclidean"),
    dist(fastani_mat, method = "maximum"),
    method = "complete"
    # method = "average"
) |>
    as.dendrogram()
mbb_ani_dd <- dendro_data(mbb_ani_dendro)
mbb_ani_order <- mbb_ani_dd$labels$label

# Visualize ----
ggplot(
    data = fastani_clean |> mutate(i = match(query_strain, mbb_ani_order), j = match(reference_strain, mbb_ani_order)),
    mapping = aes(
        x = reorder(query_strain, i),
        y = reorder(reference_strain, j)
    )
) +
    geom_tile(
        mapping = aes(fill = ANI)
    ) +
    geom_text(
        mapping = aes(label = round(ANI, 0)),
        color = "lightblue"
    ) +
    scale_fill_viridis_c(
        name = "ANI (%)",
        option = "viridis"
    ) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    # coord_fixed() +
    theme(
        legend.position = "right",
        axis.title = element_blank()
    ) -> mbb_ani_gg
# mbb_ani_gg

mbb_ani_x <- axis_canvas(
    mbb_ani_gg,
    axis = "x"
) +
    geom_segment(
        data = segment(mbb_ani_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    )

mbb_ani_y <- axis_canvas(
    mbb_ani_gg,
    axis = "y",
    coord_flip = TRUE
) +
    geom_segment(
        data = segment(mbb_ani_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    ) +
    coord_flip()

mbb_ani_gg_x <- insert_xaxis_grob(
    mbb_ani_gg, mbb_ani_x, grid::unit(.2, "null"),
    position = "top"
)

mbb_ani_gg_xy <- insert_yaxis_grob(
    mbb_ani_gg_x, mbb_ani_y, grid::unit(.2, "null"),
    position = "right"
)

mbb_ani_gg_dd <- ggdraw(mbb_ani_gg_xy)
mbb_ani_gg_dd

# ggsave(
#     filename = "processed_data/figures/uba412_mag_ani.png",
#     units = "in", width = 9, height = 6, dpi = 320
# )

# Genome tree ----
# enable %notin% function
`%notin%` <- Negate(`%in%`)

# Load tree ----
tree_geno <-
    ggtree::read.tree(
        # file = "./intermediate_data/uba412_classify/mbb_fasttree.nwk"
        # file = "./intermediate_data/uba412_classify/mbb_fasttree.nwka"
        # file = "./intermediate_data/min_gtdbtk_out/align/manhole_mbb_fasttree.nwka"
        file = "./intermediate_data/min_gtdbtk_out/align/manhole_mbb_fasttree_subtree.nwka"
    )

# Initial visualization
ori_tree_geno <- tree_geno |>
    ggtree() +
    geom_tiplab(align = F)

# Visualize tree
ori_tree_geno_annot <-
    ori_tree_geno$data |>
    mutate(
        label = str_remove(label, ".fna$") |>
            str_remove("_contig") |>
            str_remove("_\\d+_genomic") |>
            str_remove("_genomic") |>
            str_remove(pattern = "_ASM\\d+v\\d") |>
            str_remove(pattern = "_IMG-taxon_\\d+_annotated_assembly") |>
            str_remove_all("'")
    ) |>
    left_join(
        metadata |>
            dplyr::rename(label = "genome_accession") |>
            mutate(
                type_strain = case_when(
                    str_detect(type_strain, "^Ca.") ~ str_replace(type_strain, "^Ca.", "<i>Ca.</i>"),
                    # str_detect(type_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
                    # str_detect(type_strain, "sp002495685") ~ "<i>M. urbanus</i>",
                    str_detect(type_strain, "sp002495685") ~ "<i>M. manholensis</i>",
                    TRUE ~ paste0("<i>", str_split_i(type_strain, " ", 1), " ", str_split_i(type_strain, " ", 2), "</i> ", str_split_i(type_strain, " ", 3))
                )
            ) |>
            mutate(label = str_remove(label, ".fna")),
        by = "label"
    ) |>
    ggtree() +
    # geom_tiplab(mapping = aes(label = type_strain), align = T) +
    geom_text2(
        aes(
            label = as.numeric(label) * 100,
            subset = isTip == FALSE,
        ),
        size = 3,
        vjust = -0.80,
        hjust = 1.1
    ) +
    geom_richtext(
        aes(y = y, x = x, label = type_strain),
        label.color = NA, size = 3.5,
        color = "black", show.legend = FALSE,
        hjust = 0
    ) +
    geom_treescale(x = 0) +
    coord_cartesian(clip = "off", xlim = c(0, 0.6)) +
    # scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme(
        panel.background = element_rect(color = NA, fill = "white"),
        plot.background = element_rect(color = NA, fill = "white")
    )
ori_tree_geno_annot

# ggsave(
#     filename = "processed_data/figures/uba412_mag_tree.png",
#     units = "in", width = 7.5, height = 5, dpi = 320
# )

# Combine AAI and ANI plots with phylogenetic tree ----
## Specify order of genomes based on phylogenetic tree ----
mbb_genome_order <-
    ori_tree_geno$data |>
    mutate(
        label = str_remove(label, ".fna$") |>
            str_remove("_contig") |>
            str_remove("_\\d+_genomic") |>
            str_remove("_genomic") |>
            str_remove(pattern = "_ASM\\d+v\\d") |>
            str_remove(pattern = "_IMG-taxon_\\d+_annotated_assembly") |>
            str_remove_all("'")
    ) |>
    left_join(
        metadata |>
            dplyr::rename(label = "genome_accession") |>
            mutate(
                type_strain = case_when(
                    str_detect(type_strain, "^Ca.") ~ str_replace(type_strain, "^Ca.", "<i>Ca.</i>"),
                    str_detect(type_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
                    TRUE ~ paste0("<i>", str_split_i(type_strain, " ", 1), " ", str_split_i(type_strain, " ", 2), "</i> ", str_split_i(type_strain, " ", 3))
                )
            ) |>
            mutate(label = str_remove(label, ".fna")),
        by = "label"
    ) |>
    filter(isTip == TRUE) |>
    arrange(y) |>
    # _$type_strain
    select(y, type_strain)
mbb_genome_order |> str()

## Merge AAI and ANI data ----
aai_ani_combined_df <-
    bind_rows(
        ezaai_clean |>
            rename(value = "AAI") |>
            select(query, reference, value, query_strain, reference_strain) |>
            mutate(type = "AAI"),
        fastani_clean |>
            rename(value = "ANI") |>
            select(query, reference, value, query_strain, reference_strain) |>
            mutate(type = "ANI")
    ) |>
    merge(
        mbb_genome_order |>
            rename(reference_strain = "type_strain"),
        by = "reference_strain"
    ) |>
    mutate(
        # i = match(query, mcl_genomes),
        i = match(query_strain, mbb_genome_order$type_strain),
        # j = match(reference, mcl_genomes),
        j = match(reference_strain, mbb_genome_order$type_strain),
        value = case_when(
            type == "ANI" & i < j ~ value,
            type == "AAI" & i > j ~ value,
            type == "ANI" & query_strain != reference_strain & i == j ~ value,
            type == "AAI" & query_strain != reference_strain & i == j ~ value,
            # i == j ~ 100,
            query_strain == reference_strain ~ 100,
            TRUE ~ NA_real_
            # TRUE ~ value
        )
    ) |>
    # mutate_at(
    #     c("query_strain", "reference_strain"),
    #     ~ str_remove(., " ")
    # ) |>
    mutate_at(
        c("query_strain", "reference_strain"),
        ~ case_when(
            str_detect(., "AW") ~ paste0("<span style='color:#CC0000'>", ., "</span>"),
            str_detect(., "sp00") ~ paste0("<span style='color:#CC0000'>", ., "</span>"),
            str_detect(., "<i>Ca.</i>") ~ .,
            TRUE ~ paste0(., "<sup>T</sup>")
        )
    ) |>
    mutate_at(
        c("query_strain", "reference_strain"),
        ~ case_when(
            str_detect(., "endosym") ~ .,
            str_detect(., "sp00") ~ .,
            str_detect(., "filiformis") ~ .,
            str_detect(., "oralis") ~ .,
            str_detect(., "cuticularis") ~ .,
            str_detect(., "curvatus") ~ .,
            str_detect(., "woesei") ~ .,
            str_detect(., "gottschalkii") ~ .,
            str_detect(., "acididurans") ~ .,
            TRUE ~ paste0("**", ., "**")
        )
    ) |>
    mutate_at(
        c("query_strain", "reference_strain"),
        ~if_else(
            str_detect(., "sp00"),
            # "<span style='color:#CC0000'><i>M. urbanus</i></span>",
            "<span style='color:#CC0000'><i>M. manholensis</i></span>",
            .
        )
    ) |>
    filter(!(str_detect(reference_strain, "formicicum"))) |>
    filter(!(str_detect(query_strain, "formicicum"))) |>
    filter(!is.na(value))
# aai_ani_combined_df |> view()
# aai_ani_combined_df |> str()

## Visualize AAI + ANI plot ----
mbb_ani_aai_gg <-
    ggplot(
        data = aai_ani_combined_df,
        mapping = aes(
            x = reorder(query_strain, i),
            y = reorder(reference_strain, j)
            # y = as.factor(y)
        )
    ) +
    geom_tile(
        data = aai_ani_combined_df |>
            filter(type == "AAI"),
        mapping = aes(fill = value)
    ) +
    geom_text(
        data = aai_ani_combined_df |>
            filter(type == "AAI") |>
            mutate(
                aai_lab = case_when(
                    value == 100 ~ "100",
                    value != 100 & round(value, 0) == 100 ~ ">99",
                    TRUE ~ as.character(round(value, 0))
                )
            ),
        mapping = aes(label = aai_lab),
        color = "black"
    ) +
    scale_fill_distiller(
        name = "AAI (%)",
        palette = "Reds",
        limits = c(60, 100),
        # guide = guide_colorbar(position = "bottom")
        guide = guide_colorbar(position = "right")
    ) +
    # guides(fill = guide_legend(position = "bottom")) +
    ggnewscale::new_scale_fill() +
    geom_tile(
        data = aai_ani_combined_df |>
            filter(type == "ANI"),
        mapping = aes(fill = value)
    ) +
    geom_text(
        data = aai_ani_combined_df |>
            filter(type == "ANI") |>
            mutate(
                ani_lab = case_when(
                    value == 100 ~ "100",
                    value != 100 & round(value, 0) == 100 ~ ">99",
                    TRUE ~ as.character(round(value, 0))
                )
            ),
        mapping = aes(label = ani_lab),
        color = "black"
    ) +
    scale_fill_distiller(
        name = "ANI (%)",
        palette = "Blues",
        limits = c(70, 100),
        guide = guide_colorbar(position = "top")
        # guide = guide_colorbar(position = "left")
    ) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    theme(
        axis.text.x = element_markdown(size = 10, angle = 30),
        axis.text.y = element_markdown(size = 12),
        axis.title = element_blank()
    )
mbb_ani_aai_gg
# ggsave(
#     filename = "processed_data/figures/manhole_mbb_ani_aai.png",
#     units = "in", width = 12, height = 6, dpi = 320
# )

# Visualize for the combined plot ----
## Visualize genome tree ----
ori_tree_geno_df <-
    ori_tree_geno$data |>
    mutate(
        label = str_remove(label, ".fna$") |>
            str_remove("_contig") |>
            str_remove("_\\d+_genomic") |>
            str_remove("_genomic") |>
            str_remove(pattern = "_ASM\\d+v\\d") |>
            str_remove(pattern = "_IMG-taxon_\\d+_annotated_assembly") |>
            str_remove_all("'")
    ) |>
    left_join(
        metadata |>
            dplyr::rename(label = "genome_accession") |>
            mutate(
                type_strain = case_when(
                    str_detect(type_strain, "^Ca.") ~ str_replace(type_strain, "^Ca.", "<i>Ca.</i>"),
                    str_detect(type_strain, "sp002495685") ~ "<i>M</i>. sp002495685",
                    TRUE ~ paste0("<i>", str_split_i(type_strain, " ", 1), " ", str_split_i(type_strain, " ", 2), "</i> ", str_split_i(type_strain, " ", 3))
                )
            ) |>
            mutate(label = str_remove(label, ".fna")),
        by = "label"
    ) |>
    mutate(
        type_strain = case_when(
            str_detect(type_strain, "AW") ~ paste0("<span style='color:#CC0000'>", type_strain, "</span>"),
            str_detect(type_strain, "sp00") ~ paste0("<span style='color:#CC0000'>", type_strain, "</span>"),
            str_detect(type_strain, "<i>Ca.</i>") ~ type_strain,
            TRUE ~ paste0(type_strain, "<sup>T</sup>")
        ),
        type_strain = case_when(
            str_detect(type_strain, "endosym") ~ type_strain,
            str_detect(type_strain, "sp00") ~ type_strain,
            str_detect(type_strain, "filiformis") ~ type_strain,
            str_detect(type_strain, "oralis") ~ type_strain,
            str_detect(type_strain, "cuticularis") ~ type_strain,
            str_detect(type_strain, "curvatus") ~ type_strain,
            str_detect(type_strain, "woesei") ~ type_strain,
            str_detect(type_strain, "gottschalkii") ~ type_strain,
            str_detect(type_strain, "acididurans") ~ type_strain,
            TRUE ~ paste0("**", type_strain, "**")
        ),
        type_strain = if_else(
            str_detect(type_strain, "sp00"),
            # "<span style='color:#CC0000'><i>M. urbanus</i></span>",
            "<span style='color:#CC0000'><i>M. manholensis</i></span>",
            type_strain
        )
    )
    # view()
ori_tree_geno_annot <-
    ori_tree_geno_df |> 
    ggtree() +
    geom_tiplab(mapping = aes(label = type_strain), as_ylab = TRUE) +
    geom_text2(
        aes(
            label = as.numeric(label) * 100,
            subset = isTip == FALSE & node != 40,
        ),
        size = 3,
        vjust = -0.80,
        hjust = 1.1
    ) +
    geom_text2(
        aes(
            label = as.numeric(label) * 100,
            subset = isTip == FALSE & node == 40,
        ),
        size = 3,
        vjust = 1.5,
        hjust = 1.1
    ) +
    geom_segment(
        data = ori_tree_geno_df |> filter(isTip == TRUE),
        mapping = aes(
            x = x,
            xend = 0.55,
        ),
        lty = "dotted"
    ) +
    geom_nodepoint(
        mapping = aes(
            fill = as.numeric(label) * 100,
            subset = as.numeric(label) >= 0
        ),
        shape = 21,
        size = 1
    ) +
    geom_richtext(
        data = ori_tree_geno_df |> filter(isTip == TRUE),
        mapping = aes(y = y, label = type_strain),
        x = 0.59,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
        size = 3.5,
        show.legend = FALSE,
        hjust = 1
    ) +
    geom_treescale(x = 0.03, y = 16) +
    coord_cartesian(clip = "off", xlim = c(0, 0.565)) +
    scale_fill_viridis_c(option = "viridis") +
    labs(fill = "SH-like support") +
    theme(
        panel.background = element_rect(color = NA, fill = "white"),
        plot.background = element_rect(color = NA, fill = "white"),
        legend.position = c(0.2, 0.95),
        legend.direction = "horizontal",
        legend.title.position = "top",
        legend.box.background = element_blank(),
        legend.key.size = unit(15, "pt"),
        legend.title = element_text(size = 10)
    )
ori_tree_geno_annot
# ori_tree_geno_annot$data |> view()
# ori_tree_geno_annot$data |> str()

genome_order <- 
    ori_tree_geno_df |> 
    filter(isTip == TRUE) |> 
    select(type_strain, y) |> 
    arrange(y) |> 
    _$type_strain
genome_order

## Visualize AAI + ANI plot ----
ani_aai_size <- 2.5 
mbb_ani_aai_gg <-
    ggplot(
        data = aai_ani_combined_df,
        mapping = aes(
            x = reorder(query_strain, i),
            y = reorder(reference_strain, j)
            # y = as.factor(y)
        )
    ) +
    geom_tile(
        data = aai_ani_combined_df |>
            filter(type == "AAI") |> 
            mutate(
                i = match(query_strain, genome_order),
                j = match(reference_strain, genome_order)
            ),
        mapping = aes(fill = value)
    ) +
    geom_text(
        data = aai_ani_combined_df |>
            filter(type == "AAI") |>
            mutate(
                i = match(query_strain, genome_order),
                j = match(reference_strain, genome_order),
                aai_lab = case_when(
                    value == 100 ~ "100",
                    value != 100 & round(value, 0) == 100 ~ ">99",
                    TRUE ~ as.character(round(value, 0))
                )
            ),
        mapping = aes(label = aai_lab),
        color = "black",
        size = ani_aai_size
    ) +
    scale_fill_distiller(
        name = "AAI (%)",
        palette = "Reds",
        limits = c(60, 100),
        # guide = guide_colorbar(position = "bottom")
        guide = guide_colorbar(position = "right")
    ) +
    # guides(fill = guide_legend(position = "bottom")) +
    ggnewscale::new_scale_fill() +
    geom_tile(
        data = aai_ani_combined_df |>
            filter(type == "ANI") |> 
            mutate(
                i = match(query_strain, genome_order),
                j = match(reference_strain, genome_order)
            ),
        mapping = aes(fill = value)
    ) +
    geom_text(
        data = aai_ani_combined_df |>
            filter(type == "ANI") |>
            mutate(
                i = match(query_strain, genome_order),
                j = match(reference_strain, genome_order),
                ani_lab = case_when(
                    value == 100 ~ "100",
                    value != 100 & round(value, 0) == 100 ~ ">99",
                    TRUE ~ as.character(round(value, 0))
                )
            ),
        mapping = aes(label = ani_lab),
        color = "black",
        size = ani_aai_size
    ) +
    scale_fill_distiller(
        name = "ANI (%)",
        palette = "Blues",
        limits = c(70, 100),
        guide = guide_colorbar(position = "top")
        # guide = guide_colorbar(position = "left")
    ) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    theme(
        axis.text.x = element_markdown(size = 8, angle = 30, hjust = 1, color = "black"),
        axis.text.y = element_markdown(size = 12),
        panel.background = element_rect(color = line_col),
        axis.title = element_blank()
    )
mbb_ani_aai_gg
# ggsave(
#     filename = "processed_data/figures/manhole_mbb_ani_aai.png",
#     units = "in", width = 12, height = 6, dpi = 320
# )


# Combine tree and AAI + ANI plot ----
phylo_gg <- ggarrange(
    ori_tree_geno_annot +
        theme(
            # axis.text.y.right = element_markdown(),
            axis.text.y.right = element_blank(),
            plot.margin = margin(0, 0, 0, 0, "pt")
        ),
    mbb_ani_aai_gg +
        theme(
            axis.text.y.left = element_blank(),
            plot.margin = margin(5, 0, 5, 0, "pt")
        ),
    nrow = 1,
    widths = c(0.45, 0.55),
    align = "h"
)
phylo_gg

# ggsave(
#     filename = "processed_data/figures/full_phylo_fig_v2.png",
#     units = "in", width = 10, height = 5.5,
#     dpi = 640
# )

# combined_gg_ch4_od <- readRDS(file="./processed_data/figures/combined_gg_ch4_od.rds")
# combined_gg_ch4_od 

# blank_plot <- 
#     ggplot() +
#     theme_void() +
#     theme(
#         # plot.background=element_rect(color="white"),
#         panel.background=element_rect(color="white", fill="white"),
#         # panel.background=element_blank(),
#         plot.background=element_blank()
#     )
# blank_plot

# ggarrange(
#     ggarrange(
#         blank_plot, phylo_gg, blank_plot, 
#         nrow=1, widths=c(0.1,0.8,0.1),
#         labels=c("", "A","")
#     ), 
#     combined_gg_ch4_od,
#     ncol=1
# )

ch4_gg_list <- readRDS(file="./processed_data/figures/ch4_gg_list.rds")
# ch4_gg_list 

ggarrange(
    ggarrange(
        phylo_gg, 
        ggarrange(
            ch4_gg_list[[1]], 
            ch4_gg_list[[2]],
            ncol = 1,
            labels=c("B", "C")
        ),
        nrow=1, widths=c(0.81,0.19),
        labels=c("A", "")
    ), 
    ggarrange(
        ch4_gg_list[[3]], 
        ch4_gg_list[[4]],
        ch4_gg_list[[5]], 
        ch4_gg_list[[6]],
        ch4_gg_list[[7]],
        nrow = 1, widths=c(rep(0.75,4),1),
        labels=c("D", "E", "F", "G", "H")
    ),
    ncol=1, heights=c(0.65,0.35)
)
# 
# ggsave(
#     filename = "processed_data/figures/fig5.png",
#     units = "in", width = 20, height = 12,
#     dpi = 640
# )
ggsave(
    filename = "processed_data/figures/fig5_v2.png",
    units = "in", width = 12, height = 8, dpi = 640
)


# Load tree ----
mcr_tree_geno <-
    ggtree::read.tree(
        file = "./intermediate_data/uba412_classify/McrBDCGA_ms_tree.nwka"
    )

# Initial visualization
mcr_ori_tree_geno <- mcr_tree_geno |>
    ggtree() +
    geom_tiplab(align = F)

# Visualize tree
mcr_ori_tree_geno_annot <-
    mcr_ori_tree_geno$data |>
    mutate(
        label = str_remove(label, "_mcrBDC*GA_concatenated") |>
            str_remove("_mcrBDC*GA-RC_concatenated") |>
            str_remove("_mcrBDCGA-RC_CDS_mcrB") |>
            str_remove("_McrBDCGA_concatenated") |>
            str_replace_all("_", " ") |>
            str_remove_all("'"),
        label = if_else(label == "bin004", "M. sp002495685", label),
        type_strain = case_when(
            str_detect(label, "^Ca.") ~ str_replace(label, "^Ca.", "<i>Ca.</i>"),
            str_detect(label, "sp002495685") ~ "<i>M</i>. sp002495685",
            isTip == FALSE ~ NA,
            TRUE ~ paste0("<i>", str_split_i(label, " ", 1), ". ", str_split_i(label, " ", 2), "</i> ", str_split_i(label, " ", 3))
        ),
        type_strain = if_else(
            str_detect(type_strain, "SA|GRAZ|sp002495685"),
            type_strain,
            paste0(type_strain, "<sup>T</sup>")
        )
    ) |>
    ggtree() +
    # geom_tiplab(mapping = aes(label = type_strain), align = F) +
    geom_text2(
        aes(
            label = as.numeric(label) * 100,
            subset = isTip == FALSE,
        ),
        size = 3,
        vjust = -0.80,
        hjust = 1.1
    ) +
    geom_richtext(
        aes(y = y, x = x, label = type_strain),
        label.color = NA, size = 3.5,
        color = "black", show.legend = FALSE,
        hjust = -0.02
    ) +
    geom_treescale(x = 0, y = 0) +
    coord_cartesian(clip = "off", xlim = c(0, 0.52)) +
    theme(
        panel.background = element_rect(color = NA, fill = "white"),
        plot.background = element_rect(color = NA, fill = "white")
    )
mcr_ori_tree_geno_annot

# ggsave(
#     filename = "processed_data/figures/uba412_mag_mcr_tree.png",
#     units = "in", width = 7.5, height = 5.5, dpi = 320
# )

# COG analysis ----
## Load data ----
eggnog_out_list <- list()
strains <- c("AW0005", "AW0008", "AW0009")
for (i in 1:length(strains)) {
    eggnog_out_list[[i]] <-
        read_delim(
            file = paste0("./intermediate_data/", strains[i], "_kb_emap_output/", strains[i], "_kb_emap_out.emapper.annotations"),
            delim = "\t",
            skip = 4
        ) |>
        head(-3)
}
eggnog_out_list[[1]] |> str()
# eggnog_out_list[[1]] |> View()

eggnog_out_list[[4]] <-
    read_delim(
        file = "./intermediate_data/WWM1085_emap_output/WWM1085_kb_emap_out.emapper.annotations",
        delim = "\t",
        skip = 4
    ) |>
    head(-3)

eggnog_out_list[[5]] <-
    read_delim(
        file = "./intermediate_data/PS_emap_out.emapper.annotations",
        delim = "\t",
        skip = 4
    ) |>
    head(-3)

## Load annotation data ----
cog_annot <-
    read_delim(
        file = "./intermediate_data/cog-20.def.tab",
        col_names = c("COG", "COG_category", "description", "abbreviation", "pathway", "num", "id")
    )
cog_annot |> head()

## Clean data ----
eggnog_out <-
    do.call(
        rbind,
        eggnog_out_list
    ) |>
    mutate(
        strain = str_split_i(`#query`, "_", 1)
    )
eggnog_out |> head()
# eggnog_out |> View()
# eggnog_out$strain |> unique()

# Save table
# xlsx::write.xlsx(
#     eggnog_out,
#     file = "./processed_data/summary_tables/eggnog_total_11062025.xlsx"
# )

## Analyze gene presence across four strains ----
eggnog_out2 <-
    eggnog_out |>
    select(-evalue, -score) |>
    pivot_wider(
        names_from = "strain",
        values_from = "#query"
    ) |>
    # mutate_at(c("AW0005", "AW0008", "AW0009", "WWM1085", "MsmPS"), as.character) |>
    mutate_at(c(unique(eggnog_out$strain)), as.character) |>
    mutate(
        io_aw5 = if_else(str_detect(AW0005, "_") == TRUE, 1, 0),
        io_aw8 = if_else(str_detect(AW0008, "_") == TRUE, 1, 0),
        io_aw9 = if_else(str_detect(AW0009, "_") == TRUE, 1, 0),
        io_wwm = if_else(str_detect(WWM1085, "_") == TRUE, 1, 0),
        io_ps = if_else(str_detect(MsmPS, "_") == TRUE, 1, 0),
        n_genome = io_aw5 + io_aw8 + io_aw9 + io_wwm + io_ps
    ) |>
    # summarize(
    #     n_genome = sum(n_genome, na.rm = TRUE),
    #     .by = c(
    #         "seed_ortholog", "eggNOG_OGs", "max_annot_lvl", "COG_category",
    #         "Description", "Preferred_name", "GOs", "KEGG_ko", "KEGG_Pathway",
    #         "KEGG_Module", "KEGG_Reaction", "KEGG_rclass", "BRITE", "KEGG_TC",
    #         "CAZy", "BiGG_Reaction", "PFAMs"
    #     )
    # ) |>
    mutate(
        aw_unique = if_else(n_genome + io_wwm == 3, "Yes", "No"),
        wwm_unique = if_else(n_genome == 1 & io_wwm == 1, "Yes", "No"),
        aw5_absent = if_else(n_genome + io_aw5 == 3, "Yes", "No"),
        aw8_absent = if_else(n_genome + io_aw8 == 3, "Yes", "No"),
        aw9_absent = if_else(n_genome + io_aw9 == 3, "Yes", "No"),
        ps_absent = if_else(n_genome + io_ps == 3, "Yes", "No")
    ) |>
    select(!contains("io_"))
eggnog_out2 |> str()
# eggnog_out2 |> View()

# Save table
# xlsx::write.xlsx(
#     eggnog_out2,
#     file = "./processed_data/summary_tables/eggnog_total2_11062025.xlsx"
# )

## Summarize data ----
eggnog_clean <-
    eggnog_out |>
    mutate(
        strain = str_split_i(`#query`, "_", 1)
    ) |>
    summarize(
        n = n(),
        .by = c("strain", "COG_category")
    ) |>
    mutate(category = str_split(COG_category, "")) |>
    # one row per letter
    unnest(category) |>
    select(strain, category, n) |>
    summarize(
        n = sum(n, na.rm = TRUE),
        .by = c("strain", "category")
    )
eggnog_clean

# Save table
# xlsx::write.xlsx(
#     eggnog_clean,
#     file = "./processed_data/summary_tables/eggnog_clean_summary_11062025.xlsx"
# )

# Create a matrix ----
eggnog_mat <-
    eggnog_clean |>
    pivot_wider(
        values_from = "n",
        names_from = "category"
    ) |>
    column_to_rownames(var = "strain") |>
    as.matrix()
eggnog_mat |> head()
# eggnog_mat |> View()

# Save as table
# xlsx::write.xlsx(
#     t(eggnog_mat),
#     file = "./processed_data/summary_tables/eggnog_cog_summary_11062025.xlsx"
# )

# Analyze using Chi-square
chisq_res <- chisq.test(eggnog_mat)
print(chisq_res)
