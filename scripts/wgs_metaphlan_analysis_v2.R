# Script header ----
# Programmed by: Kairi Tanaka
# Programmed to: Analyze the biobakery outputs
# Programmed on: June 28th, 2025
# Last modified by: Kairi Tanaka
# Last modified to: Adjust code for wastewater community health project
# Last modified on: 08-19-2025

# Set working directory ----
setwd("~/Documents/LyuLab/sewage_methanogen")

# Load packages ----
packages <- c(
    "tidyverse",
    "ggpubr",
    "ggtext",
    "cowplot",
    "ggh4x",
    "phyloseq",
    "openxlsx",
    "microbiomeMarker",
    "patchwork"
)

lapply(
    packages,
    library,
    character.only = TRUE
)

# Set directories
meta_dir <- "../wastewater_community_health/raw_data/metadata/metadata_v2_04282025.xlsx"
# mpa_dir <- "./intermediate_data/biobakery/profiles/merged_mpa_profiles_relab.tsv"
mpa_abs_dir <- "./intermediate_data/merged_profiles/merged_mpa_table_count.tsv"
gtdb_dir <- "./intermediate_data/merged_profiles/merged_gtdb_table_relab.tsv"

# Define custom functions ----
ps2df_tax <- function(ps_obj) {
    otu_table(ps_obj) |>
        data.frame() |>
        rownames_to_column(var = "Tax") |>
        pivot_longer(
            cols = where(is.numeric),
            names_to = "SampleID",
            values_to = "Abundance"
        ) |>
        merge(
            sample_data(ps_obj) |>
                data.frame() |>
                rownames_to_column(var = "SampleID"),
            by = "SampleID"
        )
}

# Set theme for visualization ----
theme_set(
    theme_cowplot() +
        theme(
            plot.background = element_rect(fill = "white"),
            legend.background = element_rect(fill = "white"),
            legend.text = element_markdown(),
            legend.title = element_markdown(),
            legend.justification = "center"
        )
)

# Load data ----
# Metadata
metadata <-
    xlsx::read.xlsx(
        file = meta_dir,
        sheetIndex = 1
    ) |>
    mutate(
        Community3 = if_else(Community2 == "Elderly", Community2, "Non-Elderly")
    )
# metadata |> View()

# Metaphlan count format
mpa_abs_out <-
    read_delim(
        file = mpa_abs_dir,
        delim = "	"
    )
mpa_abs_out |> str()
# mpa_abs_out |> view()

# Specify taxonmic levels in data ----
tax_levels <- c(
    "Kingdom", "Phylum", "Class", "Order",
    "Family", "Genus", "Species", "SGB"
)

# Clean data ----
# Clean MPA count results
mpa_abs_clean <-
    mpa_abs_out |>
    filter(str_detect(clade_name, "t__")) |>
    data.frame() |>
    separate(
        col = clade_name,
        into = tax_levels,
        sep = "\\|"
    ) |>
    mutate_if(
        is.character,
        .funs = function(x) {
            str_remove(string = x, pattern = "\\w{1}__")
        }
    )
# mpa_abs_clean |> View()
# Save as table
# write.table(
#     mpa_abs_clean,
#     file = "./processed_data/summary_tables/metaphlan_abs_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Create a tidy format data
mpa_abs_long <-
    mpa_abs_clean |>
    pivot_longer(
        cols = is.numeric,
        names_to = "filename",
        values_to = "count"
    ) |>
    mutate(
        filename = str_remove(filename, ".\\d_profiled$") |> str_remove("CCHF.")
    ) |>
    merge(
        metadata |>
            mutate(
                filename = str_split_i(SampleID, "_", i = 3)
            ),
        by = "filename"
    ) |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species))
# mpa_abs_long |> View()

# Save as table
# write.table(
#     mpa_abs_long,
#     file = "./processed_data/summary_tables/tidy_metaphlan_abs_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Metaphlan GTDB format
gtdb_out <-
    read_delim(
        file = gtdb_dir,
        delim = "	",
        skip = 1
    )
gtdb_out |> str()

tax_levels <- c(
    "Kingdom", "Phylum", "Class", "Order",
    "Family", "Genus", "Species"
)

# Clean data ----
# Clean GTDB results
gtdb_clean <-
    gtdb_out |>
    t() |>
    `colnames<-`(gtdb_out$clade_name) |>
    data.frame() |>
    select(
        # contains("s_") & !contains("t_")
        contains("s__")
    ) |>
    t() |>
    data.frame() |>
    mutate_at(
        vars(contains("Unknown")),
        as.numeric
    ) |>
    separate(
        col = clade_name,
        into = tax_levels,
        sep = "\\;"
    ) |>
    mutate_if(
        is.character,
        .funs = function(x) {
            str_remove(string = x, pattern = "\\w{1}__")
        }
    ) |>
    mutate_at(vars(contains("_gtdb")), as.numeric)
# gtdb_clean |> View()
# Save as table
# write.table(
#     gtdb_clean,
#     file = "./processed_data/summary_tables/metaphlan_gtdb_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Create a tidy format data
gtdb_long <-
    gtdb_clean |>
    pivot_longer(
        cols = is.numeric,
        names_to = "filename",
        values_to = "rel_ab"
    ) |>
    mutate(
        filename = str_remove(filename, ".\\d_gtdb$") |> str_remove("CCHF.")
    ) |>
    merge(
        metadata |>
            mutate(
                filename = str_split_i(SampleID, "_", i = 3)
            ),
        by = "filename"
    ) |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species))
# gtdb_long |> View()

# Save as table
# write.table(
#     gtdb_long,
#     file = "./processed_data/summary_tables/tidy_metaphlan_gtdb_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Sanity check ----
options(vsc.dev.args = list(width = 800, height = 800))

# Save a summary table of taxa relative abundance

# Initiate a list to hold data
tax_summ_list <- list()

# Summarize data via for loop
# for (i in 1:length(tax_levels)) {
#     tax_summ_list[[i]] <- gtdb_long |>
#         mutate(
#             longKingdom = Kingdom,
#             longPhylum = paste0(Kingdom, "; ", Phylum),
#             longClass = paste0(Kingdom, "; ", Phylum, "; ", Class),
#             longOrder = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order),
#             longFamily = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family),
#             longGenus = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus),
#             longSpecies = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus, "; ", Species),
#             # longSGB = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus, "; ", Species, "; ", SGB)
#         ) |>
#         # select(!Kingdom:SGB) |>
#         select(!Kingdom:Species) |>
#         rename_at(vars(starts_with("long")), ~ str_remove(., "long")) |>
#         summarize(
#             sum_rel_ab = sum(rel_ab, na.rm = TRUE),
#             .by = c((tax_levels[i]), SampleID)
#         ) |>
#         pivot_wider(
#             names_from = "SampleID",
#             values_from = "sum_rel_ab"
#         )
# }

# Save as xlsx file
# for (i in 1:length(tax_levels)) {
#     if (i == 1) {
#         write.xlsx(
#             tax_summ_list[[i]],
#             file = "processed_data/summary_tables/metaphlan_tax_summed_rel_ab.xlsx",
#             sheetName = tax_levels[i],
#             append = FALSE
#         )
#     } else {
#         write.xlsx(
#             tax_summ_list[[i]],
#             file = "processed_data/summary_tables/metaphlan_tax_summed_rel_ab.xlsx",
#             sheetName = tax_levels[i],
#             append = FALSE
#         )
#     }
# }

# Calculate the total relative abundance of methanogens across samples
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    # filter(grepl("Methanobrevibacter", Genus)) |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    summary()
# view()

# Calculate the total relative abundance of hydrogenotrophic methanogens
# gtdb_long |>
#     filter(Family %in% c("Methanobacteriaceae", "Methanospirillaceae")) |>
#     filter(Genus != "Methanosphaera") |>
#     filter(rel_ab > 0) |>
#     # summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()

# Calculate the total relative abundance of non-hydrogenotrophic methanogens
`%notin%` <- Negate(`%in%`)
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     filter(Family %notin% c("Methanobacteriaceae", "Methanospirillaceae") | Genus == "Methanosphaera") |>
#     filter(rel_ab > 0) |>
#     # summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()

# Calculate the total relative abundance of Methanobrevibacter across samples
# gtdb_long |>
#     mutate(Genus = if_else(Genus == "UBA", "Methanobrevibacter", Genus)) |>
#     filter(grepl("Methanobrevibacter", Genus)) |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     filter(SiteID != "EN20") |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()

# Calculate the total relative abundance of each methanogen species across samples
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     filter(rel_ab > 0) |>
#     select(filename, Species, rel_ab) |>
#     view()
# 
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     filter(rel_ab > 0) |>
#     # summarize(mean = mean(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
#     summarize(mean = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
#     view()
# 
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     filter(rel_ab > 0) |>
#     summarize(mean = mean(rel_ab, na.rm = TRUE), .by = c(Genus, Species)) |>
#     view()
# 
# # Calculate the total relative abundance of M. smithii across samples
# gtdb_long |>
#     filter(Species == "Methanobrevibacter_A smithii") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# # summary()
# 
# # Calculate the total relative abundance of M. intestini across samples
# gtdb_long |>
#     filter(Species == "Methanobrevibacter_A smithii_A") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     filter(SiteID != "EN20") |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# # summary()
# 
# # Calculate the total relative abundance of M. arboriphilus across samples
# gtdb_long |>
#     filter(Species == "Methanobrevibacter_C arboriphilus_A") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# # summary()
# 
# # Calculate the total relative abundance of M. arboriphilus across samples
# gtdb_long |>
#     filter(Genus == "UBA412") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# # summary()
# 
# # Calculate the total relative abundance of M. soehngenii across samples
# gtdb_long |>
#     filter(Species == "Methanothrix soehngenii") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# 
# # Calculate the total relative abundance of M. lacunae across samples
# gtdb_long |>
#     filter(Species == "Methanospirillum lacunae") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     filter(SiteID %in% c("EN20", "EN22", "EN16", "EN17")) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# 
# # Calculate the total relative abundance of M. stadmanae across samples
# gtdb_long |>
#     filter(Species == "Methanosphaera stadtmanae") |>
#     filter(rel_ab > 0) |>
#     summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
#     # filter(SiteID %in% c("EN20", "EN22", "EN16", "EN17")) |>
#     summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE), n = n(), se = sd / sqrt(n())) |>
#     view()
# # summary()

# Visualize Methanobacteriales ----
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     group_by(filename) |>
#     mutate(
#         total = sum(rel_ab, na.rm = TRUE),
#         relab_norm100 = if_else(total > 0, (rel_ab / total) * 100, 0)
#     ) |>
#     ungroup() |>
#     select(-total) |>
#     mutate(
#         Species = case_when(
#             Order != "Methanobacteriales" ~ "Other orders",
#             Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
#             Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
#             Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
#             str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
#             str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
#             TRUE ~ Species
#         ),
#         Species = case_when(
#             str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
#             Species == "Other orders" ~ Species,
#             TRUE ~ paste0("<i>", Species, "</i>")
#         ),
#         sort = case_when(
#             str_detect(Species, "Methanobrevibacter") ~ 1,
#             str_detect(Species, "Methanosphaera") ~ 2,
#             str_detect(Species, "Methanobacterium") ~ 3,
#             TRUE ~ 4
#         )
#     ) |>
#     summarize(
#         relab_norm100 = sum(relab_norm100, na.rm = TRUE),
#         # sort = sum(sort*relab_norm100, na.rm = TRUE),
#         .by = c("filename", "Species", "Community3", "sort")
#     ) |>
#     # summarize(relab_norm100 = sum(relab_norm100, na.rm = TRUE), .by = c("filename", "Species", "Community3")) |>
#     filter(relab_norm100 > 0) |>
#     ggplot(
#         mapping = aes(
#             x = reorder(filename, sort),
#             # y = rel_ab,
#             y = relab_norm100,
#             fill = reorder(Species, sort)
#         )
#     ) +
#     geom_col(color = "black") +
#     labs(x = "", y = "Relative abundance (%)", fill = "<i>Methanobacteriales</i> spp.") +
#     scale_fill_manual(values = c(RColorBrewer::brewer.pal(10, "Paired"), "grey55")) +
#     scale_y_continuous(expand = expansion(mult = c(0, 0))) +
#     theme(
#         plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
#         # axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 10))
#         axis.text.x = element_blank()
#     )

# ggsave(filename = "processed_data/figures/methanobacteriales_abund.png", units = "in", width = 8, height = 6, dpi = 320)

# Visualize archaeal populations ----
# gtdb_long |>
#     filter(Kingdom == "Archaea") |>
#     group_by(filename) |>
#     mutate(
#         total = sum(rel_ab, na.rm = TRUE),
#         relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
#     ) |>
#     ungroup() |>
#     select(-total) |>
#     mutate(
#         Species = case_when(
#             # Order != "Methanobacteriales" ~ "Other orders",
#             Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
#             Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
#             Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
#             str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
#             str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
#             TRUE ~ Species
#         ),
#         Species = case_when(
#             str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
#             Species == "Other orders" ~ Species,
#             TRUE ~ paste0("<i>", Species, "</i>")
#         ),
#         sort = case_when(
#             str_detect(Species, "Methanobrevibacter") ~ 1,
#             str_detect(Species, "Methanosphaera") ~ 2,
#             str_detect(Species, "Methanobacterium") ~ 3,
#             TRUE ~ 4
#         )
#     ) |>
#     summarize(
#         relab_norm100 = sum(relab_norm100, na.rm = TRUE),
#         # sort = sum(sort*relab_norm100, na.rm = TRUE),
#         .by = c("filename", "Species", "Community3", "sort")
#     ) |>
#     # summarize(relab_norm100 = sum(relab_norm100, na.rm = TRUE), .by = c("filename", "Species", "Community3")) |>
#     filter(relab_norm100 > 0) |>
#     ggplot(
#         mapping = aes(
#             x = reorder(filename, sort),
#             # y = rel_ab,
#             y = relab_norm100,
#             fill = reorder(Species, sort)
#         )
#     ) +
#     geom_col(color = "black") +
#     labs(x = "", y = "Relative abundance (%)", fill = "<i>Archaea</i>") +
#     # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
#     scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
#     scale_y_continuous(expand = expansion(mult = c(0, 0))) +
#     theme(
#         plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
#         # axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 10))
#         axis.text.x = element_blank()
#     )
# 
# ggsave(filename = "processed_data/figures/archaeal_abund.png", units = "in", width = 8, height = 6, dpi = 320)

# Calculate distances and herarchical cluster ----
library(ggdendro)
# Create a abundance matrix
gtdb_mat <- gtdb_long |>
    filter(Kingdom == "Archaea") |>
    group_by(SiteID) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    filter(total != 0) |>
    # view()
    select(-total) |>
    select(SiteID, Species, relab_norm100) |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        .by = c(SiteID, Species)
    ) |>
    pivot_wider(
        names_from = "Species",
        values_from = "relab_norm100"
    ) |>
    column_to_rownames(var = "SiteID") |>
    as.matrix()
# gtdb_mat |> view()
# gtdb_mat |> dim()

gtdb_dendro <- hclust(
    dist(gtdb_mat, method = "maximum"),
    method = "average"
) |>
    as.dendrogram()
gtdb_dd <- dendro_data(gtdb_dendro)
gtdb_dd_order <- gtdb_dd$labels$label
# gtdb_dd_order

# Create a subset data with archaea only ----
gtdb_arch_df <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    mutate(
        Species = case_when(
            # Order != "Methanobacteriales" ~ "Other orders",
            Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanosphaera stadtmanae" ~ "**Methanosphaera stadtmanae**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        Genus = case_when(
            str_detect(Species, "Methanobrevibacter") ~ "Methanobrevibacter",
            str_detect(Species, "Methanosphaera") ~ "Methanosphaera",
            str_detect(Species, "Methanobacterium") ~ "Methanobacterium",
            TRUE ~ Genus
        ),
        # sort = case_when(
        #     str_detect(Species, "Methanobrevibacter") ~ 1,
        #     str_detect(Species, "Methanosphaera") ~ 2,
        #     str_detect(Species, "Methanobacterium") ~ 3,
        #     TRUE ~ 4
        # ),
        Family = factor(
            Family,
            levels = c(
                "Methanobacteriaceae",
                "Methanospirillaceae",
                "Methanotrichaceae",
                "Methanosarcinaceae"
            )
        ),
        Genus = factor(
            Genus,
            levels = c(
                "Methanobrevibacter",
                "Methanobacterium",
                "Methanosphaera",
                "Methanospirillum",
                "Methanothrix",
                "Methanomethylovorans",
                "Methanosarcina"
            )
        ),
        Species = factor(
            Species,
            levels = c(
                "<i>Methanosarcina vacuolata</i>",
                "<i>Methanosarcina spelaei</i>",
                "<i>Methanomethylovorans hollandica</i>",
                "<i>Methanothrix</i> sp018052825",
                "<i>Methanothrix</i> sp017994055",
                "<i>Methanothrix soehngenii</i>",
                "<i>Methanospirillum hungatei</i>",
                "<i>Methanospirillum</i> sp012729995",
                "<i>Methanospirillum lacunae</i>",
                "<i>Methanosphaera</i> sp900322125",
                "<i>**Methanosphaera stadtmanae**</i>",
                # "<i>Methanosphaera stadtmanae</i>",
                "<i>Methanobacterium lacus</i>",
                "<i>Methanobacterium</i> sp002498385",
                "<i>Methanobacterium formicicum</i>",
                "<i>Methanobacterium congolense</i>",
                "<i>Methanobrevibacter arboriphilus</i>",
                "<i>Methanobrevibacter</i> sp002495685",
                "<i>**Methanobrevibacter intestini**</i>",
                "<i>**Methanobrevibacter smithii**</i>"
            )
        ),
        i = match(SiteID, gtdb_dd_order) |> as.numeric()
    )
# gtdb_arch_df |> view()

## Normalize to 100% within archaea ----
gtdb_arch_df_norm100 <-
    gtdb_arch_df |>
    group_by(SiteID) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    select(-total)
gtdb_arch_df_norm100

# Assign unique colors to each archaeal species
gtdb_arch_df |>
    distinct(Genus, Species) |>
    summarize(n_species = n(), .by = Genus)

arch_spp <- gtdb_arch_df |>
    distinct(Species) |>
    arrange(Species) |>
    _$Species

arch_colors <- c(
    RColorBrewer::brewer.pal(3, "Greys"),
    RColorBrewer::brewer.pal(4, "PuRd")[2:4],
    RColorBrewer::brewer.pal(3, "Greens"),
    RColorBrewer::brewer.pal(4, "BuPu")[c(3, 4)],
    RColorBrewer::brewer.pal(5, "Oranges")[2:5],
    RColorBrewer::brewer.pal(5, "Blues")[2:5]
)

arch_col_names <- setNames(arch_colors, arch_spp)

# Create a stratified legend for the barplot
arch_fam <- gtdb_arch_df$Family |> unique()
arch_legend <- gtdb_arch_df |>
    distinct(Family, Genus, Species) |>
    ggplot(mapping = aes(y = Species, group = Species)) +
    # annotate("text", x = 1, y = 1, label = arch_fam[i], fontface = "italic") +
    geom_point(
        mapping = aes(x = 0.5, fill = Species),
        position = position_dodge(width = 0.9),
        shape = 22,
        size = 5
    ) +
    geom_richtext(
        mapping = aes(x = 0.6, label = Species),
        position = position_dodge(width = 0.9),
        hjust = 0,
        label.color = NA
    ) +
    # facet_grid2(
    # rows = vars(Genus),
    ggforce::facet_col(
        ~Family,
        space = "free",
        scales = "free"
    ) +
    scale_fill_manual(values = c(arch_col_names)) +
    # scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
    xlim(0.4, 2) +
    theme_void() +
    theme(
        plot.background = element_rect(fill = "white"),
        panel.background = element_rect(fill = "white"),
        strip.text = element_markdown(face = "italic", size = 12, hjust = 0),
        legend.position = "none"
    )
arch_legend

# Visualize barplot ----
gtdb_arc_bar <-
    gtdb_arch_df_norm100 |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        # sort = sum(sort*relab_norm100, na.rm = TRUE),
        .by = c("SiteID", "Species", "i")
    ) |>
    # view()
    filter(relab_norm100 > 0) |>
    # view()
    ggplot(
        mapping = aes(
            # x = reorder(filename, sort),
            # x = reorder(filename, i),
            x = reorder(SiteID, i),
            # y = rel_ab,
            y = relab_norm100,
            fill = reorder(Species, desc(Species)),
            # fill = Species
        )
    ) +
    geom_col(color = "black") +
    # geom_col(color = "black", width = 0.5, just = 1) +
    # labs(x = "Sample", y = "Relative abundance (%)", fill = "<i>Archaea</i>") +
    labs(x = "Sample", y = "Normalized relative abundance (%)") +
    # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
    # scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
    scale_fill_manual(values = c(arch_col_names)) +
    # scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0)),
        sec.axis = dup_axis()
    ) +
    theme(
        plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 5)),
        # axis.text.x = element_blank()
        legend.position = "none",
        axis.line.y.right = element_line(color = "white"),
        axis.ticks.y.right = element_line(color = "white"),
        axis.text.y.right = element_text(color = "white"),
        axis.title.y.right = element_text(color = "white")
    )
gtdb_arc_bar

## Create another stacked bar plot with unnormalized relative abundance ----
# gtdb_arc_bar_over <-
#     gtdb_arch_df |>
#     filter(rel_ab > 0) |>
#     # view()
#     ggplot(
#         mapping = aes(
#             # x = reorder(filename, sort),
#             # x = reorder(filename, i),
#             x = reorder(SiteID, i),
#             # y = rel_ab,
#             y = rel_ab,
#             fill = reorder(Species, desc(Species)),
#             # fill = Species
#         )
#     ) +
#     # geom_col(color = "black") +
#     geom_col(color = "black", width = 0.5, just = 0.15) +
#     labs(x = "Sample", y = "Relative abundance (%)", fill = "<i>Archaea</i>") +
#     # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
#     # scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
#     scale_fill_manual(values = c(arch_col_names)) +
#     scale_y_continuous(
#         expand = expansion(mult = c(0, 0)),
#         sec.axis = dup_axis(),
#         limits = c(0, 2)
#     ) +
#     theme(
#         plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
#         axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 5)),
#         axis.line.y.left = element_blank(),
#         axis.text.y.left = element_blank(),
#         axis.text.x.bottom = element_blank(),
#         axis.title.x.bottom = element_blank(),
#         axis.title.y.left = element_blank(),
#         axis.ticks.y.left = element_blank(),
#         # axis.text.x = element_blank()
#         legend.position = "none",
#         panel.background = element_blank(),
#         plot.background = element_blank()
#     )
# gtdb_arc_bar_over

## Overlay the two bars -----
library(cowplot)
# arch_bars <- cowplot::align_plots(
#     gtdb_arc_bar,
#     gtdb_arc_bar_over,
#     align = "hv",
#     axis = "tblr"
# )
# 
# gtdb_arc_bar2 <- ggdraw(arch_bars[[1]]) + draw_plot(arch_bars[[2]])
# gtdb_arc_bar2

# Set up colors for archaeome clusters ----
# cluster_cols <- 
#     c(
#         "1" = RColorBrewer::brewer.pal(n = 5, "Set2")[1], 
#         "2" = RColorBrewer::brewer.pal(n = 5, "Set2")[2], 
#         "3" = RColorBrewer::brewer.pal(n = 5, "Set2")[3], 
#         "4" = RColorBrewer::brewer.pal(n = 5, "Set2")[4], 
#         "5" = RColorBrewer::brewer.pal(n = 5, "Set2")[5], 
#         "NA" = "black"
#     )

# Draw dendrogram ----
# gtdb_dd_x <- axis_canvas(
#     # ggdraw(arch_bars[[1]]),
#     gtdb_arc_bar,
#     axis = "x"
# ) +
#     geom_segment(
#         data = segment(gtdb_dd) |>
#             mutate(
#                 cluster = case_when(
#                         x <= 4 ~ "1",
#                         x > 4 & x <= 8 & yend < 66 ~ "2",
#                         x > 8 & x <= 14 & yend < 66 ~ "3",
#                         x > 14 & x <= 20 & yend < 27 ~ "4",
#                         x > 20 & yend < 24 ~ "5",
#                         TRUE ~ "NA"
#                     ) |>
#                     as.factor()
#             ),
#         mapping = aes(x = x, y = y, xend = xend, yend = yend, color = cluster),
#         size = 1
#     ) +
#     scale_color_manual(values = cluster_cols)
# gtdb_dd_x
# gtdb_dd_x <- axis_canvas(
#     ggdraw(arch_bars[[1]]),
#     gtdb_dd,
#     axis = "x"
# )
# gtdb_gg_x <- insert_xaxis_grob(
#     gtdb_arc_bar, gtdb_dd_x, grid::unit(.2, "null"),
#     position = "top"
# )
# 
# gtdb_archaeome <- ggdraw(gtdb_gg_x)
# gtdb_archaeome
gtdb_dd_x <- axis_canvas(
    gtdb_arc_bar,
    axis = "x"
) +
    geom_segment(
        data = segment(gtdb_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    )

gtdb_gg_x <- insert_xaxis_grob(
    gtdb_arc_bar, gtdb_dd_x, grid::unit(.2, "null"),
    position = "top"
)

gtdb_archaeome <- ggdraw(gtdb_gg_x)
gtdb_archaeome


# Combine with legend
ggarrange(
    gtdb_archaeome,
    ggarrange(
        ggplot() +
            geom_blank(),
        arch_legend,
        ggplot() +
            geom_blank(),
        ncol = 1,
        heights = c(0.1, 1, 0.1)
    ),
    ncol = 2,
    widths = c(2.3, 1)
)
# ggsave(filename = "processed_data/figures/archaeal_abund_dd.png", units = "in", width = 11, height = 6, dpi = 320, bg = "white")
# ggsave(gtdb_archaeome, filename = "processed_data/figures/archaeal_abund_dd.png", units = "in", width = 10, height = 6, dpi = 320)

gtdb_arc_vio_un <-
    gtdb_arch_df |>
    # Specify sample clusters
    mutate(
        cluster = case_when(
            SiteID %in% c("EN20", "EN22", "EN16", "EN17") ~ 1,
            SiteID %in% c("GN25", "GN26", "CN11", "GN27") ~ 2,
            SiteID %in% c("BN7", "BN6", "GN24", "BN10", "AN4", "AN5") ~ 3,
            SiteID %in% c("BN8", "JN36", "GN29", "GN28", "CN13", "CN14") ~ 4,
            TRUE ~ 5,
        )
    ) |> 
    filter(rel_ab > 0) |>
    ggplot(
        mapping = aes(
            y = Species,
            x = rel_ab
        )
    ) +
    # geom_violin(
    #     mapping = aes(color = reorder(Species, desc(Species))),
    #     fill = NA,
    #     width = 1.5
    # ) +
    geom_boxplot(
        mapping = aes(fill = reorder(Species, desc(Species))),
        color = "black",
        # fill = NA,
        width = 0.6,
        alpha = 0.5,
        box.linewidth = 1,
        whisker.linewidth = 1,
        outliers = FALSE
        # notch = TRUE
    ) +
    scale_fill_manual(values = c(arch_col_names)) +
    # ggnewscale::new_scale_fill() +
    geom_point(
        mapping = aes(fill = reorder(Species, desc(Species))),
        # mapping = aes(fill = as.factor(cluster)),
        color = "black",
        shape = 21,
        size = 2,
        alpha = 0.75,
        position = position_jitter(height = 0.2)
    ) +
    # scale_fill_manual(values = cluster_cols) +
    labs(x = "Relative abundance (%)") +
    ggforce::facet_col(
        ~Family,
        space = "free",
        scales = "free_y"
    ) +
    # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
    # scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
    scale_color_manual(values = c(arch_col_names)) +
    scale_x_continuous(transform = "log10", expand = expansion(mult = c(0.1, 0.1))) +
    annotation_logticks(sides = "b") +
    theme(
        # plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
        axis.text.y = element_markdown(size = 12, margin = margin(r = 5)),
        axis.title.y = element_blank(),
        # axis.text.x = element_blank()
        strip.background = element_blank(),
        strip.text = element_markdown(face = "italic", size = 12, hjust = 0.5),
        legend.position = "none"
        # legend.position = "top"
    )
gtdb_arc_vio_un
# ggsave(gtdb_arc_vio_un, filename = "processed_data/figures/archaeal_abund_violin.png", units = "in", width = 10, height = 6, dpi = 320)

ggarrange(
    arch_legend,
    gtdb_arc_vio_un + theme(axis.text.y = element_blank(), strip.text = element_blank()),
    align = "h"
)

# Combine plots ----
# Combine with legend
ggarrange(
    ggarrange(
        ggplot() +
            geom_blank(),
        ggarrange(
            arch_legend +
                theme(
                    plot.margin = margin(r= -10)
                ),
            gtdb_arc_vio_un +
                theme(
                    axis.text.y = element_blank(),
                    axis.text.x = element_text(size = 10, hjust = 1),
                    strip.text = element_blank(),
                    plot.margin = margin(l = -20, r = 10)
                ),
            nrow = 1,
            align = "h",
            widths = c(1, 1.5)
        ),
        ggplot() +
            geom_blank(),
        ncol = 1,
        heights = c(0.04, 1, 0.02),
        labels = c("A", "")
    ),
    gtdb_archaeome +
        theme(
            plot.margin = margin(l = -20, r=-40)
        ),
    ncol = 2,
    widths = c(1.2,1),
    labels = c("", "B")
) -> arch_abund_full
arch_abund_full
# ggsave(
#     arch_abund_full,
#     filename = "processed_data/figures/archaeal_abund_full.png", 
#     units = "in", width = 15, height = 6.5, dpi = 320, bg = "white"
# )
# ggsave(gtdb_archaeome, filename = "processed_data/figures/archaeal_abund_dd.png", units = "in", width = 10, height = 6, dpi = 320)

# Create a phyloseq object ----
# Create an abundance table
mpa_abs_mat <-
    mpa_abs_long |>
    summarize(
        count = sum(count, na.rm = TRUE),
        .by = c("SampleID", "SGB")
    ) |>
    select(SampleID, SGB, count) |>
    pivot_wider(
        names_from = "SampleID",
        values_from = "count"
    ) |>
    column_to_rownames(var = "SGB") |>
    as.matrix()
gtdb_mat <-
    gtdb_long |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c("SampleID", "Species")
    ) |>
    select(SampleID, Species, rel_ab) |>
    pivot_wider(
        names_from = "SampleID",
        values_from = "rel_ab"
    ) |>
    column_to_rownames(var = "Species") |>
    as.matrix()
# gtdb_mat |> dim()
# gtdb_mat |> View()
# gtdb_long$SampleID |> unique()

# Prepare the annotation parts
meta_clean <-
    metadata |>
    # filter(SampleID %in% unique(gtdb_long$SampleID)) |>
    filter(SampleID %in% unique(mpa_abs_long$SampleID)) |>
    filter(Covid != "NA") |>
    column_to_rownames(var = "SampleID") |> 
    # Specify sample clusters
    mutate(
        cluster = case_when(
            SiteID %in% c("EN20", "EN22", "EN16", "EN17") ~ 1,
            SiteID %in% c("GN25", "GN26", "CN11", "GN27") ~ 2,
            SiteID %in% c("BN7", "BN6", "GN24", "BN10", "AN4", "AN5") ~ 3,
            SiteID %in% c("BN8", "JN36", "GN29", "GN28", "CN13", "CN14") ~ 4,
            TRUE ~ 5,
        ),
        cluster = as.character(cluster)
    )
# meta_clean |> dim()
# meta_clean |> View()
# saveRDS(meta_clean, file = "raw_data/metadata/meta_clean.rds")

## Create a taxa table ----
mpa_abs_tax_df <-
    mpa_abs_long |>
    select("Kingdom":"SGB") |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species)) |>
    distinct(SGB, .keep_all = TRUE) |>
    mutate(SGB_rowname = SGB) |>
    column_to_rownames(var = "SGB_rowname") |>
    as.matrix()
# View(mpa_abs_tax_df)
gtdb_tax_df <-
    gtdb_long |>
    select("Kingdom":"Species") |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species)) |>
    distinct(Species, .keep_all = TRUE) |>
    mutate(sp_rowname = Species) |>
    column_to_rownames(var = "sp_rowname") |>
    as.matrix()
# View(gtdb_tax_df)

## Combine into a phyloseq object ----
ps <- phyloseq(
    otu_table(mpa_abs_mat, taxa_are_rows = TRUE),
    # otu_table(gtdb_mat, taxa_are_rows = TRUE),
    sample_data(meta_clean),
    tax_table(mpa_abs_tax_df)
    # tax_table(gtdb_tax_df)
)
ps
# Save as rds
# saveRDS(
#     ps,
#     file = "./intermediate_data/phyloseq/ps_mtgx_mpa_gtdb_relab.rds"
# )
# Save as rds
# saveRDS(
#     ps,
#     file = "./intermediate_data/phyloseq/ps_mtgx_mpa_abs.rds"
# )
# ps <- readRDS(file = "./intermediate_data/phyloseq/ps_mtgx_mpa_abs.rds")

# Restrict to archaeal species
ps <- subset_taxa(ps, Kingdom == "Archaea")
# ps |>
#     tax_table() |>
#     view()

# Remove samples with zero methanogens
ps <- prune_samples(sample_sums(ps) > 0, ps)

# Analyze alpha diversity ----
alpha_df <-
    phyloseq::estimate_richness(
        ps,
        measures = c("Observed", "Shannon", "InvSimpson")
        # measures = c("Shannon", "InvSimpson")
    ) |>
    data.frame() |>
    # rownames_to_column(var = "sampleID")
    merge(
        meta_clean,
        by = "row.names"
    )

# Tidy data frame
alpha_long <-
    alpha_df |>
    pivot_longer(
        cols = c("Observed", "Shannon", "InvSimpson"),
        # cols = c("Shannon", "InvSimpson"),
        names_to = "measure",
        values_to = "value"
    ) |>
    mutate(
        measure = factor(
            measure,
            levels = c("Observed", "Shannon", "InvSimpson"),
            labels = c("Observed", "Shannon", "Inverse Simpson")
        )
    )
# alpha_long |> View()

## Visualize ----
alpha_long |>
    # mutate(
    #     Site = str_remove(Site, "Site ") |>
    #         factor(levels = c("1", "2", "3", "5", "7", "9", "10"))
    # ) |>
    mutate(cluster = as.factor(cluster)) |> 
    ggplot(
        mapping = aes(
            x = cluster,
            y = value,
            fill = cluster,
            group = cluster
        )
    ) +
    geom_boxplot(
        position = position_dodge(width = 0.75),
        outliers = FALSE,
        color = "black"
    ) +
    geom_point(
        position = position_jitterdodge(
            dodge.width = 0.75,
            jitter.width = 0.25
        ),
        size = 2.5,
        shape = 21,
        alpha = 0.55,
        color = "black"
    ) +
    geom_pwc(
        method = "wilcox_test",
        label = "p.adj.signif",
        p.adjust.method = "BH",
        hide.ns = TRUE,
        step.increase = 0.05,
        vjust = 0.8,
        label.size = 5
    ) +
    facet_wrap2(
        ~measure,
        scales = "free_y",
        axes = TRUE
    ) +
    labs(
        x = "Cluster",
        y = "Diversity index",
        fill = "Medium"
    ) +
    scale_fill_brewer(palette = "Set2") +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
    theme(
        strip.background = element_blank(),
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"),
        legend.position = "none"
    ) -> arch_alpha_div
arch_alpha_div

# saveRDS(arch_alpha_div, file = "processed_data/figures/arch_alpha_div_gg.png")

# ggsave(
#     arch_alpha_div,
#     filename = "./processed_data/figures/arch_alpha_div_gg.png",
#     width = 6,
#     height = 4,
#     units = "in",
#     dpi = 320
# )


# Filtering ----
## Per chamber relative abundance filtering ----
filt_list <- list()
filts <- seq(from = 0, to = 0.2, by = 0.01)
for (i in 1:length(filts)) {
    filt_list[[i]] <-
        gtdb_long |>
        filter(
            round(rel_ab, digits = 4) >= filts[i]
        ) |>
        mutate(
            filt_thresh = filts[i]
        ) |>
        # calculate the total relative abundance retained
        summarize(
            total_retained = sum(rel_ab),
            .by = c("SampleID", "filt_thresh")
        )
}

### Visualize ----
retained_gg <-
    do.call(
        rbind,
        filt_list
    ) |>
    ggplot(
        mapping = aes(
            x = filt_thresh,
            y = total_retained
        )
    ) +
    geom_line() +
    geom_point(
        color = "black",
        fill = "white",
        shape = 21,
        alpha = 0.5
    ) +
    facet_wrap2(~SampleID, axes = TRUE) +
    labs(
        y = "Retained taxa abundance (%)",
        x = "Relative abundance filter threshold (%)"
    ) +
    # scale_x_log10() +
    theme_classic() +
    theme(
        axis.text.x = element_text(
            angle = 90
        ),
        axis.title.x = element_text(
            vjust = -0.5
        ),
        strip.background = element_blank()
    )
retained_gg
# plotly::ggplotly(retained_gg)

# Save plot
# ggsave(
#     filename = "./processed_data/figures/retained_gg.png",
#     width = 15,
#     height = 12,
#     units = "in",
#     dpi = 300
# )

# Filter data
filt_taxa <-
    ps |>
    filter_taxa(
        function(x) {
            mean(x) > 0.001
        },
        prune = FALSE
    )
filt_taxa

ps_filt <-
    prune_taxa(filt_taxa, ps) |>
    subset_samples(Covid != "NA")
ps_filt

# saveRDS(
#     ps_filt,
#     file = "./intermediate_data/phyloseq/ps_mtgx_filt.rds"
# )

# Beta diversity ----
# Transform to CLR
# ps_clr <- microbiome::transform(ps, transform = "compositional")
ps_clr <- microbiome::transform(ps, transform = "clr")
# ps_clr |>
#     otu_table() |>
#     view()

# Calculate Bray-Curtis dissimilarity
bc_dist <-
    vegan::vegdist(
        ps_clr |>
            otu_table() |>
            t(),
        # method = "bray"
        method = "euclidean"
    ) 

meta_clean2 <- meta_clean[rownames(sample_data(ps_clr)), ]
nrow(meta_clean2)

## Permanova ----
bray_fit <-
    RRPP::lm.rrpp(
        bc_dist ~ cluster,
        data = meta_clean2,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_perm <-
    anova(
        bray_fit,
        effect.type = "F",
        error = c("Residuals")
    )
bray_perm

bray_null <-
    RRPP::lm.rrpp(
        bc_dist ~ 1,
        data = meta_clean2,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

### test.type = `stdist` Results ----
bray_pw <-
    RRPP::pairwise(
        bray_fit,
        bray_null,
        # groups = meta_clean2$cluster,
        groups = sample_data(ps_clr)$cluster,
        verbose = TRUE
    ) |>
    # summary(show.vectors = TRUE, verbose = TRUE, test.type = "dist") |>
    summary(show.vectors = TRUE, verbose = TRUE, test.type = "stdist") |>
    # summary(show.vectors = TRUE, verbose = TRUE, test.type = "stdist") |>
    _$summary.table |>
    mutate(
        padj = p.adjust(`Pr > d`, method = "BH"),
        sig = case_when(
            padj <= 0.05 & padj > 0.01 ~ "*",
            padj <= 0.01 & padj > 0.005 ~ "**",
            padj <= 0.005 ~ "***",
            TRUE ~ NA
        )
    )
bray_pw
 
#                 d    UCL (95%)        Z Pr > d       padj  sig
# 1:2 0.000000e+00 0.000000e+00 0.0000000 1.0000 1.00000000 <NA>
# 1:3 2.730886e-31 2.610286e-31       NaN 0.0174 0.03480000    *
# 1:4 6.652274e-31 6.177696e-31       NaN 0.0073 0.02433333    *
# 1:5 5.331581e-31 5.309273e-31       NaN 0.0473 0.06612500 <NA>
# 2:3 2.730886e-31 2.610286e-31       NaN 0.0174 0.03480000    *
# 2:4 6.652274e-31 6.177696e-31       NaN 0.0073 0.02433333    *
# 2:5 5.331581e-31 5.309273e-31       NaN 0.0473 0.06612500 <NA>
# 3:4 9.461257e-31 8.844015e-31       NaN 0.0066 0.02433333    *
# 3:5 5.061819e-31 7.091837e-31 0.2906312 0.3956 0.43955556 <NA>
# 4:5 1.158994e-30 1.164608e-30 1.6097473 0.0529 0.06612500 <NA>

## Use PCoA to analyse aitchison distance ----
bray_pcoa <-
    ps_clr |>
    # microbiome::transform(transform = 'rclr') |>
    phyloseq::ordinate(
        method = "PCoA",
        # distance = "bray"
        distance = "euclidean"
    )

taxa_loading <- cor(as.matrix(t(otu_table(ps_clr))), data.frame(bray_pcoa$vectors))
top5_load <- 
    taxa_loading |> 
    data.frame() |> 
    merge(
        tax_table(ps_clr),
        by = "row.names"
    ) |> 
    mutate(
        vector_length = sqrt(Axis.1^2 + Axis.2^2),
        xend = Axis.1 * max(abs(bray_pcoa$vectors[,1])) / max(Axis.1) * 0.6,
        yend = Axis.2 * max(abs(bray_pcoa$vectors[,2])) / max(Axis.2) * 0.6,
        # Species = str_replace(Species, "Methanobrevibacter_A", "Methanobrevibacter"),
        # Species = str_replace(Species, "smithii_A", "intestini"),
        # Species = str_replace(Species, " ", "<br>")
        Species = str_replace(Species, "_", " "),
        Species = if_else(
            SGB == "SGB713",
            str_replace(Species, "smithii", "intestini"),
            Species
        )
    ) |> 
    arrange(desc(vector_length)) |> 
    head(6)
# top5_load |> view()

# Calculate centroids
bray_centroids <- aggregate(
    cbind(Axis.1, Axis.2) ~ cluster,
    data = bray_pcoa$vectors[, 1:3] |>
        merge(
            sample_data(ps_clr),
            by = "row.names"
        ),
    FUN = mean
)

# Add letters for significantly different centroids
# bray_centroids$letter <- c("a", "a", "b", "c", "ab")
bray_centroids$letter <- c("a", "a", "b", "c", "abc")

vec_fontsize <- 3.5

### Visualize ----
bray_pcoa_gg <-
    bray_pcoa$vectors[, 1:3] |>
    merge(
        sample_data(ps_clr),
        by = "row.names"
    ) |>
    mutate(
        cluster = as.factor(cluster)
    ) |>
    ggplot(mapping = aes(x = Axis.1, y = Axis.2)) +
    geom_segment(
        data = top5_load,
        mapping = aes(x = 0, y = 0, xend = xend, yend = yend),
        arrow = arrow(length = unit(0.1, "in")),
        color = "black", 
    ) +
    geom_richtext(
        data = top5_load |> 
            filter(xend > 0 & yend < 0),
        mapping = aes(x = xend + 0.2, y = yend, label = Species),
        color = "black", 
        fontface = "italic",
        size = vec_fontsize,
        hjust = 0,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
    ) +
    geom_richtext(
        data = top5_load |> 
            filter(xend < 0 & yend > 0),
        mapping = aes(x = xend - 0.2, y = yend, label = Species),
        color = "black", 
        fontface = "italic",
        size = vec_fontsize,
        hjust = 1,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
    ) +
    geom_richtext(
        data = top5_load |> 
            filter(xend < 0 & yend < 0),
        mapping = aes(x = xend - 0.2, y = yend, label = Species),
        color = "black", 
        fontface = "italic",
        size = vec_fontsize,
        hjust = 1,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
    ) +
    stat_stars(mapping = aes(color = cluster), geom = "segment") +
    geom_point(mapping = aes(fill = cluster), size = 3, shape = 21) +
    stat_stars(mapping = aes(color = cluster), geom = "point", shape = 16, size = 9, show.legend = FALSE) +
    stat_stars(mapping = aes(color = cluster), fill = "grey33", geom = "point", shape = 21, size = 7, show.legend = FALSE) +
    geom_text(data = bray_centroids[1:4,], mapping = aes(label = letter), color = "white", fontface = "bold", size = 4) +
    geom_text(data = bray_centroids[5,], mapping = aes(label = letter), color = "white", fontface = "bold", size = 2.5) +
    geom_richtext(
        data = top5_load |> 
            filter(xend > 0 & yend > 0),
        mapping = aes(x = xend + 0.2, y = yend, label = Species),
        color = "black", 
        fontface = "italic",
        size = vec_fontsize,
        hjust = 0,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
    ) +
    geom_richtext(
        data = top5_load |> 
            filter(Species == "Methanomethylovorans hollandica"),
        mapping = aes(x = xend - 0.2, y = yend, label = Species),
        color = "black", 
        fontface = "italic",
        size = vec_fontsize,
        hjust = 1,
        label.padding = unit(c(0,0,0,0), "lines"),
        fill = "white",
        label.color = "white",
    ) +
    # scale_y_continuous(sec.axis = dup_axis()) +
    # scale_x_continuous(sec.axis = dup_axis()) +
    scale_y_continuous(sec.axis = dup_axis(), limits = c(-8, 8)) +
    scale_x_continuous(sec.axis = dup_axis(), limits = c(-15, 15)) +
    scale_fill_brewer(palette = "Set2") +
    scale_color_brewer(palette = "Set2") +
    labs(
        x = paste0("PC1 (Variance explained: ", round(bray_pcoa$values$Relative_eig[1] * 100, 2), "%)"),
        y = paste0("PC2 (Variance explained: ", round(bray_pcoa$values$Relative_eig[2] * 100, 2), "%)"),
        fill = "Cluster",
        color = "Cluster"
    ) +
    theme(
        legend.position = "inside",
        # legend.justification = c(0.9, 0.9),
        legend.justification = c(0.9, 0.2),
        legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
        legend.background = element_rect(color = "black"),
        axis.title.y.right = element_blank(),
        axis.title.x.top = element_blank(),
        axis.text.y.right = element_blank(),
        axis.text.x.top = element_blank()
    )
bray_pcoa_gg

# Save plot
# ggsave(
#     filename = "processed_data/figures/arch_bray_pcoa_gg_v2.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

# Combine diversity data ----
ggarrange(
    arch_abund_full,
    ggarrange(
        arch_alpha_div,
        bray_pcoa_gg,
        nrow = 1,
        widths = c(0.5, 0.5),
        labels = c("C", "D")
    ),
    ncol = 1,
    heights = c(0.6, 0.4)
)

# ggsave(
#     filename = "processed_data/figures/arch_div_fig.png",
#     units = "in", width = 15, height = 12, dpi = 320
# )

# ggsave(
#     filename = "processed_data/figures/arch_div_fig_v5.png",
#     units = "in", width = 15, height = 6, dpi = 640
# )

# Analyze HUMAnN output for CBAH ----
## Load data ----
# genefam <- read.delim(file = "intermediate_data/humann_out/humann_combined_named_genefamilies_cpm.tsv")
# saveRDS(genefam, file = "intermediate_data/humann_out/genefam_cpm.rds")
genefam <- readRDS(file = "intermediate_data/humann_out/genefam_cpm.rds")
# view(head(genefam, 10))

## Clean data ----
genefam_clean <-
    genefam |>
    rename(genefam = 1) |>
    filter(genefam != "UNMAPPED") |>
    separate(
        col = "genefam",
        into = c("Uniref", "Genename"),
        sep = ":"
    ) |>
    pivot_longer(
        cols = -c(Uniref, Genename),
        names_to = "SampleID",
        values_to = "cpm"
    ) |>
    filter(str_detect(Genename, "bile|choloyl")) |>
    mutate(
        SampleID = str_remove(SampleID, "_merged_Abundance.RPKs") |>
            str_replace_all("\\.", "-") |>
            str_remove("-\\d")
    )
# view(genefam_clean)
# saveRDS(genefam_clean, file = "intermediate_data/humann_out/cbah_genefam_clean_cpm.rds")
genefam_clean <- readRDS(file = "intermediate_data/humann_out/cbah_genefam_clean_cpm.rds")

## Subset data ----
genefam_clean_unclass <-
    genefam_clean |>
    # filter(str_detect(Genename, "unclassified")) |>
    mutate(filename = str_remove(SampleID, "CCHF-"))
# view(genefam_clean_unclass)
# saveRDS(genefam_clean_unclass, file = "intermediate_data/humann_out/cbah_genefam_clean_unclassified_cpm.rds")
genefam_clean_unclass <- readRDS(file = "intermediate_data/humann_out/cbah_genefam_clean_unclassified_cpm.rds")

## Merge with MPA-GTDB data ----
genefam_gtdb <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb)
# saveRDS(genefam_gtdb, file = "intermediate_data/humann_out/cbah_genefam_gtdb_merged.rds")

genefam_gtdb_fam <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c("filename", "Family")
    ) |>
    rename(Species = Family) |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb_fam)

## Extract family names ----
arch_fam_br <-
    genefam_gtdb_fam |>
    distinct(Species) |>
    mutate(
        Species = if_else(
            Species == "Methanobacteriaceae",
            paste0("<i>**", Species, "**</i>"),
            paste0("<i>", Species, "</i>")
        )
    ) |>
    _$Species
arch_fam_br

## Set fill colors ----
arch_spp_br <- gtdb_arch_df |>
    distinct(Species) |>
    arrange(Species) |>
    # mutate(Species = str_replace_all(Species, " ", "<br>")) |>
    mutate(
        Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "intestini"),
            str_remove_all(Species, "\\**"),
            Species
        )
    ) |>
    _$Species
arch_spp_br

arch_fam_spp <- c(arch_fam_br, arch_spp_br)

arch_fam_spp_colors <- c(
    "dodgerblue",
    "green",
    "grey",
    "magenta",
    RColorBrewer::brewer.pal(3, "Greys"),
    RColorBrewer::brewer.pal(4, "PuRd")[2:4],
    RColorBrewer::brewer.pal(3, "Greens"),
    RColorBrewer::brewer.pal(4, "BuPu")[c(3, 4)],
    RColorBrewer::brewer.pal(5, "Oranges")[2:5],
    RColorBrewer::brewer.pal(5, "Blues")[2:5]
)

arch_col_names <- setNames(arch_fam_spp_colors, arch_fam_spp)


## Visualize data ----
library(ggpmisc)
genefam_gtdb |>
    rbind(genefam_gtdb_fam) |>
    mutate(
        Species = case_when(
            Species == "Methanobrevibacter_A smithii_A" ~ "Methanobrevibacter intestini",
            # Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacteriaceae" ~ "**Methanobacteriaceae**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        # Species = str_replace_all(Species, " ", "<br>"),
        # Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "ceae"),
            Species,
            str_replace_all(Species, "Methano\\w+", "M.")
        ),
        Species = factor(
            Species,
            levels = c(
                # "<i>**Methanobrevibacter<br>smithii**</i>",
                # "<i>**Methanobrevibacter<br>intestini**</i>",
                # "<i>Methanobrevibacter</i><br>sp002495685",
                # "<i>Methanobrevibacter<br>arboriphilus</i>",
                # "<i>Methanobacterium<br>congolense</i>",
                # "<i>Methanobacterium<br>formicicum</i>",
                # "<i>Methanobacterium</i><br>sp002498385",
                # "<i>Methanobacterium<br>lacus</i>",
                # "<i>Methanosphaera<br>stadtmanae</i>",
                # "<i>Methanosphaera</i><br>sp900322125",
                # "<i>Methanospirillum<br>lacunae</i>",
                # "<i>Methanospirillum</i><br>sp012729995",
                # "<i>Methanospirillum<br>hungatei</i>",
                # "<i>Methanothrix<br>soehngenii</i>",
                # "<i>Methanothrix</i><br>sp017994055",
                # "<i>Methanothrix</i><br>sp018052825",
                # "<i>Methanomethylovorans<br>hollandica</i>",
                # "<i>Methanosarcina<br>spelaei</i>",
                # "<i>Methanosarcina<br>vacuolata</i>"
                "<i>**Methanobacteriaceae**</i>",
                "<i>Methanospirillaceae</i>",
                "<i>Methanotrichaceae</i>",
                "<i>Methanosarcinaceae</i>",
                "<i>**M. smithii**</i>",
                "<i>M. intestini</i>",
                "<i>M.</i> sp002495685",
                "<i>M. arboriphilus</i>",
                "<i>M. congolense</i>",
                "<i>M. formicicum</i>",
                "<i>M.</i> sp002498385",
                "<i>M. lacus</i>",
                "<i>M. stadtmanae</i>",
                "<i>M.</i> sp900322125",
                "<i>M. lacunae</i>",
                "<i>M.</i> sp012729995",
                "<i>M. hungatei</i>",
                "<i>M. soehngenii</i>",
                "<i>M.</i> sp017994055",
                "<i>M.</i> sp018052825",
                "<i>M. hollandica</i>",
                "<i>M. spelaei</i>",
                "<i>M. vacuolata</i>"
            )
        ),
    ) |>
    filter(rel_ab > 0 & cpm > 0) |>
    filter(!(str_detect(Genename, "Mobile"))) |>
    filter(!(str_detect(Genename, "mobile"))) |>
    filter(str_detect(Genename, "hydrolase")) |>
    filter(!(str_detect(Species, "sp002498385"))) |>
    filter(!(str_detect(Species, "lacus"))) |>
    filter(!(str_detect(Species, "sp900322125"))) |>
    filter(!(str_detect(Species, "lacunae"))) |>
    filter(!(str_detect(Species, "sp018052825"))) |>
    filter(!(str_detect(Species, "spelaei"))) |>
    filter(!(str_detect(Species, "vacuolata"))) |>
    # filter(str_detect(Species, "Methanobrevibacter")) |>
    # filter(str_detect(Species, "Methanothrix")) |>
    filter(Species %in% c(
        "<i>**Methanobacteriaceae**</i>",
        "<i>Methanotrichaceae</i>",
        "<i>Methanospirillaceae</i>",
        "<i>Methanosarcinaceae</i>",
        "<i>**M. smithii**</i>",
        "<i>M. soehngenii</i>",
        "<i>M. hungatei</i>",
        "<i>M. hollandica</i>"
    )) |> 
    summarize(
        # cpm = mean(cpm, na.rm = TRUE),
        cpm = sum(cpm, na.rm = TRUE),
        .by = c(filename, Species, rel_ab)
    ) |>
    # view()
    ggplot(
        mapping = aes(
            x = (rel_ab / 100) * 1e6,
            # x = rel_ab,
            y = cpm
        )
    ) +
    stat_poly_line(
        color = "black",
        se = FALSE,
        n.min = 5
    ) +
    geom_point(
        mapping = aes(fill = Species),
        shape = 21,
        alpha = 0.7
    ) +
    stat_poly_eq(use_label(c("eq")), label.x = 0.1, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("R2")), label.x = 0.1, label.y = 0.8, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("p")), label.x = 0.85, label.y = 0.75, size = 3, n.min = 5) +
    labs(x = "Methanogen (CPM)", y = "CBAH (CPM)") +
    scale_fill_manual(values = c(arch_col_names)) +
    scale_x_continuous(
        transform = "log10",
        # limits = c(0.1, 10000)
    ) +
    scale_y_continuous(
        transform = "log10",
        expand = expansion(mult = c(0.1, .7)),
        # limits = c(0.1, 10)
        # limits = c(0.1, 30)
    ) +
    annotation_logticks(sides = "bl") +
    facet_wrap2(
        ~Species,
        axes = TRUE,
        remove_labels = TRUE,
        ncol = 4
    ) +
    theme(
        legend.position = "none",
        strip.text = element_markdown(size = 10, color = "black", margin = margin(0, 0, 0, 0)),
        strip.background = element_blank(),
        axis.text = element_text(size = 8, margin = margin(0, 0, 0, 0)),
        axis.title = element_text(size = 10)
    )
# facet_grid2(
#     rows = vars(Uniref),
#     cols = vars(Species),
#     scales = "free"
# )
# ggsave(
#     filename = "processed_data/figures/cbah_genefam_gtdb_correlation_wPval_wFam.png",
#     units = "in", width = 7.5, height = 5.5, dpi = 640
# )
ggsave(
    filename = "processed_data/figures/cbah_genefam_gtdb_correlation_wPval_wFam_v2.png",
    units = "in", width = 7.5, height = 3, dpi = 640
)

# OLD SCRIPT ----
## Elderly covid comparisons ----
set.seed(1234)
eld_cov_res <- microbiomeMarker::run_lefse(
    ps_filt,
    group = "Covid",
    # subgroup = "Site", 
    multigrp_strat = TRUE, # enable multi-class mode
    strict = "1", # "1" = all‑against‑all (most stringent)
    kw_cutoff = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff = 4,
    taxa_rank = "Species"
)
eld_cov_res

# Save the results
# saveRDS(
#     eld_cov_res,
#     file = "intermediate_data/lefse_results/version6/mtgx_eld_cov_lefse_results.rds"
# )

### Visualize ----
eld_cov_lefse_res <- eld_cov_res@marker_table |>
    data.frame() |>
    mutate(
        feature = str_remove_all(string = feature, pattern = "\\_[:upper:]{1}")
    ) |>
    # tidyr::separate(
    #     col = feature,
    #     into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
    #     sep = "\\|"
    # ) |>
    # mutate_if(is.character, ~ na_if(., "")) |>
    rownames_to_column(var = "markers") |>
    mutate(
        # Genus = if_else(str_detect(Genus,'^\\W')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus,'')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus, "_$") == T, NA, Genus),
        # Family = if_else(str_detect(Genus,'^\\W')==T,NA,Family),
        # feature = case_when(
        #     is.na(Species) == FALSE ~ paste0("<i>", Species, "</i>"),
        #     is.na(Species) & is.na(Genus) == FALSE ~ paste0("<i>", Genus, "</i> (Genus)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) == FALSE ~ paste0("<i>", Family, "</i> (Family)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) == FALSE ~ paste0("<i>", Order, "</i> (Order)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) == FALSE ~ paste0("<i>", Class, "</i> (Class)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) & is.na(Phylum) == FALSE ~ paste0("<i>", Phylum, "</i> (Phylum)"),
        #     TRUE ~ NA
        # ),
        feature = if_else(
            str_detect(feature, " sp\\d+"),
            paste0("<i>", str_split_i(feature, " ", 1), "</i> ", str_split_i(feature, " ", 2)),
            paste0("<i>", feature, "</i>")
        ),
        markerID = str_extract(markers, "\\d{1,2}$") |> as.numeric(),
        up_down = if_else(
            markerID %in% c(35),
            "Depleted",
            "Enriched"
        ),
        grouping = paste0(up_down, " in ", enrich_group),
        grouping = factor(
            grouping,
            levels = c(
                "Depleted in Negative",
                "Enriched in Negative",
                "Depleted in Positive",
                "Enriched in Positive"
            )
        )
    )
# eld_cov_lefse_res |> View()

eld_cov_lefse_gg <-
    eld_cov_lefse_res |>
    ggplot(mapping = aes(x = ef_lda, y = reorder(feature, -markerID))) +
    # geom_col(color = "black") +
    geom_col(
        mapping = aes(fill = enrich_group),
        color = "black"
    ) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    # scale_fill_manual(values = c(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[1], rep(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[2], times = 2))) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "LDA score", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(hjust = 1),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.19, "lines"),
        legend.position = "right"
    )
eld_cov_lefse_gg

eld_cov_lefse_res |>
    ggplot(mapping = aes(x = -log10(padj), y = reorder(feature, -markerID), fill = enrich_group)) +
    geom_point(size = 2, color = "white", shape = 24, show.legend = FALSE) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(
        limits = c(0, 4),
        expand = expansion(mult = c(0, 0.1)),
        sec.axis = dup_axis()
    ) +
    # scale_fill_manual(values = viridis::inferno(n = 3, begin = 0.1, end = 0.9)) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "-log<sub>10</sub>(p<sub>adj</sub>)", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(),
        axis.title.y = element_blank(),
        # axis.text.y.left = element_blank(),
        axis.text.y.left = ggtext::element_markdown(),
        axis.title.x.top = ggtext::element_markdown(),
        axis.text.x.bottom = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.line.x.bottom = element_blank(),
        axis.title.x.bottom = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.22, "lines"),
        plot.background = element_blank(),
        panel.background = element_blank(),
        legend.position = "none"
    ) -> fig4_p
fig4_p
# fig4_p2 <- fig4_p + add_logticks(side = "t", data = data.frame(x = NA, enrich_group = "Negative"))

aligned_plots <- cowplot::align_plots(eld_cov_lefse_gg, fig4_p, align = "hv", axis = "tblr")
eld_aligned_plots2 <- ggdraw(aligned_plots[[1]]) + draw_plot(aligned_plots[[2]])
eld_aligned_plots2

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_lefse_gg.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

bray_pcoa_gg +
    eld_aligned_plots2 +
    plot_annotation(tag_level = "A") +
    plot_layout(ncol = 2, widths = c(1, 1))
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_ab_gg.png", ,
#     units = "in",
#     width = 12,
#     height = 6,
#     dpi = 320
# )

# Analyze pathobiome ----
ps_patho <- prune_taxa(pathogen_list$pathogen, ps_filt)
ps_patho
# 13 taxa retained (excluded E. coli - 01/07/2026)

# Normalize to 100% ----
ps_patho_100 <-
    ps_patho |>
    transform_sample_counts(
        function(x) {
            x / sum(x) * 100
        }
    )

# Sanity check
ps_patho_100 |>
    otu_table() |>
    colSums()

# Overall abundance ----
patho_abund <-
    ps_patho |>
    ps2df_tax() |>
    summarize(
        sum = sum(Abundance, na.rm = TRUE),
        .by = c("SiteID", "Covid")
    ) |>
    ggplot(
        mapping = aes(
            x = Covid,
            # y = log10(Abundance),
            y = sum,
            # y = log10(sum),
            fill = Covid
        )
    ) +
    stat_summary(
        geom = "errorbar",
        width = 0.5
    ) +
    stat_summary(
        geom = "col",
        color = "black"
    ) +
    geom_point(
        shape = 24,
        size = 3,
        position = position_jitter(width = 0.3),
        alpha = 0.75
    ) +
    stat_pwc(
        method = "wilcoxon",
        y.position = 20,
        tip.length = c(0.25, 0.1)
    ) +
    labs(
        x = "SARS-CoV-2",
        y = "Relative abundance (%)"
    ) +
    scale_fill_manual(values = covid_colors) +
    scale_y_continuous(
        # limit = c(0, 0.8),
        expand = expansion(mult = c(0, 0.1))
    ) +
    theme(legend.position = "none")
patho_abund
# patho_abund <-
#     ps_patho |>
#     ps2df_tax() |>
#     ggplot(
#         mapping = aes(
#             x = Covid,
#             # y = log10(Abundance),
#             y = Abundance,
#             fill = Covid
#         )
#     ) +
#     # geom_point() +
#     stat_summary(
#         geom = "errorbar",
#         width = 0.5
#     ) +
#     stat_summary(
#         geom = "col",
#         color = "black"
#     ) +
#     # stat_pwc(
#     #     method = "wilcoxon",
#     #     y.position = 0,
#     #     tip.length = c(0.035, 0.02)
#     # ) +
#     geom_bracket(
#         xmin = 1,
#         xmax = 2,
#         y.position = 0.9,
#         tip.length = c(0.015, 0.002),
#         label = "≤ 0.0001",
#         color = "black",
#         inherit.aes = FALSE
#     ) +
#     labs(
#         x = "SARS-CoV-2",
#         y = "Relative abundance (%)"
#     ) +
#     scale_fill_manual(values = covid_colors) +
#     scale_y_continuous(
#         # limit = c(0, 0.8),
#         expand = expansion(mult = c(0, 0.1))
#     ) +
#     theme(legend.position = "none")

# Beta diversity ----
# Calculate Bray-Curtis dissimilarity
bc_dist <-
    vegan::vegdist(
        ps_patho |>
            otu_table() |>
            t(),
        method = "bray"
    )

# Permanova
bray_fit <-
    RRPP::lm.rrpp(
        bc_dist ~ Covid / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_perm <-
    anova(
        bray_fit,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
    )
bray_perm
# Covid main effect p = 0.2986

bray_null <-
    RRPP::lm.rrpp(
        bc_dist ~ 1 / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_pw <-
    RRPP::pairwise(
        bray_fit,
        bray_null,
        groups = meta_clean$Covid
    ) |>
    summary(show.vectors = TRUE) |>
    _$summary.table |>
    mutate(
        padj = p.adjust(`Pr > d`, method = "BH"),
        sig = case_when(
            padj <= 0.05 & padj > 0.01 ~ "*",
            padj <= 0.01 & padj > 0.005 ~ "**",
            padj <= 0.005 ~ "***",
            TRUE ~ NA
        )
    )
bray_pw
# p = 0.0319 with E. coli
# p = 0.2946 without E. coli

bray_pcoa <-
    ps_patho |>
    # microbiome::transform(transform = 'rclr') |>
    phyloseq::ordinate(
        method = "PCoA",
        distance = "bray"
    )

# Calculate centroids
bray_centroids <- aggregate(
    cbind(Axis.1, Axis.2) ~ Covid,
    data = bray_pcoa$vectors[, 1:4] |>
        merge(
            sample_data(ps_filt),
            by = "row.names"
        ),
    FUN = mean
)

# Add letters for significantly different centroids
# bray_centroids$letter <- c("a", "b") # with E. coli
bray_centroids$letter <- c("a", "a") # without E. coli


options(vsc.dev.args = list(width = 600, height = 600))

### Visualize ----
bray_pcoa_gg <-
    bray_pcoa$vectors[, 1:4] |>
    merge(
        sample_data(ps_patho),
        by = "row.names"
    ) |>
    ggplot(mapping = aes(x = Axis.1, y = Axis.2)) +
    stat_stars(mapping = aes(color = Covid), geom = "segment") +
    geom_point(mapping = aes(fill = Covid), size = 3, shape = 24) +
    stat_stars(mapping = aes(color = Covid), geom = "point", shape = 16, size = 9, show.legend = FALSE) +
    stat_stars(mapping = aes(color = Covid), fill = "grey33", geom = "point", shape = 21, size = 7, show.legend = FALSE) +
    geom_text(data = bray_centroids, mapping = aes(label = letter), color = "white", fontface = "bold", size = 5) +
    scale_y_continuous(sec.axis = dup_axis()) +
    scale_x_continuous(sec.axis = dup_axis()) +
    scale_fill_manual(values = covid_colors) +
    scale_color_manual(values = covid_colors) +
    labs(
        x = paste0("PC1 (Variance explained: ", round(bray_pcoa$values$Relative_eig[1] * 100, 2), "%)"),
        y = paste0("PC2 (Variance explained: ", round(bray_pcoa$values$Relative_eig[2] * 100, 2), "%)"),
        fill = "SARS-CoV-2",
        color = "SARS-CoV-2"
    ) +
    theme(
        legend.position = "inside",
        legend.justification = c(0.5, 0.9),
        legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
        legend.background = element_rect(color = "black"),
        axis.title.y.right = element_blank(),
        axis.title.x.top = element_blank(),
        axis.text.y.right = element_blank(),
        axis.text.x.top = element_blank()
    )
bray_pcoa_gg

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_bray_pcoa_gg_patho.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

## Elderly covid comparisons ----
set.seed(1234)
eld_cov_res <- microbiomeMarker::run_lefse(
    ps_patho_100,
    group = "Covid",
    # subgroup = "Site",
    multigrp_strat = TRUE, # enable multi-class mode
    strict = "1", # "1" = all‑against‑all (most stringent)
    kw_cutoff = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff = 4,
    norm = "CPM",
    taxa_rank = "Species"
)

# Save the results
# saveRDS(
#     eld_cov_res,
#     file = "intermediate_data/lefse_results/version6/mtgx_eld_cov_lefse_results_patho.rds"
# )

### Visualize ----
eld_cov_lefse_res <- eld_cov_res@marker_table |>
    data.frame() |>
    mutate(
        feature = str_remove_all(string = feature, pattern = "\\_[:upper:]{1}")
    ) |>
    # tidyr::separate(
    #     col = feature,
    #     into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
    #     sep = "\\|"
    # ) |>
    # mutate_if(is.character, ~ na_if(., "")) |>
    rownames_to_column(var = "markers") |>
    mutate(
        # Genus = if_else(str_detect(Genus,'^\\W')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus,'')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus, "_$") == T, NA, Genus),
        # Family = if_else(str_detect(Genus,'^\\W')==T,NA,Family),
        # feature = case_when(
        #     is.na(Species) == FALSE ~ paste0("<i>", Species, "</i>"),
        #     is.na(Species) & is.na(Genus) == FALSE ~ paste0("<i>", Genus, "</i> (Genus)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) == FALSE ~ paste0("<i>", Family, "</i> (Family)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) == FALSE ~ paste0("<i>", Order, "</i> (Order)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) == FALSE ~ paste0("<i>", Class, "</i> (Class)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) & is.na(Phylum) == FALSE ~ paste0("<i>", Phylum, "</i> (Phylum)"),
        #     TRUE ~ NA
        # ),
        feature = if_else(
            str_detect(feature, " sp\\d+"),
            paste0("<i>", str_split_i(feature, " ", 1), "</i> ", str_split_i(feature, " ", 2)),
            paste0("<i>", feature, "</i>")
        ),
        markerID = str_extract(markers, "\\d{1,2}$") |> as.numeric(),
        up_down = if_else(
            markerID %in% c(35),
            "Depleted",
            "Enriched"
        ),
        grouping = paste0(up_down, " in ", enrich_group),
        grouping = factor(
            grouping,
            levels = c(
                "Depleted in Negative",
                "Enriched in Negative",
                "Depleted in Positive",
                "Enriched in Positive"
            )
        )
    )
# eld_cov_lefse_res |> View()

eld_cov_lefse_gg <-
    eld_cov_lefse_res |>
    ggplot(mapping = aes(x = ef_lda, y = reorder(feature, -markerID))) +
    # geom_col(color = "black") +
    geom_col(
        mapping = aes(fill = enrich_group),
        color = "black"
    ) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    # scale_fill_manual(values = c(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[1], rep(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[2], times = 2))) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "LDA score", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(hjust = 1, margin = margin(5, 2.5, 5, 5)),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.19, "lines"),
        legend.position = "right"
    )
eld_cov_lefse_gg

eld_cov_lefse_res |>
    ggplot(mapping = aes(x = -log10(padj), y = reorder(feature, -markerID), fill = enrich_group)) +
    geom_point(size = 2, color = "white", shape = 24, show.legend = FALSE) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(
        limits = c(0, 3),
        expand = expansion(mult = c(0, 0.1)),
        sec.axis = dup_axis()
    ) +
    # scale_fill_manual(values = viridis::inferno(n = 3, begin = 0.1, end = 0.9)) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "-log<sub>10</sub>(p<sub>adj</sub>)", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(),
        axis.title.y = element_blank(),
        axis.text.y.left = element_blank(),
        # axis.text.y.left = ggtext::element_markdown(),
        axis.title.x.top = ggtext::element_markdown(),
        axis.text.x.bottom = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.line.x.bottom = element_blank(),
        axis.title.x.bottom = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.22, "lines"),
        plot.background = element_blank(),
        panel.background = element_blank(),
        legend.position = "none"
    ) -> fig4_p
fig4_p
# fig4_p2 <- fig4_p + add_logticks(side = "t", data = data.frame(x = NA, enrich_group = "Negative"))

aligned_plots <- cowplot::align_plots(eld_cov_lefse_gg, fig4_p, align = "hv", axis = "tblr")
eld_aligned_plots2 <- ggdraw(aligned_plots[[1]]) + draw_plot(aligned_plots[[2]])
eld_aligned_plots2

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_lefse_gg_patho.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

text_size <- 12
ps_patho |>
    ps2df_tax() |>
    mutate(
        Tax = if_else(Tax %in% eld_cov_res@marker_table$feature, paste0("**", Tax, "**"), Tax)
    ) |>
    filter(Abundance > 0) |>
    ggplot(
        mapping = aes(
            x = SiteID,
            y = Tax,
            fill = log10(Abundance)
        )
    ) +
    # geom_tile() +
    geom_tile(color = "black") +
    facet_grid2(
        cols = vars(Covid),
        scales = "free",
        space = "free",
        axes = FALSE
    ) +
    labs(
        x = "Sample",
        y = "Known pathogens",
        fill = "log10(Relative abundance)",
        title = "SARS-CoV-2"
    ) +
    scale_fill_viridis_c(
        option = "inferno",
        guide = guide_colorbar(
            title.position = "bottom",
            title.hjust = 0.5
        )
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_markdown(size = text_size, face = "italic"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        legend.text = element_text(size = text_size),
        legend.title = element_text(size = text_size),
        legend.position = "bottom",
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        plot.title = element_text(size = text_size, hjust = 0.45)
    ) -> patho_hm
patho_hm

# Compile all pathogen plots ----
ggarrange(
    ggarrange(
        # ggplot() +
        #     geom_blank(),
        patho_abund,
        # ggplot() +
        #     geom_blank(),
        bray_pcoa_gg,
        # ggplot() +
        #     geom_blank(),
        eld_aligned_plots2,
        ncol = 1,
        # heights = c(0.25, 1, 0.1, 1, 0.25),
        heights = c(.75, 1, .75),
        # labels = c("", "A", "B", "", "")
        labels = c("A", "B", "C")
    ),
    patho_hm,
    widths = c(1, 2.5),
    labels = c("", "D")
)

# ggarrange(
#     patho_abund,
#     bray_pcoa_gg,
#     patho_hm,
#     ncol = 1,
#     labels = "AUTO"
# )

ggsave(
    filename = "processed_data/figures/patho_plots_combined.png",
    units = "in", width = 15, height = 10, dpi = 320
)

wilcox_patho <-
    ps_patho |>
    ps2df_tax() |>
    nest(data = -Tax) |>
    mutate(
        test = map(
            .x = data,
            ~ wilcox.test(Abundance ~ Covid, data = .x) |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))

wilcox_patho |>
    select(Tax, statistic, p.value, padj) |>
    distinct() |>
    merge(
        ps_patho |>
            ps2df_tax() |>
            filter(Abundance > 0) |>
            summarize(
                mean = mean(Abundance, na.rm = TRUE),
                .by = c("Tax", "Covid")
            ) |>
            pivot_wider(
                names_from = "Covid",
                values_from = "mean"
            ) |>
            select(Tax, Negative, Positive),
        by = "Tax"
    ) |>
    view()

# Calculate prevalence ----
n_negative <- meta_clean |>
    filter(Covid == "Negative") |>
    nrow()
n_positive <- meta_clean |>
    filter(Covid == "Positive") |>
    nrow()

prev_df <-
    ps_patho |>
    ps2df_tax() |>
    mutate(
        prevalence = if_else(Abundance > 0, 1, 0)
    ) |>
    filter(prevalence > 0) |>
    select(Tax, SiteID, Covid, prevalence)
# summarize(
#     per_covid_prev = sum(prevalence, na.rm = TRUE),
#     .by = c("Tax", "Covid")
# )
# mutate(
#     prev_prop = case_when(
#         Covid == "Negative" ~ per_covid_prev / n_negative,
#         Covid == "Positive" ~ per_covid_prev / n_positive
#     )
# ) |>
view(prev_df)
table(prev_df$Tax, prev_df$Covid)

chi_gg <-
    ggstatsplot::ggbarstats(
        data = prev_df,
        x = Covid,
        y = Tax,
        type = "nonparametric",
        results.subtitle = FALSE,
        proportion.test = TRUE
    )
# labs(fill = "SARS-CoV-2") +
# scale_fill_manual(values = covid_colors) +
# theme(
#     axis.text.x = element_text(size = 12, color = "black", angle = 30, hjust = 1),
#     axis.text.y = element_text(size = 12, color = "black"),
#     axis.title.x = element_blank(),
#     # axis.line.y.left = element_line(color = "black"),
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     plot.margin = margin(t = 5, r = 20, b = 5, l = 80)
# )
chi_gg

chi_stats <- ggstatsplot::extract_stats(chi_gg)
chi_stats$one_sample_data |>
    mutate(padj = p.adjust(p.value, method = "fdr")) |>
    view()
chi_stats$descriptive_data |> view()
# ggsave(
#     filename = "processed_data/figures/patho_prev_plot.png",
#     units = "in", width = 15, height = 10, dpi = 320
# )

# Order by the positive percentage
chi_dd_ord <- chi_stats$descriptive_data |>
    filter(Covid == "Positive") |>
    arrange(perc)

descriptive_data <- chi_stats$descriptive_data |>
    mutate(
        Tax = factor(Tax, levels = chi_dd_ord$Tax)
    )

one_sample_data <- chi_stats$one_sample_data |>
    mutate(
        Tax = factor(Tax, levels = chi_dd_ord$Tax)
    )

# Visualize ----
chi_gg2 <- ggplot(
    data = descriptive_data,
    mapping = aes(
        # y = paste0("<i>", Tax, "</i>"),
        y = Tax,
        x = perc,
        fill = Covid
    )
) +
    geom_col(
        color = "black"
    ) +
    geom_text(
        data = descriptive_data |> filter(Covid == "Negative"),
        mapping = aes(label = .label, x = perc / 2)
    ) +
    geom_text(
        data = descriptive_data |> filter(Covid == "Positive"),
        mapping = aes(label = .label, x = 100 - (perc / 2))
    ) +
    geom_richtext(
        data = one_sample_data |> mutate(padj = p.adjust(p.value, method = "fdr")),
        mapping = aes(label = paste0("p<sub>adj</sub>=", round(padj, 2)), x = 108, y = Tax),
        label.color = NA,
        size = 2.5,
        vjust = 0.2,
        hjust = .5,
        inherit.aes = FALSE,
    ) +
    geom_text(
        data = one_sample_data,
        mapping = aes(label = N, x = 108, y = Tax),
        size = 2.5,
        vjust = 1.3,
        inherit.aes = FALSE
    ) +
    labs(fill = "SARS-CoV-2", x = "Prevalence (%)") +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = covid_colors) +
    coord_cartesian(clip = "off") +
    theme(
        axis.title.y = element_blank(),
        axis.text.y = element_markdown(size = 12, color = "black", face = "italic", hjust = 1, margin = margin(5, 2.5, 5, 5)),
        legend.position = "bottom",
        plot.margin = margin(t = 5, r = 30, b = 5, l = 5)
    )
chi_gg2

ggsave(
    filename = "processed_data/figures/patho_prev_plot2.png",
    units = "in", width = 7.5, height = 7, dpi = 320
)

fisher_patho <-
    prev_df |>
    nest(data = -Tax) |>
    mutate(
        test = map(
            .x = data,
            ~ chisq.test(x = prev_df$Covid, y = prev_df$prevalence) |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))
fisher_patho

# Exact binomial test ----
tax_filt_list <- list()
binom_list <- list()
results_list <- list()

for (i in 1:length(unique(prev_df$Tax))) {
    # Filter by the taxon
    tax_filt_list[[i]] <- prev_df |>
        filter(Tax == unique(prev_df$Tax)[i]) |>
        summarize(
            total_prev = sum(prevalence, na.rm = TRUE),
            .by = "Covid"
        )
    # Get total prevalence per covid positive or negative
    n_positive <- tax_filt_list[[i]] |>
        filter(Covid == "Positive") |>
        _$total_prev
    n_negative <- tax_filt_list[[i]] |>
        filter(Covid == "Negative") |>
        _$total_prev
    # Run exact binomial test
    binom_list[[i]] <- binom.test(
        x = n_positive,
        n = n_positive + n_negative,
        p = 0.5,
        alternative = "greater"
    )
    results_list[[i]] <- data.frame(
        Tax = unique(prev_df$Tax)[i],
        estimate = binom_list[[i]]$estimate,
        n_positive = n_positive,
        n_negative = n_negative,
        n_delta = n_positive - n_negative,
        p_value = binom_list[[i]]$p.value
    )
}

binom_res_df <-
    do.call(rbind, results_list) |>
    mutate(padj = p.adjust(p_value, method = "fdr"))
binom_res_df |> view()

write.xlsx(binom_res_df, file = "processed_data/summary_tables/patho_prev_binom_results.xlsx")


# Compile all pathogen plots ----
ggarrange(
    ggarrange(
        # ggplot() +
        #     geom_blank(),
        patho_abund,
        # ggplot() +
        #     geom_blank(),
        bray_pcoa_gg,
        # ggplot() +
        #     geom_blank(),
        eld_aligned_plots2,
        ncol = 1,
        # heights = c(0.25, 1, 0.1, 1, 0.25),
        heights = c(.75, 1, .75),
        # labels = c("", "A", "B", "", "")
        labels = c("A", "B", "C")
    ),
    ggarrange(
        chi_gg2,
        patho_hm,
        ncol = 1,
        heights = c(1.2, 1),
        labels = c("D", "E")
    ),
    widths = c(1, 1.5)
)

# ggsave(
#     filename = "processed_data/figures/patho_plots_combined2.png",
#     units = "in", width = 12, height = 10, dpi = 320
# )


# Analyze HUMAnN output ----
## Load data ----
# genefam <- read.delim(file = "intermediate_data/raw_manhole_humann_output/humann_combined_named_genefamilies_cpm.tsv")
# saveRDS(genefam, file = "intermediate_data/raw_manhole_humann_output/genefam_cpm.rds")
genefam <- readRDS(file = "intermediate_data/raw_manhole_humann_output/genefam_cpm.rds")
# view(head(genefam, 10))

## Clean data ----
genefam_clean <-
    genefam |>
    rename(genefam = 1) |>
    filter(genefam != "UNMAPPED") |>
    separate(
        col = "genefam",
        into = c("Uniref", "Genename"),
        sep = ":"
    ) |>
    pivot_longer(
        cols = -c(Uniref, Genename),
        names_to = "SampleID",
        values_to = "cpm"
    ) |>
    filter(str_detect(Genename, "bile|choloyl")) |>
    mutate(
        SampleID = str_remove(SampleID, "_merged_Abundance.RPKs") |>
            str_replace_all("\\.", "-") |>
            str_remove("-\\d")
    )
view(genefam_clean)
# saveRDS(genefam_clean, file = "intermediate_data/raw_manhole_humann_output/genefam_clean_cpm.rds")
genefam_clean <- readRDS(file = "intermediate_data/raw_manhole_humann_output/genefam_clean_cpm.rds")

## Subset data ----
genefam_clean_unclass <-
    genefam_clean |>
    # filter(str_detect(Genename, "unclassified")) |>
    mutate(filename = str_remove(SampleID, "CCHF-"))
# view(genefam_clean_unclass)
# saveRDS(genefam_clean_unclass, file = "intermediate_data/raw_manhole_humann_output/genefam_clean_unclassified_cpm.rds")
genefam_clean_unclass <- readRDS(file = "intermediate_data/raw_manhole_humann_output/genefam_clean_unclassified_cpm.rds")

## Merge with MPA-GTDB data ----
genefam_gtdb <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb)
# saveRDS(genefam_gtdb, file = "intermediate_data/raw_manhole_humann_output/genefam_gtdb_merged.rds")

genefam_gtdb_fam <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c("filename", "Family")
    ) |>
    rename(Species = Family) |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb_fam)

# Extract family names ----
arch_fam_br <-
    genefam_gtdb_fam |>
    distinct(Species) |>
    mutate(
        Species = if_else(
            Species == "Methanobacteriaceae",
            paste0("<i>**", Species, "**</i>"),
            paste0("<i>", Species, "</i>")
        )
    ) |>
    _$Species
arch_fam_br

## Set fill colors ----
arch_spp_br <- gtdb_arch_df |>
    distinct(Species) |>
    arrange(Species) |>
    # mutate(Species = str_replace_all(Species, " ", "<br>")) |>
    mutate(
        Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "intestini"),
            str_remove_all(Species, "\\**"),
            Species
        )
    ) |>
    _$Species
arch_spp_br

arch_fam_spp <- c(arch_fam_br, arch_spp_br)

arch_fam_spp_colors <- c(
    "dodgerblue",
    "green",
    "grey",
    "magenta",
    RColorBrewer::brewer.pal(3, "Greys"),
    RColorBrewer::brewer.pal(4, "PuRd")[2:4],
    RColorBrewer::brewer.pal(3, "Greens"),
    RColorBrewer::brewer.pal(4, "BuPu")[c(3, 4)],
    RColorBrewer::brewer.pal(5, "Oranges")[2:5],
    RColorBrewer::brewer.pal(5, "Blues")[2:5]
)

arch_col_names <- setNames(arch_fam_spp_colors, arch_fam_spp)


## Visualize data ----
library(ggpmisc)
genefam_gtdb |>
    rbind(genefam_gtdb_fam) |>
    mutate(
        Species = case_when(
            Species == "Methanobrevibacter_A smithii_A" ~ "Methanobrevibacter intestini",
            # Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacteriaceae" ~ "**Methanobacteriaceae**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        # Species = str_replace_all(Species, " ", "<br>"),
        # Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "ceae"),
            Species,
            str_replace_all(Species, "Methano\\w+", "M.")
        ),
        Species = factor(
            Species,
            levels = c(
                # "<i>**Methanobrevibacter<br>smithii**</i>",
                # "<i>**Methanobrevibacter<br>intestini**</i>",
                # "<i>Methanobrevibacter</i><br>sp002495685",
                # "<i>Methanobrevibacter<br>arboriphilus</i>",
                # "<i>Methanobacterium<br>congolense</i>",
                # "<i>Methanobacterium<br>formicicum</i>",
                # "<i>Methanobacterium</i><br>sp002498385",
                # "<i>Methanobacterium<br>lacus</i>",
                # "<i>Methanosphaera<br>stadtmanae</i>",
                # "<i>Methanosphaera</i><br>sp900322125",
                # "<i>Methanospirillum<br>lacunae</i>",
                # "<i>Methanospirillum</i><br>sp012729995",
                # "<i>Methanospirillum<br>hungatei</i>",
                # "<i>Methanothrix<br>soehngenii</i>",
                # "<i>Methanothrix</i><br>sp017994055",
                # "<i>Methanothrix</i><br>sp018052825",
                # "<i>Methanomethylovorans<br>hollandica</i>",
                # "<i>Methanosarcina<br>spelaei</i>",
                # "<i>Methanosarcina<br>vacuolata</i>"
                "<i>**Methanobacteriaceae**</i>",
                "<i>Methanospirillaceae</i>",
                "<i>Methanotrichaceae</i>",
                "<i>Methanosarcinaceae</i>",
                "<i>**M. smithii**</i>",
                "<i>M. intestini</i>",
                "<i>M.</i> sp002495685",
                "<i>M. arboriphilus</i>",
                "<i>M. congolense</i>",
                "<i>M. formicicum</i>",
                "<i>M.</i> sp002498385",
                "<i>M. lacus</i>",
                "<i>M. stadtmanae</i>",
                "<i>M.</i> sp900322125",
                "<i>M. lacunae</i>",
                "<i>M.</i> sp012729995",
                "<i>M. hungatei</i>",
                "<i>M. soehngenii</i>",
                "<i>M.</i> sp017994055",
                "<i>M.</i> sp018052825",
                "<i>M. hollandica</i>",
                "<i>M. spelaei</i>",
                "<i>M. vacuolata</i>"
            )
        ),
    ) |>
    filter(rel_ab > 0 & cpm > 0) |>
    filter(!(str_detect(Genename, "Mobile"))) |>
    filter(!(str_detect(Genename, "mobile"))) |>
    filter(str_detect(Genename, "hydrolase")) |>
    filter(!(str_detect(Species, "sp002498385"))) |>
    filter(!(str_detect(Species, "lacus"))) |>
    filter(!(str_detect(Species, "sp900322125"))) |>
    filter(!(str_detect(Species, "lacunae"))) |>
    filter(!(str_detect(Species, "sp018052825"))) |>
    filter(!(str_detect(Species, "spelaei"))) |>
    filter(!(str_detect(Species, "vacuolata"))) |>
    # filter(str_detect(Species, "Methanobrevibacter")) |>
    # filter(str_detect(Species, "Methanothrix")) |>
    summarize(
        # cpm = mean(cpm, na.rm = TRUE),
        cpm = sum(cpm, na.rm = TRUE),
        .by = c(filename, Species, rel_ab)
    ) |>
    # view()
    ggplot(
        mapping = aes(
            x = (rel_ab / 100) * 1e6,
            # x = rel_ab,
            y = cpm
        )
    ) +
    stat_poly_line(
        color = "black",
        se = FALSE,
        n.min = 5
    ) +
    geom_point(
        mapping = aes(fill = Species),
        shape = 21,
        alpha = 0.7
    ) +
    stat_poly_eq(use_label(c("eq")), label.x = 0.1, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("R2")), label.x = 0.1, label.y = 0.8, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("p")), label.x = 0.85, label.y = 0.75, size = 3, n.min = 5) +
    labs(x = "Methanogen (CPM)", y = "CBAH (CPM)") +
    scale_fill_manual(values = c(arch_col_names)) +
    scale_x_continuous(
        transform = "log10",
        # limits = c(0.1, 10000)
    ) +
    scale_y_continuous(
        transform = "log10",
        expand = expansion(mult = c(0.1, .7)),
        # limits = c(0.1, 10)
        # limits = c(0.1, 30)
    ) +
    annotation_logticks(sides = "bl") +
    facet_wrap2(
        ~Species,
        axes = TRUE,
        remove_labels = TRUE,
        ncol = 4
    ) +
    theme(
        legend.position = "none",
        strip.text = element_markdown(size = 10, color = "black", margin = margin(0, 0, 0, 0)),
        strip.background = element_blank(),
        axis.text = element_text(size = 8, margin = margin(0, 0, 0, 0)),
        axis.title = element_text(size = 10)
    )
# facet_grid2(
#     rows = vars(Uniref),
#     cols = vars(Species),
#     scales = "free"
# )
ggsave(
    filename = "processed_data/figures/cbah_genefam_gtdb_correlation_wPval_wFam.png",
    units = "in", width = 7.5, height = 5.5, dpi = 640
)

# Looking into hydroxysteroid dehydrogenases (HSDH) ----
## Clean data ----
genefam_clean <-
    genefam |>
    rename(genefam = 1) |>
    filter(genefam != "UNMAPPED") |>
    separate(
        col = "genefam",
        into = c("Uniref", "Genename"),
        sep = ":"
    ) |>
    pivot_longer(
        cols = -c(Uniref, Genename),
        names_to = "SampleID",
        values_to = "cpm"
    ) |>
    filter(str_detect(Genename, "steroid")) |>
    mutate(
        SampleID = str_remove(SampleID, "_merged_Abundance.RPKs") |>
            str_replace_all("\\.", "-") |>
            str_remove("-\\d")
    )
# view(genefam_clean)
# saveRDS(genefam_clean, file = "intermediate_data/humann_out/steroid_genefam_clean_cpm.rds")
genefam_clean <- readRDS(file = "intermediate_data/raw_manhole_humann_output/steroid_genefam_clean_cpm.rds")

## Subset data ----
genefam_clean_unclass <-
    genefam_clean |>
    filter(str_detect(Genename, "dehydrogenase")) |>
    # filter(str_detect(Genename, "3 beta")) |>
    filter(!(str_detect(Genename, "\\|"))) |>
    mutate(filename = str_remove(SampleID, "CCHF-"))
# view(genefam_clean_unclass)
unique(genefam_clean_unclass$Genename)
 # saveRDS(genefam_clean_unclass, file = "intermediate_data/humann_out/steroid_genefam_clean_unclassified_cpm.rds")
genefam_clean_unclass <- readRDS(file = "intermediate_data/humann_out/steroid_genefam_clean_unclassified_cpm.rds")

## Merge with MPA-GTDB data ----
genefam_gtdb <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb)
# saveRDS(genefam_gtdb, file = "intermediate_data/humann_out/steroid_genefam_gtdb_merged.rds")

genefam_gtdb_fam <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c("filename", "Family")
    ) |>
    rename(Species = Family) |>
    select(filename, Species, rel_ab) |>
    # pivot_wider(
    #     names_from = "Species",
    #     values_from = "rel_ab"
    # ) |>
    merge(
        genefam_clean_unclass |>
            select(-SampleID),
        by = c("filename")
    )
# view(genefam_gtdb_fam)

# Extract family names ----
arch_fam_br <-
    genefam_gtdb_fam |>
    distinct(Species) |>
    mutate(
        Species = if_else(
            Species == "Methanobacteriaceae",
            paste0("<i>**", Species, "**</i>"),
            paste0("<i>", Species, "</i>")
        )
    ) |>
    _$Species
arch_fam_br

## Set fill colors ----
arch_spp_br <- gtdb_arch_df |>
    distinct(Species) |>
    arrange(Species) |>
    # mutate(Species = str_replace_all(Species, " ", "<br>")) |>
    mutate(
        Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "intestini"),
            str_remove_all(Species, "\\**"),
            Species
        )
    ) |>
    _$Species
arch_spp_br

arch_fam_spp <- c(arch_fam_br, arch_spp_br)

arch_fam_spp_colors <- c(
    "dodgerblue",
    "green",
    "grey",
    "magenta",
    RColorBrewer::brewer.pal(3, "Greys"),
    RColorBrewer::brewer.pal(4, "PuRd")[2:4],
    RColorBrewer::brewer.pal(3, "Greens"),
    RColorBrewer::brewer.pal(4, "BuPu")[c(3, 4)],
    RColorBrewer::brewer.pal(5, "Oranges")[2:5],
    RColorBrewer::brewer.pal(5, "Blues")[2:5]
)

arch_col_names <- setNames(arch_fam_spp_colors, arch_fam_spp)

## Visualize data ----
library(ggpmisc)
genefam_gtdb |>
    rbind(genefam_gtdb_fam) |>
    mutate(
        Species = case_when(
            Species == "Methanobrevibacter_A smithii_A" ~ "Methanobrevibacter intestini",
            # Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacteriaceae" ~ "**Methanobacteriaceae**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        # Species = str_replace_all(Species, " ", "<br>"),
        # Species = str_replace_all(Species, "Methano\\w+", "M."),
        Species = if_else(
            str_detect(Species, "ceae"),
            Species,
            str_replace_all(Species, "Methano\\w+", "M.")
        ),
        Species = factor(
            Species,
            levels = c(
                # "<i>**Methanobrevibacter<br>smithii**</i>",
                # "<i>**Methanobrevibacter<br>intestini**</i>",
                # "<i>Methanobrevibacter</i><br>sp002495685",
                # "<i>Methanobrevibacter<br>arboriphilus</i>",
                # "<i>Methanobacterium<br>congolense</i>",
                # "<i>Methanobacterium<br>formicicum</i>",
                # "<i>Methanobacterium</i><br>sp002498385",
                # "<i>Methanobacterium<br>lacus</i>",
                # "<i>Methanosphaera<br>stadtmanae</i>",
                # "<i>Methanosphaera</i><br>sp900322125",
                # "<i>Methanospirillum<br>lacunae</i>",
                # "<i>Methanospirillum</i><br>sp012729995",
                # "<i>Methanospirillum<br>hungatei</i>",
                # "<i>Methanothrix<br>soehngenii</i>",
                # "<i>Methanothrix</i><br>sp017994055",
                # "<i>Methanothrix</i><br>sp018052825",
                # "<i>Methanomethylovorans<br>hollandica</i>",
                # "<i>Methanosarcina<br>spelaei</i>",
                # "<i>Methanosarcina<br>vacuolata</i>"
                "<i>**Methanobacteriaceae**</i>",
                "<i>Methanospirillaceae</i>",
                "<i>Methanotrichaceae</i>",
                "<i>Methanosarcinaceae</i>",
                "<i>**M. smithii**</i>",
                "<i>M. intestini</i>",
                "<i>M.</i> sp002495685",
                "<i>M. arboriphilus</i>",
                "<i>M. congolense</i>",
                "<i>M. formicicum</i>",
                "<i>M.</i> sp002498385",
                "<i>M. lacus</i>",
                "<i>M. stadtmanae</i>",
                "<i>M.</i> sp900322125",
                "<i>M. lacunae</i>",
                "<i>M.</i> sp012729995",
                "<i>M. hungatei</i>",
                "<i>M. soehngenii</i>",
                "<i>M.</i> sp017994055",
                "<i>M.</i> sp018052825",
                "<i>M. hollandica</i>",
                "<i>M. spelaei</i>",
                "<i>M. vacuolata</i>"
            )
        ),
    ) |>
    filter(rel_ab > 0 & cpm > 0) |>
    # filter(str_detect(Genename, "hydrolase")) |>
    filter(!(str_detect(Species, "sp002498385"))) |>
    filter(!(str_detect(Species, "lacus"))) |>
    filter(!(str_detect(Species, "sp900322125"))) |>
    filter(!(str_detect(Species, "lacunae"))) |>
    filter(!(str_detect(Species, "sp018052825"))) |>
    filter(!(str_detect(Species, "spelaei"))) |>
    filter(!(str_detect(Species, "vacuolata"))) |>
    # filter(str_detect(Species, "Methanobrevibacter")) |>
    # filter(str_detect(Species, "Methanothrix")) |>
    summarize(
        # cpm = mean(cpm, na.rm = TRUE),
        cpm = sum(cpm, na.rm = TRUE),
        .by = c(filename, Species, rel_ab)
    ) |>
    # view()
    ggplot(
        mapping = aes(
            x = (rel_ab / 100) * 1e6,
            # x = rel_ab,
            y = cpm
        )
    ) +
    stat_poly_line(
        color = "black",
        se = FALSE,
        n.min = 5
    ) +
    geom_point(
        mapping = aes(fill = Species),
        shape = 21,
        alpha = 0.7
    ) +
    stat_poly_eq(use_label(c("eq")), label.x = 0.1, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("R2")), label.x = 0.1, label.y = 0.8, size = 3, n.min = 5) +
    stat_poly_eq(use_label(c("p")), label.x = 0.85, label.y = 0.75, size = 3, n.min = 5) +
    labs(x = "Methanogen (CPM)", y = "HSDH (CPM)") +
    scale_fill_manual(values = c(arch_col_names)) +
    scale_x_continuous(
        transform = "log10",
        # limits = c(0.1, 10000)
    ) +
    scale_y_continuous(
        transform = "log10",
        expand = expansion(mult = c(0.1, 0.3)),
        # limits = c(0.1, 10)
    ) +
    annotation_logticks(sides = "bl") +
    facet_wrap2(
        ~Species,
        axes = TRUE,
        remove_labels = TRUE,
        ncol = 4
    ) +
    theme(
        legend.position = "none",
        strip.text = element_markdown(size = 10, color = "black", margin = margin(0, 0, 0, 0)),
        strip.background = element_blank(),
        axis.text = element_text(size = 8, margin = margin(0, 0, 0, 0)),
        axis.title = element_text(size = 10)
    )
# facet_grid2(
#     rows = vars(Uniref),
#     cols = vars(Species),
#     scales = "free"
# )
# ggsave(
#     filename = "processed_data/figures/genefam_gtdb_correlation_wPval_wFam.png",
#     units = "in", width = 7.5, height = 5.5, dpi = 640
# )
