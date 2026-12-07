# Script header ----
# Programmed by: Kairi Tanaka
# Programmed on: 10-08-2026
# Programmed to: visualize methanogen 16S phylogenetic tree

# Load packages ----
packages <- c("tidyverse", "ggdendro", "ggtree", "ggmsa", "ggtext")
lapply(packages, library, character.only = TRUE)

# Load data ----
# Metadata
# Obtained from Silva using taxa "Methano", seq len > 1200, seq qual > 80, and strain [T]
# meta <- Biostrings::fasta.index(file = "./intermediate_data/mbb_cbah_analysis/cbah_aminos_v3.fa")
meta <- Biostrings::fasta.index(file = "./intermediate_data/mbb_cbah_analysis/cbah_aminos_v4.fa")

# Tree data
# Generated from muscle -> gblocks -> fastree2
tree <- read.tree(file = "./intermediate_data/mbb_cbah_analysis/pva_cbah_muscle_align.nwk")
tree
 
# Set `%notin%` filter
`%notin%` <- Negate("%in%")

# Clean data ----
## Metadata ----
meta_clean <- 
  meta |> 
  mutate(
    name = case_when(
      # str_detect(desc, "subsp.")==FALSE ~ paste0(str_split_i(desc," ",2)," ", str_split_i(desc," ",3), " ", str_split_i(desc," ",4)),
      str_detect(desc, "subsp.")==FALSE ~ paste0("<i>", str_split_i(desc," ",2)," ", str_split_i(desc," ",3), "</i> ", str_split_i(desc," ",4)),
      # str_detect(desc, "CBAH|BSH|PVA|CBSH") & str_detect(desc, "subsp.")==FALSE ~ paste0(str_split_i(desc," ",2)," ", str_split_i(desc," ",3), " ", str_split_i(desc," ",4)),
      # str_detect(desc, "CBAH|BSH|PVA|CBSH") & str_detect(desc, "subsp.") ~ paste0(str_split_i(desc," ",2)," ", str_split_i(desc," ",3), " subsp. ", str_split_i(desc," ",5), " ", str_split_i(desc," ",6))
      str_detect(desc, "CBAH|BSH|PVA|CBSH") & str_detect(desc, "subsp.") ~ paste0("<i>", str_split_i(desc," ",2)," ", str_split_i(desc," ",3), "</i> subsp. <i>", str_split_i(desc," ",5), "</i> ", str_split_i(desc," ",6))
      # TRUE ~ paste0(str_split_i(desc," ",2)," ", str_split_i(desc," ",3), " ", str_split_i(desc," ",4))
    ),
    label = str_split_i(desc, " ", 1)
  )
# view(meta_clean)

## Tree data ----
tree_clean <- 
  tree |> 
  ggtree() |> 
  _$data |> 
  left_join(
    meta_clean ,
    by = "label"
  )
# view(tree_clean)

# Visualize tree ----
tree_gg <- 
  tree_clean |>
  ggtree() +
  # geom_tiplab(mapping = aes(label = Species, x = 0.65, color = primer_hits)) +
  # geom_segment(data = tree_clean |> filter(isTip == TRUE), mapping = aes(x = x, xend = 0.65), linetype = "dotted", color = "grey") +
  # geom_segment(data = tree_clean |> filter(isTip == TRUE), mapping = aes(x = x, xend = Inf), linetype = "dotted", color = "grey") +
  geom_segment(data = tree_clean |> filter(isTip == TRUE), mapping = aes(x = x, xend = Inf), linetype = "dashed") +
  # geom_point(data = tree_clean |> filter(isTip == FALSE), mapping = aes(fill = as.numeric(label)), shape = 21) +
  # scale_color_manual(values = c(RColorBrewer::brewer.pal(3,"Dark2"), "grey")) +
  # scale_color_manual(values = c("red", "black")) +
  scale_fill_manual(values = RColorBrewer::brewer.pal(7,"Set2")) +
  # scale_x_continuous(limits = c(0, 1.4)) +
  theme_tree() +
  theme(
    legend.position = c(0.3, 0.85)
  )
tree_gg
# ggsave(
#   filename = "./processed_data/figures/16s_v2_all_gg.png",
#   units = "in", dpi = 320, width = 12, height = 28
# )


# Play with MSA data ----
msa <- Biostrings::readAAStringSet(filepath = "./intermediate_data/mbb_cbah_analysis/pva_cbah_aminos_aligned.fa")
max_len <- data.frame(msa) |> _$msa |> nchar() |> max()
msa_tidy <- 
  data.frame(msa) |> 
  rownames_to_column(var = "label") |> 
  separate(col = "msa", sep = "", into = c(as.character(1:max_len))) |>
  pivot_longer(cols = -label, names_to = "position", values_to = "seq") |> 
  # left_join(
  #   meta_clean |> 
  #     rename(label = "ID"),
  #   by = "label"
  # ) |> 
  filter(position != "1") |> 
  mutate(
    position = as.numeric(position) - 1,
    # label = str_split_i(label, "\\/", 1),
    label = str_split_i(label, " ", 1),
    Residue = case_when(
      seq %in% c("W", "L", "V", "I", "M", "F", "A") ~ "Hydrophobic",
      seq %in% c("R", "K") ~ "+ charged",
      seq %in% c("T", "S", "N", "Q") ~ "Polar",
      seq %in% c("D", "E") ~ "- charged",
      seq %in% c("H", "Y") ~ "Aromatic",
      seq == "C" ~ "Cysteine",
      seq == "G" ~ "Glycine",
      seq == "P" ~ "Proline",
      TRUE ~ "Gap"
    )
  ) |> 
  left_join(
    tree_clean,
    by = "label"
  ) |> 
  mutate(
    subst_pref = case_when(
      label %in% c(
        "ACL98201.1", "AFP87505.1", "ADO00098.1", "AAB24746.1",
        "AGG13403.1", "ACL98172.1", "WP_020806888.1", "AAV42751.1",
        "WP_035157795.1", "AAF67801.1", "KFI71781.1", "AAR39435.1",
        "AEK27050.1", "AAS98803.1", "EDT46256.1", "WP_003668136.1"
      ) ~ "GC",
      label %in% c(
        "ACL98194.1", "ACL98197.1", "ABQ01980.1", "P54965.3"
        # "EET97240.1"
      ) ~ "TC",
      label %in% c(
        "ACL98205.1", "AGG13404.1", "AAV42923.1", "AAG22541.1",
        "AAC34381.1", "KFI75916.1", "EET97240.1", "MsmPS_00999"
      ) ~ "Both",
    )
  )

# view(msa_tidy)

# clustal_colors <- c(
#   "W" = "#197FE5", "L" = "#197FE5", "V" = "#197FE5", "I" = "#197FE5", 
#   "M" = "#197FE5", "F" = "#197FE5", "A" = "#197FE5",
#   "R" = "#E53319", "K" = "#E53319",
#   "T" = "#19CC19", "S" = "#19CC19", "N" = "#19CC19", "Q" = "#19CC19",
#   "D" = "#CC4CCC", "E" = "#CC4CCC",
#   "H" = "#19B2B2", "Y" = "#19B2B2",
#   "C" = "#E57F7F",
#   "G" = "#E5994C",
#   "P" = "#B0B000"
# )

clustal_colors <- c(
  "Hydrophobic" = "#197FE5",
  "+ charged" = "#E53319",
  "Polar" = "#19CC19",
  "- charged" = "#CC4CCC",
  "Aromatic" = "#19B2B2",
  "Cysteine" = "#E57F7F",
  "Glycine" = "#E5994C",
  "Proline" = "#B0B000",
  "Gap" = "grey30"
)


# msa_tidy |> view()
# msa_tidy |> str()

spr <- 
  msa_tidy |> 
  # filter(position >= 214 & position <=216) |>
  filter(position >= 207 & position <=209) |>
  # filter(position <= 50) |>
  # filter(position <=200, position > 100) |>
  # ggplot(mapping = aes(y = reorder(Species, y), x = position)) +
  ggplot(mapping = aes(y = y, x = position)) +
  geom_tile(mapping = aes(fill = Residue)) +
  geom_text(mapping = aes(label = seq)) +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(1, seq(10, 100, by = 10))) +
  scale_x_continuous(expand = expansion(mult = c(0,0)), breaks=c(207:209)) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), sec.axis = dup_axis(), breaks = c(seq(1,max(msa_tidy$y)))) +
  # scale_y_discrete(expand = expansion(mult = c(0,0)), sec.axis = dup_axis()) +
  # scale_fill_viridis_d() +
  scale_fill_manual(values = clustal_colors) +
  labs(x = "SDR") +
  theme(
    axis.title.y = element_blank(),
    axis.text.y.left = element_blank(),
    # axis.text.y.right = element_text(color = "black"),
    axis.text.y.right = element_blank(),
    axis.text.x = element_text(color = "black", size = 6),
    axis.ticks.y.right = element_line(color = "black"),
    legend.position = "right"
  )
spr

loop1 <- 
  msa_tidy |> 
  # filter(position >= 21 & position <=27) |>
  filter(position >= 18 & position <=24) |>
  # filter(position <=200, position > 100) |>
  # ggplot(mapping = aes(y = reorder(Species, y), x = position)) +
  ggplot(mapping = aes(y = y, x = position)) +
  geom_tile(mapping = aes(fill = Residue)) +
  geom_text(mapping = aes(label = seq)) +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(1, seq(10, 100, by = 10))) +
  scale_x_continuous(expand = expansion(mult = c(0,0)), breaks=c(seq(18,24))) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), sec.axis = dup_axis(), breaks = c(seq(1,max(msa_tidy$y)))) +
  # scale_y_discrete(expand = expansion(mult = c(0,0)), sec.axis = dup_axis()) +
  # scale_fill_viridis_d() +
  scale_fill_manual(values = clustal_colors) +
  labs(x = "Loop 1") +
  theme(
    axis.title.y = element_blank(),
    axis.text.y.left = element_blank(),
    # axis.text.y.right = element_text(color = "black"),
    axis.text.y.right = element_blank(),
    axis.text.x = element_text(color = "black", size = 6),
    axis.ticks.y.right = element_line(color = "black"),
    legend.position = "right"
  )
loop1

loop2 <- 
  msa_tidy |> 
  filter(position >= 55 & position <=65) |>
  # filter(position <=200, position > 100) |>
  # ggplot(mapping = aes(y = reorder(Species, y), x = position)) +
  ggplot(mapping = aes(y = y, x = position)) +
  geom_tile(mapping = aes(fill = Residue)) +
  geom_text(mapping = aes(label = seq)) +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(1, seq(10, 100, by = 10))) +
  scale_x_continuous(expand = expansion(mult = c(0,0)), breaks=c(seq(55,65))) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), sec.axis = dup_axis(), breaks = c(seq(1,max(msa_tidy$y)))) +
  # scale_y_discrete(expand = expansion(mult = c(0,0)), sec.axis = dup_axis()) +
  # scale_fill_viridis_d() +
  scale_fill_manual(values = clustal_colors) +
  labs(x = "Loop 2") +
  theme(
    axis.title.y = element_blank(),
    axis.text.y.left = element_blank(),
    # axis.text.y.right = element_text(color = "black"),
    axis.text.y.right = element_blank(),
    axis.text.x = element_text(color = "black", size = 6),
    axis.ticks.y.right = element_line(color = "black"),
    legend.position = "right"
  )
loop2

loop3 <- 
  msa_tidy |> 
  filter(position >= 127 & position <= 139) |>
  # filter(position <=200, position > 100) |>
  # ggplot(mapping = aes(y = reorder(Species, y), x = position)) +
  ggplot(mapping = aes(y = y, x = position)) +
  geom_tile(mapping = aes(fill = Residue)) +
  geom_text(mapping = aes(label = seq)) +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(1, seq(10, 100, by = 10))) +
  scale_x_continuous(expand = expansion(mult = c(0,0)), breaks=c(seq(127,139))) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), sec.axis = dup_axis(), breaks = c(seq(1,max(msa_tidy$y)))) +
  # scale_y_discrete(expand = expansion(mult = c(0,0)), sec.axis = dup_axis()) +
  # scale_fill_viridis_d() +
  scale_fill_manual(values = clustal_colors) +
  labs(x = "Loop 3") +
  theme(
    axis.title.y = element_blank(),
    axis.text.y.left = element_blank(),
    # axis.text.y.right = element_text(color = "black"),
    axis.text.y.right = element_blank(),
    axis.text.x = element_text(color = "black", size = 6),
    axis.ticks.y.right = element_line(color = "black"),
    legend.position = "right"
  )
loop3

loop4 <- 
  msa_tidy |> 
  filter(position >= 259 & position <= 268) |>
  # filter(position <=200, position > 100) |>
  # ggplot(mapping = aes(y = reorder(Species, y), x = position)) +
  ggplot(mapping = aes(y = y, x = position)) +
  geom_tile(mapping = aes(fill = Residue)) +
  geom_text(mapping = aes(label = seq)) +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(1, seq(10, 100, by = 10))) +
  scale_x_continuous(expand = expansion(mult = c(0,0)), breaks=c(seq(259,268))) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), sec.axis = dup_axis(), breaks = c(seq(1,max(msa_tidy$y)))) +
  # scale_y_discrete(expand = expansion(mult = c(0,0)), sec.axis = dup_axis()) +
  # scale_fill_viridis_d() +
  scale_fill_manual(values = clustal_colors) +
  labs(x = "Loop 4") +
  theme(
    axis.title.y = element_blank(),
    axis.text.y.left = element_blank(),
    # axis.text.y.right = element_text(color = "black"),
    axis.text.y.right = element_blank(),
    axis.text.x = element_text(color = "black", size = 6),
    axis.ticks.y.right = element_line(color = "black"),
    legend.position = "right"
  )
loop4

spp_names <- 
  msa_tidy |>
  select(y, name, subst_pref) |> 
  distinct() |> 
  ggplot(mapping = aes(y = y, x = 0)) +
  geom_tile(fill = "white", color = "white") +
  geom_richtext(mapping = aes(label = name, color = subst_pref), hjust = 0, size = 3.5, label.colour = "white", label.padding = unit(0,"pt"), fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0,0)), limit = c(0,1)) +
  scale_y_continuous(expand = expansion(mult = c(0,0)), breaks = c(seq(1,max(msa_tidy$y)))) +
  scale_color_manual(values = c(RColorBrewer::brewer.pal(n = 3, "Dark2"), "grey66")) +
  annotate(size = 3.5, "label", label = "ND", x = 0.8, y = 6, color = "grey66") +
  annotate(size = 3.5, "label", label = "GC & TC", x = 0.8, y = 5, color = RColorBrewer::brewer.pal(n = 3, "Dark2")[1]) +
  annotate(size = 3.5, "label", label = "GC", x = 0.8, y = 4, color = RColorBrewer::brewer.pal(n = 3, "Dark2")[2]) +
  coord_cartesian(clip = "off") +
  theme(
    plot.background = element_rect(fill = "white"),
    panel.background = element_rect(fill = "white"),
    axis.line = element_blank(),
    axis.title.x = element_text(color = "white"),
    axis.text.x = element_text(color = "white"),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(color = "white"),
    legend.position = "none"
  )
spp_names

ggpubr::ggarrange(
  ggpubr::get_legend(loop2 + guides(fill = guide_legend(nrow = 1,direction = "horizontal", title = "Residue"))) |> 
    ggpubr::as_ggplot() +
    theme(
      plot.margin = margin(0,0,0,0,"pt"),
      plot.background = element_rect(fill = "white", color = "white"),
      panel.background = element_rect(fill = "white", color = "white")
    ),
  ggpubr::ggarrange(
    tree_gg + theme(plot.margin = margin(5,0,0,5,"pt"), legend.text = element_text(size = 14), legend.title = element_text(size = 14)),
    loop1  + theme(axis.ticks.y=element_blank(), plot.margin = margin(5,3,0,0,"pt"), legend.position = "none"),
    loop2  + theme(plot.margin = margin(5,3,0,0,"pt"), legend.position = "none"),
    loop3 + theme(plot.margin = margin(5,3,0,0,"pt"), legend.position = "none"),
    spr + theme(plot.margin = margin(5,3,0,0,"pt"), legend.position = "none"),
    loop4 + theme(plot.margin = margin(5,3,0,0,"pt"), legend.position = "none"),
    spp_names + theme(plot.margin = margin(5,3,0,0,"pt")),
    widths = c(0.5, 0.3, 0.5, 0.6, 0.15, 0.5, 0.5),
    align = "h",
    nrow = 1
  ),
  ncol = 1,
  heights = c(0.1, 0.9)
)

# ggsave(
#   filename = "./processed_data/figures/cbah_tree_msa_gg_v2.png",
#   units = "in", width = 14, height = 7, dpi = 600
# )

# ggsave(
#   filename = "./processed_data/figures/cbah_tree_msa_gg_v3.png",
#   units = "in", width = 12, height = 2.5, dpi = 600
# )
