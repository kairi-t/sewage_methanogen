# Load packages ----
packages <- c("tidyverse", "googlesheets4", "ggtext", "ggh4x", "ggpubr")
lapply(packages, library, character.only = TRUE)

# Set ggplot theme ----
set_theme(theme(
  plot.background = element_rect(fill="white", color="white"),
  panel.background = element_rect(fill="white", color="white"),
  axis.line = element_line(color="black"),
  strip.background = element_blank(),
  strip.text = element_markdown(color="black"),
  axis.text = element_text(color="black"),
  axis.title = element_text(color="black"),
))

# Create a function to process data ----
plot_gg <- function(df_ch4_url, ch4_sheet, df_od_url, od_sheet, calc_ch4_mmol=TRUE, plot_logr=FALSE, 
                    subset_by_culture=FALSE, culture_to_subset, plot_legend="on", axis_title="on",
                    plot_labels=NULL, save_ggplot=FALSE, save_plot_path, save_plot_name, 
                    save_plot_type, plot_width, plot_height, plot_units, plot_dpi,
                    ch4_data_only=FALSE) {
  # Load methane data ----
  df_ch4 <- googlesheets4::read_sheet(df_ch4_url,
                                      sheet = ch4_sheet)
  
  # Extract factor levels ----
  hour_levels <- unique(df_ch4$Hour) |> as.numeric()
  bile_levels <- unique(df_ch4$Bile) |> as.numeric()
  culture_levels <- unique(df_ch4$Culture[df_ch4$Culture!="MC"])
  
  # Clean data ----
  df_ch4 <- 
    df_ch4 |> 
    mutate(
      Hour=factor(Hour, levels=c(hour_levels)),
      Bile=factor(Bile, levels=c(bile_levels)),
      Culture=factor(Culture, levels=c("MC",culture_levels))
    )
  
  if(calc_ch4_mmol==TRUE) {
    df_ch4 <- 
      df_ch4 |> 
      mutate(
        Methane_mmol = (22 * (Vf/Vi) * Methane_percent) / 22.4 # calculation based on 22-mL headspace, gas pressure, and ideal gas law 1mol/22.4L
      ) |> 
      rename(Methane_unit=Methane_mmol)
  } else {df_ch4 <- df_ch4 |> rename(Methane_unit=Methane_percent)}
  
  if(subset_by_culture==TRUE){
    df_ch4 <- 
      df_ch4 |> 
      filter(Culture==culture_to_subset)
  }
  
  # Generate plot ----
  ch4_gg <- 
    df_ch4 |> 
    mutate(
      Culture = case_when(
        Culture=="WWM" ~ "<i>M. intestini</i> WWM1085<sup>T</sup>",
        Culture=="PS" ~ "<i>M. smithii</i> PS<sup>T</sup>",
        # Culture=="McmS2" ~ "<i>M. maripaludis</i> S2",
        # Culture=="McmS2" ~ "<i>Methanococcus maripaludis</i> S2",
        Culture=="McmS2" ~ "<i>Methanococcus<br>maripaludis</i> S2",
        Culture=="MbAW3" ~ "<i>Methanobacterium</i> sp.<br>AW0010",
        Culture=="AW9" ~ "<i>M. intestini</i> AW0009",
        Culture=="AW5" ~ "<i>M. intestini</i> AW0005",
        Culture=="AW8" ~ "<i>M. intestini</i> AW0008",
      ),
      Methane_unit = if_else(Methane_unit<0, -Methane_unit, Methane_unit)
    ) |> 
    filter(Hour %in% c(0, 24, 48, 72, 96, 120, 144)) |> 
    # summarize(mean_methane_perc = mean(Methane_percent, na.rm=TRUE), .by=c("Replicate", "Hour", "Culture", "Bile", "Vi", "Vf")) |> 
    summarize(mean_methane = mean(Methane_unit, na.rm=TRUE), .by=c("Replicate", "Hour", "Culture", "Bile",)) |> 
    # ggplot(mapping=aes(x=Hour, y=Methane_percent, group=Bile, fill=Bile)) +
    ggplot(mapping=aes(x=Hour, y=mean_methane, group=Bile, fill=Bile)) +
    stat_summary(geom="errorbar", fun.data="mean_sdl", fun.args=list(1), ymin=0, color="black", position=position_dodge(width=0.9), width=0.5) +
    stat_summary(geom="col", fun="mean", color="black", position=position_dodge2(width=0.8)) +
    stat_summary(geom="line", fun="mean", mapping=aes(color=Bile), position=position_dodge2(width=0.8)) +
    geom_point(shape=21, position=position_jitterdodge(dodge.width=0.8), alpha=0.6) +
    facet_wrap2(~Culture, axes=TRUE, remove_label=TRUE) +
    # labs(x="Time (h)", y="Methane (%)", fill="Bile (%)", color="Bile (%)") +
    labs(x="Time (h)", y="Methane (mmol)", fill="Bile (%)", color="Bile (%)") +
    # scale_y_continuous(expand=expansion(mult=c(0,0.1))) +
    scale_y_continuous(expand=expansion(mult=c(0,0.1)), limits=c(0,50)) +
    scale_fill_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1)) +
    scale_color_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1))
  ch4_gg
  
  # Load OD data ----
  df_od <- googlesheets4::read_sheet(df_od_url,
                                     sheet = od_sheet)
  # Extract metadata ----
  metadata <-
    df_od |>
    head(1) |>
    t() |>
    data.frame() |>
    tail(-2) |> 
    data.frame() |>
    dplyr::rename(
      Replicate = 1
    ) |>
    rownames_to_column(var = "sampleID") |>
    mutate(sampleID = str_remove(sampleID, "\\...\\d+$"))
  
  # Clean OD data ----
  comp_df <- 
    df_od |> 
    tail(-2) |>
    select(-1) |>
    select(-contains("Time")) |>
    cbind(
      Time = df_od |>
        tail(-2) |>
        select("Time")
    ) |>
    # rename_with(~ str_remove(., "\\...\\d+$")) |>
    pivot_longer(
      cols = -Time,
      names_to = "sampleID",
      values_to = "OD600"
    ) |>
    merge(
      df_od |> 
        head(1) |> 
        select(-1,-2) |> 
        t() |> 
        data.frame() |> 
        rename(Replicate=1) |> 
        rownames_to_column(var = "sampleID"),
      by = "sampleID"
    ) |> 
    mutate(sampleID = str_remove(sampleID, "\\...\\d+$")) |> 
    mutate(
      Bile = str_extract(sampleID, "\\d%") |> str_remove("%"),
      Culture = str_split_i(sampleID, " ", 1)
      # Culture = str_extract(sampleID, "[:upper:]+")
    )
  
    ## Calculate log ratio growth ----
    if(plot_logr==TRUE){
      comp_df <- 
        comp_df |> 
        merge(
          comp_df |> 
            summarize(min_OD600 = min(OD600, na.rm=TRUE), .by=c("sampleID", "Culture", "Replicate", "Bile")),
          by=c("sampleID", "Culture", "Replicate", "Bile")
        ) |> 
        mutate(
          logr_OD600= log(OD600/min_OD600)
        ) |> 
        rename(OD_y=logr_OD600)
    } else {comp_df <- comp_df |> rename(OD_y="OD600")}
    
    if(subset_by_culture==TRUE){
      comp_df <- 
        comp_df |> 
        filter(Culture==culture_to_subset)
    }
  
    # Generate growth curve plot ----
    od_gg <- 
      comp_df |> 
      mutate(Culture=factor(Culture, levels=c("MC",culture_levels))) |> 
      mutate(
        Culture = case_when(
          Culture=="WWM" ~ "<i>M. intestini</i> WWM1085<sup>T</sup>",
          Culture=="PS" ~ "<i>M. smithii</i> PS<sup>T</sup>",
          Culture=="McmS2" ~ "<i>Methanococcus maripaludis</i> S2",
          Culture=="MbAW3" ~ "<i>Methanobacterium</i> sp. AW0010",
          Culture=="AW9" ~ "<i>M. intestini</i> AW0009",
        )
      ) |> 
      ggplot(mapping=aes(x=Time, y=OD_y, group=Bile)) +
      # ggplot(mapping=aes(x=Time, y=logr_OD600, group=Bile)) +
      stat_summary(geom="line", mapping=aes(color=Bile)) +
      stat_summary(geom="errorbar", fun.data="mean_sdl", fun.args=list(1), mapping=aes(color=Bile)) +
      stat_summary(geom="point", shape=21, mapping=aes(fill=Bile)) +
      facet_wrap2(~Culture, axes=TRUE, remove_label=TRUE) +
      # labs(x="Time (h)", y="OD<sub>600</sub>", fill="Bile (%)", color="Bile (%)") +
      labs(x="Time (h)", y="log(OD/OD<sub>min</sub>)", fill="Bile (%)", color="Bile (%)") +
      scale_y_continuous(trans="log10", limits = c(0.0005, 10)) +
      annotation_logticks(sides="l") +
      scale_fill_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1)) +
      scale_color_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1)) +
      theme(
        axis.title.y = element_markdown(color="black", angle=90)
      )
    
  # Combine plots ----
  # ch4_od_gg <- ggarrange(ch4_gg, od_gg, heights=c(1,0.6), nrow=2, labels=c("A","B"), align="v")
  if(plot_legend=="off" & axis_title=="off"){
    ch4_od_gg <- ch4_gg+theme(axis.title.y=element_blank(), legend.position="none")
    # ch4_od_gg <- ggarrange(ch4_gg+theme(axis.title.y=element_blank(), legend.position="none"), 
    #                        od_gg+theme(axis.title.y=element_blank(), legend.position="none"), 
    #                        heights=c(1,0.6), nrow=2, labels=plot_labels, align="v")
  } else if (plot_legend=="off" & axis_title=="on") {
    ch4_od_gg <- ch4_gg+theme(legend.position="none")
    # ch4_od_gg <- ggarrange(ch4_gg+theme(legend.position="none"), 
    #                        od_gg+theme(legend.position="none"), 
    #                        heights=c(1,0.6), nrow=2, labels=plot_labels, align="v")
  } else if (plot_legend=="on" & axis_title=="off") {
    ch4_od_gg <- ch4_gg+theme(axis.title.y=element_blank())
    # ch4_od_gg <- ggarrange(ch4_gg+theme(axis.title.y=element_blank()), 
    #                        od_gg+theme(axis.title.y=element_blank()), 
    #                        heights=c(1,0.6), nrow=2, labels=plot_labels, align="v")
  } else {
    # ch4_od_gg <- ggarrange(ch4_gg, od_gg, heights=c(1,0.6), nrow=2, labels=plot_labels, align="v")
    ch4_od_gg <- ch4_gg
  }
  
  if(save_ggplot==TRUE) {
    ggsave(
      filename=paste0(save_plot_path,save_plot_name,Sys.Date(),".",save_plot_type),
      units=plot_units, width=plot_width, height=plot_height, dpi=plot_dpi
    )
  } else if(save_ggplot==FALSE & ch4_data_only==TRUE) {
    return(
      df_ch4 |> 
        mutate(
          Culture = case_when(
            Culture=="WWM" ~ "<i>M. intestini</i> WWM1085<sup>T</sup>",
            Culture=="PS" ~ "<i>M. smithii</i> PS<sup>T</sup>",
            Culture=="McmS2" ~ "<i>Methanococcus maripaludis</i> S2",
            Culture=="MbAW3" ~ "<i>Methanobacterium</i> sp. AW0010",
            Culture=="AW9" ~ "<i>M. intestini</i> AW0009",
            Culture=="AW5" ~ "<i>M. intestini</i> AW0005",
            Culture=="AW8" ~ "<i>M. intestini</i> AW0008"
          )
        )
    )
  } else {return(ch4_od_gg)}
}

# Create a function to process methane production rate data ----
summarize_methane_rate <- function(ch4_df){
  ch4_df <- ch4_df |> filter(Hour %in% c(0, 24, 48, 72, 96, 120, 144))
  max_ch4_df <- ch4_df |> 
    mutate(Hour=as.numeric(Hour)*24-24) |> 
    merge(
      ch4_df |> 
        filter(Hour!=0) |> 
        mutate(
          Hour=as.numeric(Hour)*24-24,
          Hour=Hour-24,
          Methane_24h_lag = Methane_unit
        ) |> 
        select(Culture, Hour, Bile, Injection, Replicate, Methane_24h_lag),
      by=c("Culture", "Bile", "Hour", "Injection", "Replicate")
    ) |>
    mutate(
      Methane_rate= (Methane_24h_lag - Methane_unit)/24
    ) |> 
    summarize(max_methane=max(Methane_rate, na.rm=TRUE),
              .by=c("Culture", "Bile", "Replicate"))
  max_summ <- max_ch4_df |> 
    summarize(mean_max=mean(max_methane, na.rm=TRUE),
              sd_max=sd(max_methane, na.rm=TRUE),
              .by=c("Culture", "Bile"))
  max_gg <- max_ch4_df |> 
    ggplot(mapping=aes(x=Bile,y=max_methane)) +
    stat_summary(geom="col", fun="mean", color="black", position=position_dodge2(width=0.8)) +
    stat_summary(geom="errorbar", fun.data="mean_sdl", fun.args=list(1), color="black", position=position_dodge(width=0.9), width=0.5) +
    stat_pwc(p.adjust.method = "none", method = "t_test") +
    facet_wrap2(~Culture)
  return(list(max_summ, max_gg))
}

# Create a function to plot max methane production data ----
summarize_max_methane <- function(ch4_df){
  ch4_df <- ch4_df |> filter(Hour %in% c(0, 24, 48, 72, 96, 120, 144))
  max_ch4_df <- ch4_df |> 
    # mutate(Hour=as.numeric(Hour)*24-24) |> 
    summarize(max_methane=max(Methane_unit, na.rm=TRUE),
              .by=c("Culture", "Bile", "Replicate"))
  max_summ <- max_ch4_df |> 
    summarize(mean_max=mean(max_methane, na.rm=TRUE),
              sd_max=sd(max_methane, na.rm=TRUE),
              .by=c("Culture", "Bile"))
  max_gg <- max_ch4_df |> 
    mutate(
      Culture = case_when(
        Culture=="<i>M. intestini</i> WWM1085<sup>T</sup>" ~ "<i>M. intestini</i><br>WWM1085<sup>T</sup>",
        Culture=="<i>M. smithii</i> PS<sup>T</sup>" ~ "<i>M. smithii</i><br>PS<sup>T</sup>",
        Culture=="<i>Methanococcus maripaludis</i> S2" ~ "<i>Methanococcus<br>maripaludis</i> S2",
        Culture=="<i>Methanobacterium</i> sp. AW0010" ~ "<i>M. formicicum</i><br>AW0010",
        Culture=="<i>M. intestini</i> AW0005" ~ "<i>M. intestini</i><br>AW0005",
        Culture=="<i>M. intestini</i> AW0008" ~ "<i>M. intestini</i><br>AW0008",
        Culture=="<i>M. intestini</i> AW0009" ~ "<i>M. intestini</i><br>AW0009",
      )
    ) |> 
    ggplot(mapping=aes(x=Bile,y=max_methane, fill=Bile)) +
    stat_summary(geom="col", fun="mean", color="black", position=position_dodge2(width=0.8)) +
    stat_summary(geom="errorbar", fun.data="mean_sdl", fun.args=list(1), color="black", position=position_dodge(width=0.9), width=0.25) +
    # stat_pwc(p.adjust.method = "none", method = "t_test", hide.ns=TRUE, label="p.adj.signif", vjust=0.6) +
    stat_pwc(p.adjust.method = "holm", method = "t_test", hide.ns=TRUE, label="p.adj.signif", vjust=0.6, ref.group=1) +
    labs(x="Bile (%)", y="Max methane (mmol)") +
    facet_wrap2(~Culture) +
    scale_y_continuous(expand=expansion(mult=c(0,0.1)), limits=c(0,55)) +
    scale_fill_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1)) +
    # scale_color_manual(values=viridis::magma(n=3, begin=0.3, end=0.8, direction=-1)) +
    theme(
      axis.title.y = element_markdown(color="black", angle=90),
      legend.position = "none",
      strip.text = element_markdown(color="black")
    )
  return(list(max_summ, max_gg))
}
(wwm2_max_ch4 <- summarize_max_methane(wwm2_ch4_df)[[2]])

# M. intestini WWM1085 and M. smithii PS ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_od",
  calc_ch4_mmol = TRUE,
  plot_logr = FALSE,
  plot_labels = c("A", "B"),
  
  # save_ggplot = TRUE, save_plot_path = "./processed_data/figures/", save_plot_name = "ps_wwm_bile_test", save_plot_type = "png",
  # plot_units = "in", plot_width = 12, plot_height = 6, plot_dpi = 320
)

# M. smithii PS ----
## ggplot ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "PS",
  # plot_logr = FALSE,
  plot_logr = T,
  plot_labels = NULL,
  plot_legend = "off",
  axis_title = "off"
  # save_ggplot = TRUE, save_plot_path = "./processed_data/figures/", save_plot_name = "ps_wwm_bile_test", save_plot_type = "png",
  # plot_units = "in", plot_width = 12, plot_height = 6, plot_dpi = 320
) -> ps_gg
ps_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "PS",
  ch4_data_only = TRUE
  ) -> ps_ch4_df
# ps_ch4_df |> view()
summarize_methane_rate(ps_ch4_df)

# M. intestini WWM1085 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "WWM",
  # plot_logr = FALSE,
  plot_logr = T,
  plot_labels = NULL,
  plot_legend = "off",
  axis_title = "off"
  # save_ggplot = TRUE, save_plot_path = "./processed_data/figures/", save_plot_name = "ps_wwm_bile_test", save_plot_type = "png",
  # plot_units = "in", plot_width = 12, plot_height = 6, plot_dpi = 320
) -> wwm_gg
wwm_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "WWM",
  ch4_data_only = TRUE
) -> wwm_ch4_df
# wwm_ch4_df |> view()
summarize_methane_rate(wwm_ch4_df)

# Methanococcus maripaludis S2 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mcm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mcm_bile_od",
  # plot_logr = FALSE,
  plot_logr = T,
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "McmS2",
  plot_labels = NULL,
  plot_legend = "off",
  axis_title = "on"
  # save_ggplot = TRUE, save_plot_path = "./processed_data/figures/", save_plot_name = "mmps2_bile_test", save_plot_type = "png",
  # plot_units = "in", plot_width = 8.5, plot_height = 6, plot_dpi = 320
) -> s2_gg
s2_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mcm_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mcm_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "McmS2",
  ch4_data_only = TRUE
) -> s2_ch4_df
(s2_max_ch4 <- summarize_max_methane(s2_ch4_df)[[2]])


# Methanobacterium sp. AW3 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbaw3_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mbaw3_bile_od",
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "MbAW3",
  # plot_logr = FALSE,
  plot_logr = T,
  calc_ch4_mmol = TRUE,
  plot_legend = "off",
  axis_title = "on"
) -> aw10_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbaw3_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mbaw3_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "MbAW3",
  ch4_data_only = TRUE
) -> aw10_ch4_df
# (aw10_max_ch4 <- summarize_max_methane(aw10_ch4_df)[[2]]+theme(strip.text=element_markdown(size=10)))
(aw10_max_ch4 <- summarize_max_methane(aw10_ch4_df)[[2]])

# M. intestini AW0009 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw9_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mbbaw9_bile_od",
  # plot_logr = FALSE,
  plot_logr = TRUE,
  calc_ch4_mmol = TRUE,
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "AW9",
  plot_legend = "on",
  axis_title = "off"
) -> aw9_gg
aw9_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw9_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "mbbaw9_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "AW9",
  ch4_data_only = TRUE
) -> aw9_ch4_df
# wwm_ch4_df |> view()
summarize_methane_rate(aw9_ch4_df)
(aw9_max_ch4 <- summarize_max_methane(aw9_ch4_df)[[2]])

# M. intestini AW0005 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw5and8_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "Mbbaw5_and_8_bile_od",
  # plot_logr = FALSE,
  plot_logr = TRUE,
  calc_ch4_mmol = TRUE,
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "AW5",
  plot_legend = "off",
  axis_title = "off"
) -> aw5_gg
aw5_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw5and8_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "Mbbaw5_and_8_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "AW5",
  ch4_data_only = TRUE
) -> aw5_ch4_df
summarize_methane_rate(aw5_ch4_df)
(aw5_max_ch4 <- summarize_max_methane(aw5_ch4_df)[[2]])

# M. intestini AW0008 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw5and8_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "Mbbaw5_and_8_bile_od",
  # plot_logr = FALSE,
  plot_logr = TRUE,
  calc_ch4_mmol = TRUE,
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "AW8",
  plot_legend = "off",
  axis_title = "off"
) -> aw8_gg
aw8_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "mbbaw5and8_bile_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "Mbbaw5_and_8_bile_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "AW8",
  ch4_data_only = TRUE
) -> aw8_ch4_df
summarize_methane_rate(aw8_ch4_df)
(aw8_max_ch4 <- summarize_max_methane(aw8_ch4_df)[[2]])


# M. smithii PS 2 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_trial2_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_trial2_od",
  # plot_logr = FALSE,
  plot_logr = TRUE,
  calc_ch4_mmol = TRUE,
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "PS",
  plot_legend = "off",
  axis_title = "on"
) -> ps2_gg
ps2_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_trial2_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_trial2_od",
  calc_ch4_mmol = TRUE,
  subset_by_culture = TRUE,
  culture_to_subset = "PS",
  ch4_data_only = TRUE
) -> ps2_ch4_df
# wwm_ch4_df |> view()
summarize_methane_rate(ps2_ch4_df)
(ps2_max_ch4 <- summarize_max_methane(ps2_ch4_df)[[2]])

# M. intestini WWM1085 2 ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_trial2_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_trial2_od",
  # plot_logr = FALSE,
  plot_logr = TRUE,
  calc_ch4_mmol = TRUE,
  plot_labels = NULL,
  subset_by_culture = TRUE,
  culture_to_subset = "WWM",
  plot_legend = "off",
  axis_title = "off"
) -> wwm2_gg
wwm2_gg

## CH4 data ----
plot_gg(
  df_ch4_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  ch4_sheet = "ps_wwm_bile_trial2_methane_clean",
  df_od_url = "https://docs.google.com/spreadsheets/d/18O2JgTkNHLc2laHaeCUXIOKpYXkxmSHfZHMqETcwiAM/edit?gid=1875958591#gid=1875958591",
  od_sheet = "ps_wwm_bile_trial2_od",
  calc_ch4_mmol = TRUE, 
  subset_by_culture = TRUE,
  culture_to_subset = "WWM",
  ch4_data_only = TRUE,
) -> wwm2_ch4_df
# wwm_ch4_df |> view()
summarize_methane_rate(wwm2_ch4_df)
(wwm2_max_ch4 <- summarize_max_methane(wwm2_ch4_df)[[2]])

# Combine plots ----
combined_gg <- 
  ggarrange(
    # s2_gg, aw10_gg, ps_gg, wwm_gg, aw9_gg,
    s2_gg, aw10_gg, ps2_gg, wwm2_gg, aw5_gg, aw8_gg, aw9_gg,
    # aw10_gg, ps2_gg, wwm2_gg, aw5_gg, aw8_gg, aw9_gg,
    nrow=1, labels=c("B", "C", "D", "E", "F", "G", "H"), common.legend=T,
    widths=c(rep(0.8,6), 1)
  )
combined_gg

# saveRDS(
#   combined_gg,
#   file="./processed_data/figures/combined_gg_ch4_od.rds"
# )

ch4_gg_list <- list(s2_gg, aw10_gg, ps2_gg, wwm2_gg, aw5_gg, aw8_gg, aw9_gg)

# saveRDS(
#   ch4_gg_list,
#   file="./processed_data/figures/ch4_gg_list.rds"
# )

# ggsave(
#   filename="./processed_data/figures/combined_gg_ch4_od.png",
#   units="in", dpi=320, width=20, height=8
# )

# Combine max methane plots ----
combined_max_gg <- 
  ggarrange(
    s2_max_ch4, aw10_max_ch4, ps2_max_ch4, wwm2_max_ch4, aw5_max_ch4, aw8_max_ch4, aw9_max_ch4,
    nrow=1, labels=c("B", "C", "D", "E", "F", "G", "H"), common.legend=F, align="v",
    widths=c(rep(0.8,6), 1)
  )
combined_max_gg

(s2_max_ch4 <- summarize_max_methane(s2_ch4_df)[[2]])
(aw10_max_ch4 <- summarize_max_methane(aw10_ch4_df)[[2]])
(ps2_max_ch4 <- summarize_max_methane(ps2_ch4_df)[[2]])
(wwm2_max_ch4 <- summarize_max_methane(wwm2_ch4_df)[[2]])
(aw5_max_ch4 <- summarize_max_methane(aw5_ch4_df)[[2]])
(aw8_max_ch4 <- summarize_max_methane(aw8_ch4_df)[[2]])
(aw9_max_ch4 <- summarize_max_methane(aw9_ch4_df)[[2]])

combined_max_gg <- 
  ggarrange(
    aw10_max_ch4, ps2_max_ch4, wwm2_max_ch4, aw5_max_ch4, aw8_max_ch4, aw9_max_ch4,
    nrow=2, ncol=3, common.legend=F, align="v", labels="AUTO"
  )
combined_max_gg
# ggsave(
#   filename="./processed_data/figures/combined_gg_ch4_max.png",
#   units="in", dpi=600, width=5.5, height=4
# )

max_ch4_list <- list(s2_max_ch4, aw10_max_ch4, ps2_max_ch4, wwm2_max_ch4, aw5_max_ch4, aw8_max_ch4, aw9_max_ch4)

# purrr::iwalk(
#   max_ch4_list,
#   ~ ggsave(
#     plot=.x,
#     filename=paste0("./processed_data/figures/",.y,".png"),
#     units="in", dpi=600, width=1.8, height=2
#   )
# )
