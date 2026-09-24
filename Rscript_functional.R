
# Functional analysis ----------------------------------------------------------


# Setup ------------------------------------------------------------------------


## Environment and Packages ----------------------------------------------------


rm(list = ls())
graphics.off()
gc()

set.seed("123")

library("ggrepel")
library("ggtext")
library("ggpubr")
library("ggvenn")
library("ggalluvial")
library("patchwork")
library("cowplot")
library("svglite")
library("ComplexHeatmap")
library("openxlsx")
library("xlsx")
library("DESeq2")
library("vegan")
library("phyloseq")
library("microbiome")
library("metagMisc")
library("microbiomeMarker")
library("Maaslin2")
library("chisq.posthoc.test")
library("tidyverse")

getwd()
setwd("~/YanomamiMicrobiome2/")
getwd()

list.dirs()

path.wk.dir <- file.path(getwd(), "task260803_functional/")
path.dt.dir <- file.path(getwd(), "tables")

path.fg.dir <- file.path(path.wk.dir, "figures")
path.tb.dir <- file.path(path.wk.dir, "tables")

for (i in c(path.fg.dir, path.tb.dir)) {
  
  if (!dir.exists(i)) { dir.create(i, recursive = T) }
  
}; rm(i)

load(paste0(path.wk.dir, "functional_260807.RData"))


## Functions -------------------------------------------------------------------


fun.get.scientific <- function(x){
  
  ifelse(x==0, "0", parse(text=gsub("[+]", "", gsub("e", " %*% 10^", scales::scientific_format()(x)))))
  
}

fun.add.small.legend <- function(myPlot, pointSize = 3, textSize = 8, spaceLegend = 0.8) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_markdown(size = textSize + 2, face = "bold"),
          legend.text  = element_markdown(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

fun.get.summary <- function(tb, gp_comp, gp_facet, value_var) {
  
  tb %>% 
    select(all_of(gp_comp), all_of(gp_facet), all_of(value_var)) %>% 
    rename(value_var := !!value_var) %>% 
    group_by(pick(gp_comp), pick(gp_facet)) %>% 
    summarise(temp = list(c(psych::describe(value_var), quantile(value_var, na.rm = T), IQR = EnvStats::iqr(value_var, na.rm = T)))) %>% 
    unnest_wider(temp) %>% 
    select(-c(vars, trimmed, mad)) %>% 
    mutate(across(where(is.numeric), ~case_when(is.nan(.) ~ NA_integer_, is.infinite(.) ~ NA_integer_,.default = .))) %>% 
    data.frame(check.names = F) %>% 
    arrange(pick(gp_facet), pick(gp_comp)) -> p
  
  return(p)
  
}

fun.get.kruskal <- function(tb, gp_comp, gp_facet, value_var) {
  
  tb %>%
    select(all_of(gp_comp), all_of(gp_facet), all_of(value_var)) %>% 
    group_by(pick(gp_facet)) %>%
    nest() %>%
    mutate(kruskal = map(.x = data, ~kruskal.test(get(value_var) ~ get(gp_comp), data = .x) %>% broom::tidy())) %>%
    unnest(kruskal) %>%
    ungroup() %>% 
    mutate(across(where(is.numeric), ~round(., 6))) %>% 
    mutate(adj.p.value = p.adjust(p.value, method = "fdr")) %>% 
    mutate(p.full = paste0("𝘱-adj: ", ifelse(adj.p.value < 0.001, "<0.001", sprintf("%1.3f", round(adj.p.value, 3))))) %>% 
    mutate(sig.f = case_when(adj.p.value <= 0.001 ~ "***", 
                             adj.p.value <= 0.01 ~ "**", 
                             adj.p.value <= 0.05 ~ "*", 
                             adj.p.value <= 0.1 ~ "~", 
                             .default = "ns")) %>% 
    select(-data) %>% 
    data.frame(check.names = F) -> p
  
  return(p)
  
}

fun.get.wilcox <- function(tb, gp_comp, gp_facet, value_var, 
                           p_adjust_method = "fdr", conf_level = 0.95,
                           tb.stat = NULL, alpha.global = 0.05) {
  
  gp_comp <- rlang::ensym(gp_comp); value_var <- rlang::ensym(value_var)
  gp_comp_str <- rlang::as_string(gp_comp); value_var_str <- rlang::as_string(value_var)
  
  fml <- reformulate(gp_comp_str, value_var_str)
  
  tb %>%
    nest(data = -all_of(gp_facet)) %>%
    mutate(
      results = map(data, function(d) {
        
        groups <- sort(unique(d[[gp_comp_str]]))
        n_groups <- length(groups)
        
        if (n_groups < 2) return(NULL)
        
        pairs <- if (n_groups == 2) { list(groups) } else { combn(groups, 2, simplify = FALSE) }
        
        map_dfr(pairs, function(gr) {
          sub_dat <- d[d[[gp_comp_str]] %in% gr, ]
          sub_dat[[gp_comp_str]] <- droplevels(factor(sub_dat[[gp_comp_str]]))
          
          # Wilcox test
          wt <- tryCatch(
            wilcox.test(formula = fml, data = sub_dat, 
                        conf.int = TRUE, conf.level = conf_level, correct = TRUE) %>% 
              broom::tidy(),
            error = function(e) {
              tibble(statistic = NA_real_, p.value = NA_real_,
                     conf.low = NA_real_, conf.high = NA_real_,
                     estimate = NA_real_)
            }
          )
          
          # Effect size
          eff <- tryCatch(
            rstatix::wilcox_effsize(sub_dat, formula = fml),
            error = function(e) {
              tibble(effsize = NA_real_, magnitude = NA_character_)
            }
          )
          
          tibble(
            group1 = gr[1],
            group2 = gr[2],
            statistic = wt$statistic,
            p.value = wt$p.value,
            conf.low = wt$conf.low,
            conf.high = wt$conf.high,
            estimate = wt$estimate,
            effect_effsize = eff$effsize,
            effect_magnitude = as.character(eff$magnitude)
          ) %>% 
            mutate(adj.p.value = p.adjust(p.value, method = p_adjust_method))
        })
      })
    ) %>%
    unnest(results) %>%
    mutate(
      p.full = paste0("𝘱-adj: ", ifelse(adj.p.value < 0.001, "<0.001", sprintf("%1.3f", adj.p.value))),
      sig.f = case_when(
        adj.p.value <= 0.001 ~ "***",
        adj.p.value <= 0.01  ~ "**",
        adj.p.value <= 0.05  ~ "*",
        adj.p.value <= 0.1   ~ "~",
        .default = "ns"
      )
    ) %>%
    select(all_of(gp_facet), group1, group2, statistic, p.value, adj.p.value,
           conf.low, conf.high, estimate, effect_effsize, effect_magnitude, 
           p.full, sig.f) %>%
    data.frame(check.names = FALSE) -> out
  
  # Optional: blank out post-hoc if global test is not significant
  if (!is.null(tb.stat)) {
    
    out <- out %>%
      left_join(
        tb.stat %>%
          select(all_of(gp_facet), global.p = adj.p.value),
        by = gp_facet
      ) %>%
      mutate(
        statistic = ifelse(global.p > alpha.global, NA, statistic),
        p.value = ifelse(global.p > alpha.global, NA, p.value),
        adj.p.value = ifelse(global.p > alpha.global, NA, adj.p.value),
        conf.low = ifelse(global.p > alpha.global, NA, conf.low),
        conf.high = ifelse(global.p > alpha.global, NA, conf.high),
        estimate = ifelse(global.p > alpha.global, NA, estimate),
        effect_effsize = ifelse(global.p > alpha.global, NA, effect_effsize),
        effect_magnitude = ifelse(global.p > alpha.global, NA, effect_magnitude),
        p.full = ifelse(global.p > alpha.global, NA, p.full),
        sig.f = ifelse(global.p > alpha.global, NA, sig.f))
    
  }
  
  out <- out %>% 
    mutate(across(where(is.numeric), ~ round(.x, 6))) %>%
    data.frame(check.names = FALSE)
  
  return(out)
  
}

fun.get.brackets <- function(tb, tb.compm, gp_comp, gp_facet, value_var,
                             only.sig = T, alpha = 0.1, label.type = c("stars", "p.adj"), 
                             step.mult = 0.1) {
  
  label.type <- match.arg(label.type)
  
  # base height per facet
  tb.height <- tb %>%
    group_by(.data[[gp_facet]]) %>%
    summarise(
      y.max = max(.data[[value_var]], na.rm = TRUE),
      y.min = min(.data[[value_var]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      y.range = y.max - y.min,
      step = ifelse(y.range == 0, 0.1, y.range * step.mult)
    )
  
  tb.brackets <- tb.compm %>%
    filter(!is.na(adj.p.value)) %>%
    {if (only.sig) filter(., adj.p.value <= alpha) else .} %>%
    left_join(tb.height, by = setNames("var", gp_facet)) %>%
    group_by(.data[[gp_facet]]) %>%
    arrange(group1, group2, .by_group = TRUE) %>%
    mutate(
      y.position = y.max + row_number() * step,
      label = case_when(
        label.type == "stars" & adj.p.value <= 0.001 ~ "***",
        label.type == "stars" & adj.p.value <= 0.01  ~ "**",
        label.type == "stars" & adj.p.value <= 0.05  ~ "*",
        label.type == "stars" & adj.p.value <= 0.1  ~ "~",
        label.type == "stars" ~ "ns",
        label.type == "p.adj" & adj.p.value < 0.001 ~ "< 0.001",
        label.type == "p.adj" ~ paste0(sprintf("%1.3f", round(adj.p.value, 3)))
      )
    ) %>%
    ungroup()
  
  return(tb.brackets)
}

fun.get.brackets.2 <- function(tb, tb.compm, gp_comp, gp_facet, value_var,
                               only.sig = T, alpha = 0.1, label.type = c("stars", "p.adj"), 
                               step.mult = 0.1, sqrt_scale = FALSE) {
  
  label.type <- match.arg(label.type)
  
  # base height per facet: highest (mean + SD) across groups
  
  tb.height <- tb %>%
    group_by(.data[[gp_facet]], .data[[gp_comp]]) %>%
    summarise(
      y.bar = mean(.data[[value_var]], na.rm = TRUE) + sd(.data[[value_var]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(.data[[gp_facet]]) %>%
    summarise(
      y.max = max(y.bar, na.rm = TRUE),
      y.min = 0,
      .groups = "drop"
    ) %>%
    mutate(
      y.range = y.max - y.min,
      step = ifelse(y.range == 0, 0.1, y.range * step.mult)
    )
  
  tb.brackets <- tb.compm %>%
    filter(!is.na(adj.p.value)) %>%
    {if (only.sig) filter(., adj.p.value <= alpha) else .} %>%
    left_join(tb.height, by = setNames("var", gp_facet)) %>%
    group_by(.data[[gp_facet]]) %>%
    arrange(group1, group2, .by_group = TRUE) %>%
    mutate(
      y.position = if (sqrt_scale) {
        # Step evenly in sqrt space, then transform back
        (sqrt(y.max) + row_number() * sqrt(step))^2
      } else {
        y.max + row_number() * step
      },
      label = case_when(
        label.type == "stars" & adj.p.value <= 0.001 ~ "***",
        label.type == "stars" & adj.p.value <= 0.01  ~ "**",
        label.type == "stars" & adj.p.value <= 0.05  ~ "*",
        label.type == "stars" & adj.p.value <= 0.1  ~ "~",
        label.type == "stars" ~ "ns",
        label.type == "p.adj" & adj.p.value < 0.001 ~ "< 0.001",
        label.type == "p.adj" ~ paste0(sprintf("%1.3f", round(adj.p.value, 3)))
      )
    ) %>%
    ungroup()
  
  return(tb.brackets)
}

fun.upper.whisker <- function(x) {
  boxplot.stats(x)$stats[5]
}

fun.get.boxp.compm.pair <- function(tb, tb.compm, gp_comp, gp_fill = NULL, gp_col = NULL,
                                    gp_facet, value_var, only.sig = F, alpha = 0.1, 
                                    label.type = "stars", color.set = NULL) {
  
  if (is.null(gp_fill)) { gp_fill = gp_comp }
  if (is.null(gp_col)) { gp_col = gp_comp }
  
  tb.brackets <- fun.get.brackets(
    tb = tb,
    tb.compm = tb.compm,
    gp_facet = gp_facet,
    gp_comp = gp_comp,
    value_var = value_var,
    only.sig = only.sig,
    alpha = alpha,
    label.type = label.type
  )
  
  if (nrow(tb.brackets) > 0) {
    
    gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                         fill = .data[[gp_fill]], color = .data[[gp_col]])) +
      facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
      geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
      geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
      stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
      ggpubr::stat_pvalue_manual(
        tb.brackets,
        vjust = 0.1,
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        label = "label",
        tip.length = 0.01,
        bracket.size = 0.25,
        size = 2.5,
        hide.ns = only.sig,
        inherit.aes = FALSE
      ) +
      scale_fill_manual(values = color.set) +  
      scale_color_manual(values = color.set) +  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      coord_cartesian(clip = "off") +
      ylab("") + xlab("") +
      my.theme.2 + 
      theme(legend.position = "none",
            panel.spacing = unit(1, "cm"))
    
    return(gg)
    
  }
  
  gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                       fill = .data[[gp_fill]], color = .data[[gp_col]])) +
    facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
    geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
    geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
    stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
    scale_fill_manual(values = color.set) +  
    scale_color_manual(values = color.set) +  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    coord_cartesian(clip = "off") +
    ylab("") + xlab("") +
    my.theme.2 + 
    theme(legend.position = "none",
          panel.spacing = unit(1, "cm"))
  
  return(gg)
  
}


fun.get.boxp.compm.group <- function(tb, tb.compm, tb.kruskal, gp_comp,  gp_fill = NULL, gp_col = NULL,
                                     gp_facet, value_var,
                                     only.sig = F, alpha = 0.1, label.type = "stars", color.set = NULL) {
  
  if (is.null(gp_fill)) { gp_fill = gp_comp }
  if (is.null(gp_col)) { gp_col = gp_comp }
  
  tb.brackets <- fun.get.brackets(
    tb = tb,
    tb.compm = tb.compm,
    gp_facet = gp_facet,
    gp_comp = gp_comp,
    value_var = value_var,
    only.sig = only.sig,
    alpha = alpha,
    label.type = label.type
  )
  
  tb.global <- tb.kruskal %>%
    mutate(
      p.full = paste0(
        "KW, 𝘱-adj: ",
        ifelse(adj.p.value < 0.001, "<0.001", sprintf("%1.3f", round(adj.p.value, 3)))
      )
    )
  
  if (nrow(tb.brackets) > 0) {
    
    gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                         fill = .data[[gp_fill]], color = .data[[gp_col]])) +
      facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
      geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
      geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
      stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
      geom_text(
        data = tb.global,
        aes(x = 0.5, y = Inf, label = p.full),
        inherit.aes = FALSE,
        vjust = 2,
        hjust = 0,
        size = 2.5,
        color = "black"
      ) +
      ggpubr::stat_pvalue_manual(
        tb.brackets,
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        label = "label",
        tip.length = 0.01,
        bracket.size = 0.25,
        size = 2.25,
        hide.ns = only.sig,
        inherit.aes = FALSE
      ) +
      scale_fill_manual(values = color.set) +  
      scale_color_manual(values = color.set) +  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
      coord_cartesian(clip = "off") +
      ylab("") + xlab("") +
      my.theme.2 + 
      theme(legend.position = "none",
            panel.spacing = unit(1, "cm"))
    
    return(gg)
    
  }
  
  gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                       fill = .data[[gp_fill]], color = .data[[gp_col]])) +
    facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
    geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
    geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
    stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
    geom_text(
      data = tb.global,
      aes(x = 0.5, y = Inf, label = p.full),
      inherit.aes = FALSE,
      vjust = 2,
      hjust = 0,
      size = 2.25,
      color = "black"
    ) +
    
    scale_fill_manual(values = color.set) +  
    scale_color_manual(values = color.set) +  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    coord_cartesian(clip = "off") +
    ylab("") + xlab("") +
    my.theme.2 + 
    theme(legend.position = "none",
          panel.spacing = unit(1, "cm"))
  
  return(gg)
  
}

fun.get.boxp.compm.group.mod <- function(tb, tb.compm, gp_comp,  gp_fill = NULL, gp_col = NULL,
                                         gp_facet, value_var,
                                         only.sig = F, alpha = 0.1, label.type = "stars", color.set = NULL) {
  
  if (is.null(gp_fill)) { gp_fill = gp_comp }
  if (is.null(gp_col)) { gp_col = gp_comp }
  
  tb.brackets <- fun.get.brackets(
    tb = tb,
    tb.compm = tb.compm,
    gp_facet = gp_facet,
    gp_comp = gp_comp,
    value_var = value_var,
    only.sig = only.sig,
    alpha = alpha,
    label.type = label.type
  )
  
  if (nrow(tb.brackets) > 0) {
    
    gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                         fill = .data[[gp_fill]], color = .data[[gp_col]])) +
      facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
      geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
      geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
      stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
      ggpubr::stat_pvalue_manual(
        tb.brackets,
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        label = "label",
        tip.length = 0.01,
        bracket.size = 0.25,
        size = 2.25,
        hide.ns = only.sig,
        inherit.aes = FALSE
      ) +
      scale_fill_manual(values = color.set) +  
      scale_color_manual(values = color.set) +  
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
      coord_cartesian(clip = "off") +
      ylab("") + xlab("") +
      my.theme.2 + 
      theme(legend.position = "none",
            panel.spacing = unit(1, "cm"))
    
    return(gg)
    
  }
  
  gg <- ggplot(tb, aes(x = .data[[gp_comp]], y = .data[[value_var]],
                       fill = .data[[gp_fill]], color = .data[[gp_col]])) +
    facet_wrap(stats::as.formula(paste("~", gp_facet)), scales = "free_y", nrow = 1) +
    geom_jitter(shape = 16, alpha = 1, size = 1.5, width = .25, height = 0, color = "grey75") + 
    geom_boxplot(width = .45, alpha = .85, color = "black", outlier.shape = NA, linewidth = 0.25) +
    stat_summary(fun = "mean", color = "black", fill = "white", shape = 23, size = 0.35, stroke = 0.25) +
    scale_fill_manual(values = color.set) +  
    scale_color_manual(values = color.set) +  
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    coord_cartesian(clip = "off") +
    ylab("") + xlab("") +
    my.theme.2 + 
    theme(legend.position = "none",
          panel.spacing = unit(1, "cm"))
  
  return(gg)
  
}


# Data loading -----------------------------------------------------------------

# Metadata
tb.metad <- 
  read.delim("misc/metadata_light2.txt") %>% 
  rename(sample_id = Sample_ID) %>% 
  arrange(Group, sample_id) %>% 
  filter(!sample_id %in% c("XAM_015", "XAM_022", "XAM_031", "XAM_074", "XAM_080")) %>% 
  mutate(across(where(is.character), .fns = ~replace_na(., "Missing data"))) %>% 
  mutate(across(.cols = -sample_id, .fns = ~str_replace_all(., "_", " "))) %>% 
  mutate(across(.cols = Group:Group_tribe, .fns = ~factor(., unique(.)))) %>% 
  mutate(Sex = factor(Sex, levels = c("Female", "Male"))) %>% 
  mutate(Age_group = factor(Age_group, levels = c("Child", "Adolescent", "Young adult", "Adult", "Elders"))) %>% 
  mutate(BMI_status = factor(BMI_status, levels = c("Underweight", "Normal", "Overweight", "Obese", "Missing data"))) %>% 
  group_by(Group_tribe) %>% 
  mutate(Group_tribe = str_glue("{Group_tribe} (n={n()})")) %>%
  group_by(Ethnicity) %>% 
  mutate(Ethnicity = str_glue("{Ethnicity} (n={n()})")) %>% 
  data.frame(check.names = F) %>% 
  mutate(across(.cols = Group:Group_tribe, .fns = ~factor(., unique(.)))) %>% 
  mutate(sample_id = str_replace(sample_id, "_", "-"))

# Count
ls.counts <- list()

for (i in unique(tb.metad$Group)) {
  
  ls.counts[[i]] <- openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_counts.xlsx"), sheet = 1)
  
}; rm(i)

ls.counts.raw <- list()

for (i in unique(tb.metad$Group)) {
  
  ls.counts.raw[[i]] <- openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_counts.xlsx"), sheet = 2)
  
}; rm(i)

# Taxonomy
ls.taxa <- list()

for (i in unique(tb.metad$Group)) {
  
  ls.taxa[[i]] <- openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_taxonomy.xlsx"), sheet = 1)
  
}; rm(i)

# Annotation
ls.ann <- list()

for (i in unique(tb.metad$Group)) {
  
  ls.ann[[i]] <- openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_annotation.xlsx"), sheet = 2)
  
}; rm(i)

tb.tax <-
  lapply(ls.taxa, . %>% select(tax_id:Species)) %>%
  bind_rows() %>%
  distinct()

tb.ann <-
  lapply(ls.ann, . %>% select(ortholog_id = emapper_seed_ortholog, ko_id = emapper_KEGG_ko)) %>%
  bind_rows() %>%
  distinct() %>%
  mutate(ko_id = str_remove_all(ko_id, "ko:")) %>%
  filter(!is.na(ko_id))

ls.master <- list()

for (i in 1:length(ls.counts)) {
  
  ls.master[[i]] <-
    reduce(
      list(
        ls.ann[[i]] %>% select(contig_id, gene_id, ortholog_id = emapper_seed_ortholog),
        ls.taxa[[i]] %>% select(contig_id, tax_id),
        ls.counts[[i]]
      ), full_join, by = c("contig_id")) %>%
    filter(ortholog_id %in% tb.ann$ortholog_id) %>%
    distinct() %>%
    select(-c(contig_id, gene_id)) %>%
    group_by(ortholog_id, tax_id) %>%
    summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop") %>%
    mutate("prev" = rowSums(.[tb.metad %>% filter(Group == unique(tb.metad$Group)[[i]]) %>% pull(sample_id) %>% sort()] >= 1)) %>%
    filter(prev >= (tb.metad %>% filter(Group == unique(tb.metad$Group)[[i]]) %>% pull(sample_id) %>% length())*.1) %>%
    select(-prev)
  
}; rm(i)

ls.master.raw <- list()

for (i in 1:length(ls.counts.raw)) {
  
  ls.master.raw[[i]] <-
    reduce(
      list(
        ls.ann[[i]] %>% select(contig_id, gene_id, ortholog_id = emapper_seed_ortholog),
        ls.taxa[[i]] %>% select(contig_id, tax_id),
        ls.counts.raw[[i]]
      ), full_join, by = c("contig_id")) %>%
    filter(ortholog_id %in% tb.ann$ortholog_id) %>%
    distinct() %>%
    select(-c(contig_id, gene_id)) %>%
    group_by(ortholog_id, tax_id) %>%
    summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop")
  
}; rm(i)

tb.work <-
  reduce(ls.master, full_join, by = c("ortholog_id", "tax_id")) %>%
  mutate(across(any_of(tb.metad$sample_id), ~replace_na(., 0))) %>%
  select(ends_with("_id"), any_of(tb.metad$sample_id))

tb.work.raw <-
  reduce(ls.master.raw, full_join, by = c("ortholog_id", "tax_id")) %>%
  mutate(across(any_of(tb.metad$sample_id), ~replace_na(., 0))) %>%
  select(ends_with("_id"), any_of(tb.metad$sample_id)) %>% 
  mutate(tmp = paste0(ortholog_id, tax_id)) %>% 
  filter(tmp %in% (tb.work %>% mutate(tmp = paste0(ortholog_id, tax_id)) %>% pull(tmp) %>% unique())) %>% 
  select(-tmp)

rm(ls.counts, ls.ann, ls.taxa, ls.master)
rm(ls.counts.raw, ls.master.raw)
gc()

# KO phyloseq table

tb.ko.counts <-
  tb.work %>%
  select(ortholog_id, any_of(tb.metad$sample_id)) %>%
  merge(tb.ann, ., all.y = T) %>%
  select(-ortholog_id) %>%
  separate_longer_delim(., ko_id, delim = ",") %>%
  group_by(ko_id) %>%
  summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop") %>%
  data.frame(check.names = F)

tmp.tb.metad <- tb.metad %>% rename(ID = sample_id)
tmp.tb.count <- tb.ko.counts %>% select(ID = ko_id, tmp.tb.metad$ID)

tmp.tb.taxon <-
  tb.ko.counts %>%
  mutate(Kingdom = ko_id,
         Phylum = ko_id,
         Class = ko_id,
         Order = ko_id,
         Family = ko_id,
         Genus = ko_id,
         Species = ko_id) %>%
  select(ID = ko_id, Kingdom:Species)

row.names(tmp.tb.count) <- tmp.tb.count$ID
row.names(tmp.tb.taxon) <- tmp.tb.taxon$ID
row.names(tmp.tb.metad) <- tmp.tb.metad$ID

tmp.tb.count <- tmp.tb.count %>% select(-ID)
tmp.tb.taxon <- tmp.tb.taxon %>% select(-ID)

tmp.tb.count <- as.matrix(tmp.tb.count)
tmp.tb.taxon <- as.matrix(tmp.tb.taxon)

tmp.tb.count <- otu_table(tmp.tb.count, taxa_are_rows = TRUE)
tmp.tb.taxon <- tax_table(tmp.tb.taxon)
tmp.tb.metad <- sample_data(tmp.tb.metad)

ps.table <- phyloseq(tmp.tb.count, tmp.tb.taxon, tmp.tb.metad)
ps.table.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table, method = 'total')

rm(list = ls(pattern = "^tmp."))

# KO phyloseq table (raw)

tb.ko.counts.raw <-
  tb.work.raw %>%
  select(ortholog_id, any_of(tb.metad$sample_id)) %>%
  merge(tb.ann, ., all.y = T) %>%
  select(-ortholog_id) %>%
  separate_longer_delim(., ko_id, delim = ",") %>%
  group_by(ko_id) %>%
  summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop") %>%
  data.frame(check.names = F)

tmp.tb.metad <- tb.metad %>% rename(ID = sample_id)
tmp.tb.count <- tb.ko.counts %>% select(ID = ko_id, tmp.tb.metad$ID)

tmp.tb.taxon <-
  tb.ko.counts %>%
  mutate(Kingdom = ko_id,
         Phylum = ko_id,
         Class = ko_id,
         Order = ko_id,
         Family = ko_id,
         Genus = ko_id,
         Species = ko_id) %>%
  select(ID = ko_id, Kingdom:Species)

row.names(tmp.tb.count) <- tmp.tb.count$ID
row.names(tmp.tb.taxon) <- tmp.tb.taxon$ID
row.names(tmp.tb.metad) <- tmp.tb.metad$ID

tmp.tb.count <- tmp.tb.count %>% select(-ID)
tmp.tb.taxon <- tmp.tb.taxon %>% select(-ID)

tmp.tb.count <- as.matrix(tmp.tb.count)
tmp.tb.taxon <- as.matrix(tmp.tb.taxon)

tmp.tb.count <- otu_table(tmp.tb.count, taxa_are_rows = TRUE)
tmp.tb.taxon <- tax_table(tmp.tb.taxon)
tmp.tb.metad <- sample_data(tmp.tb.metad)

ps.table.raw <- phyloseq(tmp.tb.count, tmp.tb.taxon, tmp.tb.metad)
ps.table.tss.raw <- phyloseq_standardize_otu_abundance(physeq = ps.table.raw, method = 'total')

rm(list = ls(pattern = "^tmp."))


## Info ------------------------------------------------------------------------


#KO
ls.info.ko <- list()

ls.info.ko[["def"]] <- read.delim("misc/ko-info/KOs_table_wide.tsv") %>% select(ko_id = L4, D1:D4) %>% mutate_if(is.character, str_trim)
ls.info.ko[["md"]] <- read.delim("misc/ko-info/modules_steps.tsv") %>% mutate_if(is.character, str_trim)

tb.aux.ann.ko <-
  ls.info.ko[["def"]] %>%
  select(ko_class = D1, ko_subclass = D2) %>%
  distinct() %>%
  filter(! ko_class %in% c("Not Included in Pathway or Brite",
                           "Human Diseases",
                           "Brite Hierarchies",
                           "Organismal Systems")) %>%
  mutate(ko_class = factor(ko_class, c("Metabolism",
                                       "Cellular Processes",
                                       "Genetic Information Processing",
                                       "Environmental Information Processing"))) %>%
  arrange(ko_class, ko_subclass)

tb.aux.ann.ko.def <-
  ls.info.ko[["def"]] %>%
  select(ko_id, ko_class = D1, ko_subclass = D2, ko_pathway = D3) %>%
  distinct() %>%
  filter(! ko_class %in% c("Not Included in Pathway or Brite",
                           "Human Diseases",
                           "Brite Hierarchies",
                           "Organismal Systems")) %>%
  mutate(ko_class = factor(ko_class, c("Metabolism",
                                       "Cellular Processes",
                                       "Genetic Information Processing",
                                       "Environmental Information Processing"))) %>%
  arrange(ko_id, ko_class, ko_subclass)

tb.aux.ann.ko.met <-
  ls.info.ko[["def"]] %>%
  select(ko_class = D1, ko_subclass = D2, ko_pathway = D3) %>%
  distinct() %>%
  filter(ko_class %in% c("Metabolism") & ! ko_subclass %in% c("Not included in regular maps")) %>%
  arrange(ko_class, ko_subclass, ko_pathway) %>%
  mutate(across(.cols = ko_class:ko_subclass, .fns = ~factor(., unique(.))))


# Graph setup ------------------------------------------------------------------


# Themes
my.theme.1 <- 
  theme_bw(base_family = "Liberation Sans") + 
  theme(legend.position = "none", 
        legend.text = element_text(size = 8, colour = 'black'),
        legend.title = element_blank(),
        legend.justification = c(0.5, 0.5),
        
        strip.text = element_text(size = 10, colour = 'black', face = "bold"),
        strip.background = element_rect(linewidth = 0.25),
        
        panel.background = element_rect(fill = "white"),
        panel.grid.minor = element_line(color = "gray95", linewidth = 0.25, linetype = 1),
        panel.grid.major = element_line(color = "gray95", linewidth = 0.5, linetype = 1),
        panel.border = element_rect(color = "black", linewidth = 0.25, fill = NA),
        panel.spacing = unit(.1, "lines"),
        
        axis.ticks = element_line(color = "black", linewidth = .25),
        axis.ticks.length = unit(1, "pt"),
        
        axis.line.x = element_line(colour = 'black', linewidth = 0.25),
        axis.line.y = element_line(colour = 'black', linewidth = 0.25),
        axis.title.x = element_text(size = 10, colour = 'black'),
        axis.title.y = element_text(size = 10, colour = 'black'),
        axis.title.y.right = element_text(size = 10, colour = 'black'),
        axis.text.x = element_text(size = 8, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        
        plot.title = element_text(size = 10, face = 'bold', colour = 'black'),
        plot.subtitle = element_text(size = 6, colour = 'black'),
        plot.margin = unit(c(0.5, 0.75, 0.5, 0.75), 'cm'))

my.theme.2 <- 
  theme_bw(base_family = "Liberation Sans") + 
  theme(legend.position = "none", 
        legend.text = element_markdown(size = 8, colour = 'black'),
        legend.title = element_blank(),
        legend.justification = c(0.5, 0.5),
        
        strip.text = element_markdown(size = 10, colour = 'black', face = "bold"),
        strip.background = element_rect(linewidth = 0.25),
        
        panel.background = element_rect(fill = "white"),
        panel.grid.minor = element_line(color = "gray95", linewidth = 0.25, linetype = 1),
        panel.grid.major = element_line(color = "gray95", linewidth = 0.5, linetype = 1),
        panel.border = element_rect(color = "black", linewidth = 0.25, fill = NA),
        panel.spacing = unit(.1, "lines"),
        
        axis.ticks = element_line(color = "black", linewidth = .25),
        axis.ticks.length = unit(1, "pt"),
        
        axis.line.x = element_line(colour = 'black', linewidth = 0.25),
        axis.line.y = element_line(colour = 'black', linewidth = 0.25),
        axis.title.x = element_markdown(size = 10, colour = 'black'),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.title.y.right = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(size = 8, colour = 'black'),
        axis.text.y = element_markdown(size = 8, colour = 'black'),
        
        plot.title = element_markdown(size = 10, face = 'bold', colour = 'black'),
        plot.subtitle = element_markdown(size = 6, colour = 'black'),
        plot.margin = unit(c(0.5, 0.75, 0.5, 0.75), 'cm'))

# Colors

colors.gt <- c("#F57F17FF", "#558B2FFF", "#0277BDFF", "#4527A0FF")
names(colors.gt) <- levels(tb.metad$Group_tribe); colors.gt

colors.et <- c("#F57F17FF", "#AD1457FF")
names(colors.et) <- levels(tb.metad$Ethnicity); colors.et

colors.sx <- c("#BE3428FF", "#3A488AFF")
names(colors.sx) <- levels(tb.metad$Sex); colors.sx

colors.ag <- c("#F0E066FF", "#EBA42BFF", "#A63228FF", "#701C34FF",  "#390E40FF")
names(colors.ag) <- levels(tb.metad$Age_group); colors.ag

colors.ft <- c("#DA9FB8FF", "#D9D2CCFF", "#8BA749FF",  "#4F5F28FF", "#787878FF")
names(colors.ft) <- levels(tb.metad$BMI_status); colors.ft

colors.tax1 <- c("#B06888FF", "#5080C8FF", "#18C898FF", "#F88048FF", "#E8B800FF", "#C8C8C8FF", "#303028FF")
names(colors.tax1) <- c("p: Bacillota", "p: Bacteroidota", "p: Actinomycetota", "p: Pseudomonadota", "p: Verrucomicrobiota", "Others", "Unclassified"); colors.tax1

colors.tax2 <- c("#B06888FF", "#5080C8FF", "#18C898FF", "#F88048FF", "#E8B800FF", "#C8C8C8FF", "#303028FF")
names(colors.tax2) <- c("p: Bacillota", "p: Bacteroidota", "p: Actinomycetota", "p: Pseudomonadota", "p: Verrucomicrobiota", "Other: Bacteria", "Other: Domains"); colors.tax2

shapes.gt <- c(21, 22, 23, 24)
names(shapes.gt) <- levels(tb.metad$Group_tribe)

colors.ko <- c("#F4C40FFF", "#E6352FFF", "#3D79F3FF", "#34A74BFF")
names(colors.ko) <- levels(tb.aux.ann.ko$ko_class)

colors.ko.met <- c("#F4C40FFF", "#FE9B00FF", "#D8443CFF", "#633372FF", "#9F5691FF", "#DE597CFF", "#E6A2A6FF",  "#92C051FF", "#2B9B81FF", "#78A5C3FF", "#1F6E9CFF")
names(colors.ko.met) <- levels(tb.aux.ann.ko.met$ko_subclass)

# Legends

gg.leg.gt <-
  ggplot(names(colors.gt) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.gt) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.gt <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.gt)); gg.leg.gt

gg.leg.et <-
  ggplot(names(colors.et) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.et) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.et <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.et)); gg.leg.et

gg.leg.sx <-
  ggplot(names(colors.sx) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.sx) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.sx <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.sx)); gg.leg.sx

gg.leg.ag <-
  ggplot(names(colors.ag) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.ag) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.ag <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.ag)); gg.leg.ag

gg.leg.ft <-
  ggplot(names(colors.ft) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.ft) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.ft <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.ft)); gg.leg.ft

gg.leg.tax1 <-
  ggplot(names(colors.tax1) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.tax1) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.tax1 <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.tax1)); gg.leg.tax1

gg.leg.tax2 <-
  ggplot(names(colors.tax2) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = colors.tax2) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.tax2 <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.tax2)); gg.leg.tax2

gg.leg.ko <-
  ggplot(tb.aux.ann.ko, aes(x = 1, y = ko_class, fill = ko_class)) +
  geom_point(shape = 22, size = 3) +
  scale_fill_manual(name = "", values = colors.ko) +
  my.theme.1 +
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.ko <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.ko)); gg.leg.ko

gg.leg.ko.met <-
  ggplot(tb.aux.ann.ko.met, aes(x = 1, y = ko_subclass, fill = ko_subclass)) +
  geom_point(shape = 22, size = 3) +
  scale_fill_manual(name = "", values = colors.ko.met) +
  my.theme.1 +
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 2)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.ko.met <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.ko.met)); gg.leg.ko.met

gg.leg.shape.gt <-
  ggplot(names(shapes.gt) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., shape = .)) + 
  geom_point(size = 2, fill = "black") + 
  scale_shape_manual(values = shapes.gt) + 
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(1, 0, 1, 3)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.shape.gt <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.shape.gt)); gg.leg.shape.gt


gg.leg.all <- 
  gg.leg.gt + 
  gg.leg.et + 
  gg.leg.sx + 
  gg.leg.ag + 
  gg.leg.ft + 
  gg.leg.tax1 + 
  gg.leg.tax2 + 
  gg.leg.ko +
  gg.leg.ko.met + 
  gg.leg.shape.gt + 
  plot_layout(ncol = 1, heights = c(lapply(list(colors.gt, 
                                                colors.et, 
                                                colors.sx, 
                                                colors.ag, 
                                                colors.ft, 
                                                colors.tax1, 
                                                colors.tax2,
                                                colors.ko,
                                                colors.ko.met,
                                                shapes.gt), length)))

gg.leg.all

{
  png(filename = paste0(path.fg.dir, "/legends.png"), width = 5000 * .65, height = 5000 * 2.25, units = "px", res = 1200, type = "cairo")
  
  print(gg.leg.all)
  
  dev.off()
}


# Analysis ---------------------------------------------------------------------


## Venn Diagram ----------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/shared"))) { dir.create(str_glue("{path.fg.dir}/shared"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/shared"))) { dir.create(str_glue("{path.tb.dir}/shared"), recursive = T) }

fun.get.venn <- function(my.tb.glom, my.column) {
  
  tb.venn <-
    my.tb.glom %>%
    select(any_of(my.column), where(is.numeric)) %>%
    column_to_rownames(my.column) %>%
    t() %>%
    data.frame(check.names = F) %>%
    rownames_to_column("sample_id") %>%
    merge(tb.metad, .) %>%
    mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
    mutate(across(where(is.numeric), ~ifelse(. > 0, 1, 0))) %>%
    group_by(Group_tribe) %>%
    summarise(across(.cols = where(is.numeric), ~ sum(.x, na.rm = T)), .groups = "drop") %>%
    column_to_rownames("Group_tribe") %>%
    t() %>%
    data.frame(check.names = F) %>%
    rownames_to_column(var = "ID")
  
  ls.venn <- list(
    `Belgium (n=39)` = tb.venn %>% filter(`Belgium (n=39)` != 0) %>% pull(ID),
    `Bicho-Açu (n=31)` = tb.venn %>% filter(`Bicho-Açu (n=31)` != 0) %>% pull(ID),
    `Curuá (n=20)` = tb.venn %>% filter(`Curuá (n=20)` != 0) %>% pull(ID),
    `Xamakorona (n=27)` = tb.venn %>% filter(`Xamakorona (n=27)` != 0) %>% pull(ID)
  )
  
  gg.venn <-
    ggvenn(ls.venn,
           fill_color = c(colors.gt[["Belgium (n=39)"]],
                          colors.gt[["Bicho-Açu (n=31)"]],
                          colors.gt[["Curuá (n=20)"]],
                          colors.gt[["Xamakorona (n=27)"]]),
           stroke_color = "#00000000",
           stroke_size = 0.5,
           set_name_size = 0,
           fill_alpha = .35,
           text_size = 3.25,
           show_percentage = F) +
    labs(title = my.column) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5)); gg.venn
  
  ls.venn.exc <-
    list(
      `Belgium (n=39)` = setdiff(ls.venn[[1]], Reduce(union, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[4]]))),
      `Bicho-Açu (n=31)` = setdiff(ls.venn[[2]], Reduce(union, list(ls.venn[[1]], ls.venn[[3]], ls.venn[[4]]))),
      `Curuá (n=20)` = setdiff(ls.venn[[3]], Reduce(union, list(ls.venn[[2]], ls.venn[[1]], ls.venn[[4]]))),
      `Xamakorona (n=27)` = setdiff(ls.venn[[4]], Reduce(union, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[1]]))),
      `Yanomami (n=78)` = setdiff(Reduce(intersect, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[4]])), ls.venn[[1]]),
      `Core (n=117)` = Reduce(intersect, list(ls.venn[[1]], ls.venn[[2]], ls.venn[[3]], ls.venn[[4]]))
    )
  
  openxlsx::write.xlsx(x = ls.venn.exc, file = paste0(path.tb.dir, "/shared/venn-any-", str_to_lower(my.column),".xlsx"), rowNames = F)
  
  return(list(gg.venn, ls.venn.exc))
  
}

fun.get.venn.prev <- function(my.tb.glom, my.column, my.prev = .25) {
  
  tb.venn <-
    my.tb.glom %>%
    select(any_of(my.column), where(is.numeric)) %>%
    column_to_rownames(my.column) %>%
    t() %>%
    data.frame(check.names = F) %>%
    rownames_to_column("sample_id") %>%
    merge(tb.metad, .) %>%
    mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
    mutate(across(where(is.numeric), ~ifelse(. > 0, 1, 0))) %>%
    group_by(Group_tribe) %>%
    summarise(across(.cols = where(is.numeric), ~ sum(.x, na.rm = T)), .groups = "drop") %>%
    column_to_rownames("Group_tribe") %>%
    t() %>%
    data.frame(check.names = F) %>%
    rownames_to_column(var = "ID")
  
  ls.venn <- list(
    `Belgium (n=39)` = tb.venn %>% 
      filter(`Belgium (n=39)` >= (tb.metad %>% filter(Group_tribe == "Belgium (n=39)") %>% pull(sample_id) %>% length())*my.prev) %>% 
      pull(ID),
    
    `Bicho-Açu (n=31)` = tb.venn %>% 
      filter(`Bicho-Açu (n=31)` >= (tb.metad %>% filter(Group_tribe == "Bicho-Açu (n=31)") %>% pull(sample_id) %>% length())*my.prev) %>% 
      pull(ID),
    
    `Curuá (n=20)` = tb.venn %>% filter(`Curuá (n=20)` >= (tb.metad %>% filter(Group_tribe == "Curuá (n=20)") %>% pull(sample_id) %>% length())*my.prev) %>% 
      pull(ID),
    
    `Xamakorona (n=27)` = tb.venn %>% filter(`Xamakorona (n=27)` >= (tb.metad %>% filter(Group_tribe == "Xamakorona (n=27)") %>% pull(sample_id) %>% length())*my.prev) %>% 
      pull(ID)
  )
  
  gg.venn <-
    ggvenn(ls.venn,
           fill_color = c(colors.gt[["Belgium (n=39)"]],
                          colors.gt[["Bicho-Açu (n=31)"]],
                          colors.gt[["Curuá (n=20)"]],
                          colors.gt[["Xamakorona (n=27)"]]),
           stroke_color = "#00000000",
           stroke_size = 0.5,
           set_name_size = 0,
           fill_alpha = .35,
           text_size = 3.25,
           show_percentage = F) +
    labs(title = str_glue("{my.column}<br>(≥{my.prev*100}%)")) +
    theme(plot.title = element_markdown(face = "bold", size = 12, hjust = 0.5)); gg.venn
  
  ls.venn.exc <-
    list(
      `Belgium (n=39)` = setdiff(ls.venn[[1]], Reduce(union, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[4]]))),
      `Bicho-Açu (n=31)` = setdiff(ls.venn[[2]], Reduce(union, list(ls.venn[[1]], ls.venn[[3]], ls.venn[[4]]))),
      `Curuá (n=20)` = setdiff(ls.venn[[3]], Reduce(union, list(ls.venn[[2]], ls.venn[[1]], ls.venn[[4]]))),
      `Xamakorona (n=27)` = setdiff(ls.venn[[4]], Reduce(union, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[1]]))),
      `Yanomami (n=78)` = setdiff(Reduce(intersect, list(ls.venn[[2]], ls.venn[[3]], ls.venn[[4]])), ls.venn[[1]]),
      `Core (n=117)` = Reduce(intersect, list(ls.venn[[1]], ls.venn[[2]], ls.venn[[3]], ls.venn[[4]]))
    )
  
  openxlsx::write.xlsx(x = ls.venn.exc, file = paste0(path.tb.dir, str_glue("/shared/venn-prev{my.prev*100}-"), str_to_lower(my.column),".xlsx"), rowNames = F)
  
  return(list(gg.venn, ls.venn.exc))
  
}

tb.ko.counts

gg.venn.any <- fun.get.venn(tb.ko.counts, "ko_id"); gg.venn.any
gg.venn.50 <- fun.get.venn.prev(tb.ko.counts, "ko_id", .5); gg.venn.50
gg.venn.90 <- fun.get.venn.prev(tb.ko.counts, "ko_id", .9); gg.venn.90

gg.venn <- 
  gg.venn.any[[1]] + 
  gg.venn.50[[1]] +
  gg.venn.90[[1]] + 
  plot_layout(nrow = 1)


{
  png(filename = paste0(path.fg.dir, "/shared/venn.png"), width = 5000 * 3, height = 5000 * .75, units = "px", res = 1200, type = "cairo")
  
  print(gg.venn)
  
  dev.off()
  }

rm(list = ls(pattern = "[.]?venn[.]?"))


## Alpha diversity -------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/diversity"))) { dir.create(str_glue("{path.fg.dir}/diversity"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/diversity"))) { dir.create(str_glue("{path.tb.dir}/diversity"), recursive = T) }

ls.glom.ps <- list("KEGG Orthologs" = ps.table)

ls.glom.tb <- list(
  
  "KEGG Orthologs" = merge(tax_table(ls.glom.ps[["KEGG Orthologs"]]), otu_table(ls.glom.ps[["KEGG Orthologs"]]), by = "row.names", all = T)[-1]
  
)

ranks <- c("KEGG Orthologs")

fun.get.alpha.div.ps <- function(my.ps.table.ls) {
  
  tmp.ls <- list()
  
  for (i in seq_along(my.ps.table.ls)) {
    
    tmp.ls[[names(my.ps.table.ls)[[i]]]] <- 
      microbiome::alpha(my.ps.table.ls[[i]], index = c("observed", "diversity_shannon", "diversity_gini_simpson")) %>% 
      select(observed, diversity_shannon, diversity_gini_simpson) %>% 
      rename("Richness" = 1, "Shannon index" = 2, "Gini-Simpson" = 3) %>% 
      rownames_to_column("sample_id") %>% 
      pivot_longer(cols = where(is.numeric), names_to = "var", values_to = "value") %>%
      mutate(var = factor(var, c("Richness", "Shannon index", "Gini-Simpson"))) %>%
      mutate(value = replace_na(value, 0)) %>%
      mutate(rank = names(my.ps.table.ls)[[i]]) %>%
      merge(tb.metad, .) %>%
      arrange(var) 
    
  }; rm(i)
  
  return(bind_rows(tmp.ls))
  
}

tb.adiv <- fun.get.alpha.div.ps(ls.glom.ps)

# Group

ls.adiv.summ <- list()
ls.adiv.kruskal <- list()
ls.adiv.compm <- list()
ls.adiv.gg <- list()

for (i in ranks) {
  
  tmp.adiv <- tb.adiv %>% filter(rank == i)
  
  ls.adiv.summ[[i]] <- 
    fun.get.summary(tb = tmp.adiv,
                    gp_comp = "Group_tribe", 
                    gp_facet = "var",
                    value_var = "value") %>% 
    mutate(rank = i); ls.adiv.summ[[i]]
  
  ls.adiv.kruskal[[i]] <- 
    fun.get.kruskal(tb = tmp.adiv, 
                    gp_comp = "Group", 
                    gp_facet = "var", 
                    value_var = "value") %>% 
    mutate(rank = i); ls.adiv.kruskal[[i]]
  
  ls.adiv.compm[[i]] <- 
    fun.get.wilcox(tb = tmp.adiv, 
                   gp_comp = "Group", 
                   gp_facet = "var", 
                   value_var = "value", 
                   tb.stat = ls.adiv.kruskal[[i]], 
                   p_adjust_method = "fdr") %>% 
    mutate(rank = i); ls.adiv.compm[[i]]
  
  ls.adiv.gg[[i]] <- 
    fun.get.boxp.compm.group(tb = tmp.adiv, 
                             tb.compm = ls.adiv.compm[[i]], 
                             tb.kruskal = ls.adiv.kruskal[[i]],
                             gp_facet = "var", 
                             gp_comp = "Group",
                             gp_fill = "Group_tribe",
                             value_var = "value",
                             only.sig = T,
                             alpha = 0.1, 
                             label.type = "star", 
                             color.set = colors.gt) + 
    labs(title = paste0(i, "<br>")) + 
    theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
          axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8))
  
  print(ls.adiv.gg[[i]] )
  
}; rm(i)


# Saving graphs
{
  png(filename = paste0(path.fg.dir, "/diversity/alpha-group.png"), width = 5000 * 1.35, height = 5000 * 0.8, units = "px", res = 1200, type = "cairo")
  
  print(wrap_plots(ls.adiv.gg) + plot_layout(ncol = 1))
  
  dev.off()
}


ls.adiv <- list(
  
  "Measures" = tb.adiv,
  
  "Summary" = ls.adiv.summ %>% bind_rows(),
  
  "Kruskal" = ls.adiv.kruskal %>% bind_rows(),
  
  "post-hoc" = ls.adiv.compm %>% bind_rows()
  
)

openxlsx::write.xlsx(x = ls.adiv, file = paste0(path.tb.dir, "/diversity/alpha-group.xlsx"), rowNames = F)

# Ethnicity

ls.adiv.summ <- list()
ls.adiv.compm <- list()
ls.adiv.gg <- list()

for (i in ranks) {
  
  tmp.adiv <- tb.adiv %>% filter(rank == i) %>% mutate(Ethnicity2 = str_replace(Ethnicity, " \\(", "<br>("))
  
  ls.adiv.summ[[i]] <- 
    fun.get.summary(tb = tmp.adiv,
                    gp_comp = "Ethnicity2", 
                    gp_facet = "var",
                    value_var = "value") %>% 
    mutate(rank = i); ls.adiv.summ[[i]]
  
  ls.adiv.compm[[i]] <- 
    fun.get.wilcox(tb = tmp.adiv, 
                   gp_comp = "Ethnicity2", 
                   gp_facet = "var", 
                   value_var = "value",
                   p_adjust_method = "fdr") %>% 
    mutate(rank = i); ls.adiv.compm[[i]]
  
  ls.adiv.gg[[i]] <- 
    fun.get.boxp.compm.pair(tb = tmp.adiv, 
                            tb.compm = ls.adiv.compm[[i]], 
                            gp_facet = "var", 
                            gp_comp = "Ethnicity2",
                            gp_fill = "Ethnicity",
                            value_var = "value",
                            only.sig = T,
                            alpha = 0.1, 
                            label.type = "star", 
                            color.set = colors.et) + 
    labs(title = paste0(i, "<br>")) + 
    theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
          axis.text.x = element_markdown(lineheight = 1.15))
  
  print(ls.adiv.gg[[i]] )
  
}; rm(i)


# Saving graphs
{
  png(filename = paste0(path.fg.dir, "/diversity/alpha-ethnicity.png"), width = 5000 * 1.35, height = 5000 * 0.75, units = "px", res = 1200, type = "cairo")
  
  print(wrap_plots(ls.adiv.gg) + plot_layout(ncol = 1))
  
  dev.off()
}


ls.adiv <- list(
  
  "Measures" = tb.adiv,
  
  "Summary" = ls.adiv.summ %>% bind_rows(),
  
  "Wilcoxon" = ls.adiv.compm %>% bind_rows()
  
)

openxlsx::write.xlsx(x = ls.adiv, file = paste0(path.tb.dir, "/diversity/alpha-ethnicity.xlsx"), rowNames = F)

rm(list = ls(pattern = "adiv"))


## Beta diversity ----------------------------------------------------------


# Group_tribe

fun.get.beta.div.group <- function(my.glom.ps, my.dist = "bray") {
  
  my.glom.tb <- merge(tax_table(my.glom.ps), otu_table(my.glom.ps), by = "row.names", all = T) %>% select(-c(Kingdom:Species))
  
  my.metad <- filter(tb.metad, sample_id %in% sample_names(my.glom.ps))
  
  pcoa.factors <- my.metad
  
  pcoa.values <- 
    my.glom.tb %>% 
    rename("taxa" = 1) %>% 
    column_to_rownames("taxa") %>% 
    select(my.metad$sample_id) %>% 
    mutate(across(where(is.numeric), ~replace_na(., 0))) %>% 
    t()
  
  if (my.dist == "euclidean") {
    
    pcoa.dist <- phyloseq::distance(my.glom.ps, my.dist)
    
  } else {
    
    pcoa.dist <- phyloseq::distance(phyloseq_standardize_otu_abundance(physeq = my.glom.ps, method = 'total'), my.dist)
    
  }
  
  pcoa.cmds <- cmdscale(pcoa.dist, eig = TRUE, k = 3)
  
  pcoa.site.score <- 
    data.frame(pcoa.cmds$points) %>% 
    rename("PCoA1" = 1, "PCoA2" = 2, "PCoA3" = 3) %>% 
    rownames_to_column("sample_id") %>% 
    merge(., my.metad)
  
  pcoa.perma.comp <- adonis2(pcoa.dist ~ Group_tribe, data = my.metad, method = my.dist, permutations = 9999, seed = 123, by = "terms")
  
  pcoa.perma.df.comp <- 
    pcoa.perma.comp %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column() %>% 
    dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
    mutate(Source = str_to_title(Source),
           sig = case_when(
             P <= 0.001 ~ "***",
             P <= 0.01 ~ "**",
             P <= 0.05 ~ "*",
             P <= 0.1 ~ "~",
             .default = "ns"))
  
  pcoa.perma.ph <- pairwiseAdonis::pairwise.adonis2(pcoa.dist ~ Group_tribe, data = my.metad, p.adjust.m = "fdr", perm = 9999)
  
  pcoa.perma.ph <- 
    bind_rows(pcoa.perma.ph) %>% 
    select(-parent_call) %>% 
    t() %>% 
    data.frame(check.names = T) %>% 
    rename(Model = 1, Residual = 2, Total = 3) %>% 
    rownames_to_column("comparison") %>% 
    separate_wider_delim(cols = comparison, delim = ".", names = c("comparison", "tmp")) %>% 
    pivot_longer(cols = -c(comparison, tmp), names_to = "component", values_to = "value") %>% 
    pivot_wider(names_from = "tmp", values_from = "value") %>% 
    separate_wider_delim(cols = comparison, delim = "_vs_", names = c("group1", "group2")); pcoa.perma.ph
  
  # Axes 1:2
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA2, color = Group_tribe, fill = Group_tribe),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA2, fill = Group_tribe), 
               color = "white", shape = 21, size = 2.25, alpha = 1) +
    annotate("richtext", x = Inf, y = -Inf, size = 2.5,
             label = paste0("PERMANOVA: *R*<sup>2</sup> = ", round(pcoa.perma.df.comp[1, "R2"], 2), "; *p* = ", ifelse(pcoa.perma.df.comp[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(pcoa.perma.df.comp[1, "P"], 3)))),
             fill = NA, label.color = NA, hjust = 1, vjust = 0, color = "black") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_color_manual(values = colors.gt) +
    scale_fill_manual(values = colors.gt) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA2 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[2], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes12
  
  gg.pcoa.axes12.param <- ggplot_build(gg.pcoa.axes12)
  gg.pcoa.axes12.param.ylimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes12.param.xlimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes12 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA2"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.summary.axes12 <-
    fun.get.summary(tb = pcoa.site.score.longer.axes12,
                    gp_comp = "Group_tribe", 
                    gp_facet = "var",
                    value_var = "value")
  
  pcoa.site.score.kruskal.axes12 <- 
    fun.get.kruskal(tb = pcoa.site.score.longer.axes12, gp_comp = "Group_tribe", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.posthoc.axes12 <- 
    fun.get.wilcox(tb = pcoa.site.score.longer.axes12, 
                   tb.stat = pcoa.site.score.kruskal.axes12,
                   gp_comp = "Group_tribe", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Group_tribe)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.xlimits[1], gg.pcoa.axes12.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.gt) + 
    scale_color_manual(values = colors.gt) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes12
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA2") %>% 
    ggplot(., aes(y = value, fill = Group_tribe)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.ylimits[1], gg.pcoa.axes12.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.gt) + 
    scale_color_manual(values = colors.gt) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes12
  
  # Axes 1:3
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA3, color = Group_tribe, fill = Group_tribe),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA3, fill = Group_tribe), 
               color = "white", shape = 21, size = 2.25, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_color_manual(values = colors.gt) +
    scale_fill_manual(values = colors.gt) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA3 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[3], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes13
  
  gg.pcoa.axes13.param <- ggplot_build(gg.pcoa.axes13)
  gg.pcoa.axes13.param.ylimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes13.param.xlimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes13 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA3"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.summary.axes13 <-
    fun.get.summary(tb = pcoa.site.score.longer.axes13,
                    gp_comp = "Group_tribe", 
                    gp_facet = "var",
                    value_var = "value")
  
  pcoa.site.score.kruskal.axes13 <- 
    fun.get.kruskal(tb = pcoa.site.score.longer.axes13, gp_comp = "Group_tribe", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.posthoc.axes13 <- 
    fun.get.wilcox(tb = pcoa.site.score.longer.axes13, 
                   tb.stat = pcoa.site.score.kruskal.axes13,
                   gp_comp = "Group_tribe", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Group_tribe)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.xlimits[1], gg.pcoa.axes13.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.gt) + 
    scale_color_manual(values = colors.gt) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes13
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA3") %>% 
    ggplot(., aes(y = value, fill = Group_tribe)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.ylimits[1], gg.pcoa.axes13.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.gt) + 
    scale_color_manual(values = colors.gt) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes13
  
  gg.pcoa.panel <- 
    gg.pcoa.pc1.compm.axes12 + (plot_spacer() + theme_void()) + (plot_spacer() + theme_void()) + gg.pcoa.pc1.compm.axes13 + (plot_spacer() + theme_void()) +
    
    gg.pcoa.axes12 + gg.pcoa.pc2.compm.axes12 + (plot_spacer() + theme_void()) + gg.pcoa.axes13 + gg.pcoa.pc2.compm.axes13 + 
    
    plot_layout(ncol = 5, heights = c(.2, .8), widths = c(.8, .2, .05, .8, .2)); gg.pcoa.panel
  
  
  {
    png(filename = paste0(path.fg.dir, "/diversity/beta-div-group-panel-", str_to_lower(my.dist), ".png"), width = 5000 * 1.75, height = 5000 * .85, units = "px", res = 1200, type = "cairo")
    
    print(gg.pcoa.panel)
    
    dev.off()
  }
  
  pcoa.disp <- 
    betadisper(d = pcoa.dist, group = my.metad$Group_tribe, type = "centroid")$distances %>% 
    data.frame(check.names = F) %>% 
    dplyr::rename("value" = ".") %>% 
    rownames_to_column("sample_id") %>% 
    merge(my.metad, .) %>% 
    mutate(var = "Within-group<br>dispersion")
  
  pcoa.disp.summary <- 
    fun.get.summary(tb = pcoa.disp, gp_comp = "Group_tribe", gp_facet = "var", value_var = "value")
  
  pcoa.disp.kruskal <-
    fun.get.kruskal(tb = pcoa.disp, gp_comp = "Group", gp_facet = "var", value_var = "value")
  
  pcoa.disp.posthoc <-
    fun.get.wilcox(tb = pcoa.disp, gp_comp = "Group", gp_facet = "var", value_var = "value",
                   p_adjust_method = "fdr", conf_level = 0.95, tb.stat = pcoa.disp.kruskal, alpha.global = 0.05)
  
  gg.pcoa.disp <- 
    fun.get.boxp.compm.group(tb = pcoa.disp, 
                             tb.compm = pcoa.disp.posthoc,
                             tb.kruskal = pcoa.disp.kruskal,
                             gp_facet = "var", 
                             gp_comp = "Group",
                             gp_fill = "Group_tribe",
                             value_var = "value",
                             only.sig = T,
                             alpha = 0.1, 
                             label.type = "star", color.set = colors.gt) +
    theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); gg.pcoa.disp
  
  {
    png(filename = paste0(path.fg.dir, "/diversity/beta-div-group-betadisp-", str_to_lower(my.dist), ".png"), width = 5000 * .45, height = 5000 * .7, units = "px", res = 1200, type = "cairo")
    
    print(gg.pcoa.disp)
    
    dev.off()
  }
  
  ls.pcoa <-
    
    list(
      
      "PERMANOVA" = pcoa.perma.df.comp,
      
      "PERMANOVA (post-hoc)" = pcoa.perma.ph,
      
      "PC1 (Summary)" = pcoa.site.score.posthoc.axes12 %>% filter(var == "PCoA1"),
      "PC2 (Summary)" = pcoa.site.score.posthoc.axes12 %>% filter(var == "PCoA2"),
      "PC3 (Summary)" = pcoa.site.score.posthoc.axes13 %>% filter(var == "PCoA3"),
      
      "Dispersion (Measures)" = pcoa.disp,
      "Dispersion (Summary)" = pcoa.disp.summary,
      "Dispersion (Kruskal)" = pcoa.disp.kruskal,
      "Dispersion (post-hoc)" = pcoa.disp.posthoc
      
    )
  
  openxlsx::write.xlsx(x = ls.pcoa, file = paste0(path.tb.dir, "/diversity/beta-div-group-", str_to_lower(my.dist), ".xlsx"), rowNames = F)
  
}

fun.get.beta.div.group(my.glom.ps = ps.table, my.dist = "bray")
fun.get.beta.div.group(my.glom.ps = ps.table, my.dist = "jaccard")
fun.get.beta.div.group(my.glom.ps = microbiome::transform(ps.table, "clr"), my.dist = "euclidean")

rm(list = ls(pattern = "[.]?beta[.]?"))
rm(list = ls(pattern = "[.]?bdiv[.]?"))
rm(list = ls(pattern = "[.]?pcoa[.]?"))

# Ethnicity

fun.get.beta.div.ethnicity <- function(my.glom.ps, my.dist = "bray") {
  
  my.glom.tb <- merge(tax_table(my.glom.ps), otu_table(my.glom.ps), by = "row.names", all = T) %>% select(-c(Kingdom:Species))
  
  my.metad <- filter(tb.metad, sample_id %in% sample_names(my.glom.ps))
  
  pcoa.factors <- my.metad
  
  pcoa.values <- 
    my.glom.tb %>% 
    rename("taxa" = 1) %>% 
    column_to_rownames("taxa") %>% 
    select(my.metad$sample_id) %>% 
    mutate(across(where(is.numeric), ~replace_na(., 0))) %>% 
    t()
  
  if (my.dist == "euclidean") {
    
    pcoa.dist <- phyloseq::distance(my.glom.ps, my.dist)
    
  } else {
    
    pcoa.dist <- phyloseq::distance(phyloseq_standardize_otu_abundance(physeq = my.glom.ps, method = 'total'), my.dist)
    
  }
  
  pcoa.cmds <- cmdscale(pcoa.dist, eig = TRUE, k = 3)
  
  pcoa.site.score <- 
    data.frame(pcoa.cmds$points) %>% 
    rename("PCoA1" = 1, "PCoA2" = 2, "PCoA3" = 3) %>% 
    rownames_to_column("sample_id") %>% 
    merge(., my.metad)
  
  pcoa.perma.comp <- adonis2(pcoa.dist ~ Ethnicity, data = my.metad, method = my.dist, permutations = 9999, seed = 123, by = "terms")
  
  pcoa.perma.df.comp <- 
    pcoa.perma.comp %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column() %>% 
    dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
    mutate(Source = str_to_title(Source),
           sig = case_when(
             P <= 0.001 ~ "***",
             P <= 0.01 ~ "**",
             P <= 0.05 ~ "*",
             P <= 0.1 ~ "~",
             .default = "ns"))
  
  pcoa.perma.ph <- pairwiseAdonis::pairwise.adonis2(pcoa.dist ~ Ethnicity, data = my.metad, p.adjust.m = "fdr", perm = 9999)
  
  pcoa.perma.ph <- 
    bind_rows(pcoa.perma.ph) %>% 
    select(-parent_call) %>% 
    t() %>% 
    data.frame(check.names = T) %>% 
    rename(Model = 1, Residual = 2, Total = 3) %>% 
    rownames_to_column("comparison") %>% 
    separate_wider_delim(cols = comparison, delim = ".", names = c("comparison", "tmp")) %>% 
    pivot_longer(cols = -c(comparison, tmp), names_to = "component", values_to = "value") %>% 
    pivot_wider(names_from = "tmp", values_from = "value") %>% 
    separate_wider_delim(cols = comparison, delim = "_vs_", names = c("group1", "group2")); pcoa.perma.ph
  
  # Axes 1:2
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA2, color = Ethnicity, fill = Ethnicity),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA2, fill = Ethnicity), 
               color = "white", shape = 21, size = 2.25, alpha = 1) +
    annotate("richtext", x = Inf, y = -Inf, size = 2.5,
             label = paste0("PERMANOVA: *R*<sup>2</sup> = ", round(pcoa.perma.df.comp[1, "R2"], 2), "; *p* = ", ifelse(pcoa.perma.df.comp[1, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(pcoa.perma.df.comp[1, "P"], 3)))),
             fill = NA, label.color = NA, hjust = 1, vjust = 0, color = "black") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_color_manual(values = colors.et) +
    scale_fill_manual(values = colors.et) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA2 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[2], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes12
  
  gg.pcoa.axes12.param <- ggplot_build(gg.pcoa.axes12)
  gg.pcoa.axes12.param.ylimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes12.param.xlimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes12 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA2"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.summary.axes12 <-
    fun.get.summary(tb = pcoa.site.score.longer.axes12,
                    gp_comp = "Ethnicity", 
                    gp_facet = "var",
                    value_var = "value")
  
  pcoa.site.score.kruskal.axes12 <- 
    fun.get.kruskal(tb = pcoa.site.score.longer.axes12, gp_comp = "Ethnicity", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.posthoc.axes12 <- 
    fun.get.wilcox(tb = pcoa.site.score.longer.axes12, 
                   tb.stat = pcoa.site.score.kruskal.axes12,
                   gp_comp = "Ethnicity", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Ethnicity)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.xlimits[1], gg.pcoa.axes12.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.et) + 
    scale_color_manual(values = colors.et) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes12
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA2") %>% 
    ggplot(., aes(y = value, fill = Ethnicity)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.ylimits[1], gg.pcoa.axes12.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.et) + 
    scale_color_manual(values = colors.et) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes12
  
  # Axes 1:3
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA3, color = Ethnicity, fill = Ethnicity),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA3, fill = Ethnicity), 
               color = "white", shape = 21, size = 2.25, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_color_manual(values = colors.et) +
    scale_fill_manual(values = colors.et) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA3 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[3], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes13
  
  gg.pcoa.axes13.param <- ggplot_build(gg.pcoa.axes13)
  gg.pcoa.axes13.param.ylimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes13.param.xlimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes13 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA3"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.summary.axes13 <-
    fun.get.summary(tb = pcoa.site.score.longer.axes13,
                    gp_comp = "Ethnicity", 
                    gp_facet = "var",
                    value_var = "value")
  
  pcoa.site.score.kruskal.axes13 <- 
    fun.get.kruskal(tb = pcoa.site.score.longer.axes13, gp_comp = "Ethnicity", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.posthoc.axes13 <- 
    fun.get.wilcox(tb = pcoa.site.score.longer.axes13, 
                   tb.stat = pcoa.site.score.kruskal.axes13,
                   gp_comp = "Ethnicity", gp_facet = "var", value_var = "value")
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Ethnicity)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.xlimits[1], gg.pcoa.axes13.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.et) + 
    scale_color_manual(values = colors.et) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes13
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA3") %>% 
    ggplot(., aes(y = value, fill = Ethnicity)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.ylimits[1], gg.pcoa.axes13.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.et) + 
    scale_color_manual(values = colors.et) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes13
  
  gg.pcoa.panel <- 
    gg.pcoa.pc1.compm.axes12 + (plot_spacer() + theme_void()) + (plot_spacer() + theme_void()) + gg.pcoa.pc1.compm.axes13 + (plot_spacer() + theme_void()) +
    
    gg.pcoa.axes12 + gg.pcoa.pc2.compm.axes12 + (plot_spacer() + theme_void()) + gg.pcoa.axes13 + gg.pcoa.pc2.compm.axes13 + 
    
    plot_layout(ncol = 5, heights = c(.2, .8), widths = c(.8, .2, .05, .8, .2)); gg.pcoa.panel
  
  
  {
    png(filename = paste0(path.fg.dir, "/diversity/beta-div-ethnicity-panel-", str_to_lower(my.dist), ".png"), width = 5000 * 1.75, height = 5000 * .85, units = "px", res = 1200, type = "cairo")
    
    print(gg.pcoa.panel)
    
    dev.off()
  }
  
  pcoa.disp <- 
    betadisper(d = pcoa.dist, group = my.metad$Ethnicity, type = "centroid")$distances %>% 
    data.frame(check.names = F) %>% 
    dplyr::rename("value" = ".") %>% 
    rownames_to_column("sample_id") %>% 
    merge(my.metad, .) %>% 
    mutate(var = "Within-group<br>dispersion") %>% 
    mutate(Ethnicity2 = str_replace(Ethnicity, " \\(", "<br>("))
  
  pcoa.disp.summary <- 
    fun.get.summary(tb = pcoa.disp, gp_comp = "Ethnicity2", gp_facet = "var", value_var = "value")
  
  pcoa.disp.posthoc <-
    fun.get.wilcox(tb = pcoa.disp, gp_comp = "Ethnicity2", gp_facet = "var", value_var = "value",
                   p_adjust_method = "fdr", conf_level = 0.95, alpha.global = 0.05)
  
  gg.pcoa.disp <- 
    fun.get.boxp.compm.pair(tb = pcoa.disp, 
                            tb.compm = pcoa.disp.posthoc,
                            gp_facet = "var", 
                            gp_comp = "Ethnicity2",
                            gp_fill = "Ethnicity",
                            value_var = "value",
                            only.sig = T,
                            alpha = 0.1, 
                            label.type = "star", color.set = colors.et) +
    theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
          axis.text.x = element_markdown(lineheight = 1.15)); gg.pcoa.disp
  
  {
    png(filename = paste0(path.fg.dir, "/diversity/beta-div-ethnicity-betadisp-", str_to_lower(my.dist), ".png"), width = 5000 * .5, height = 5000 * .7, units = "px", res = 1200, type = "cairo")
    
    print(gg.pcoa.disp)
    
    dev.off()
  }
  
  ls.pcoa <-
    
    list(
      
      "PERMANOVA" = pcoa.perma.df.comp,
      
      "PERMANOVA (post-hoc)" = pcoa.perma.ph,
      
      "PC1 (Summary)" = pcoa.site.score.posthoc.axes12 %>% filter(var == "PCoA1"),
      "PC2 (Summary)" = pcoa.site.score.posthoc.axes12 %>% filter(var == "PCoA2"),
      "PC3 (Summary)" = pcoa.site.score.posthoc.axes13 %>% filter(var == "PCoA3"),
      
      "Dispersion (Measures)" = pcoa.disp,
      "Dispersion (Summary)" = pcoa.disp.summary,
      "Dispersion (Wilcoxon)" = pcoa.disp.posthoc
      
    )
  
  openxlsx::write.xlsx(x = ls.pcoa, file = paste0(path.tb.dir, "/diversity/beta-div-ethnicity-", str_to_lower(my.dist), ".xlsx"), rowNames = F)
  
}

fun.get.beta.div.ethnicity(my.glom.ps = ps.table, my.dist = "bray")
fun.get.beta.div.ethnicity(my.glom.ps = ps.table, my.dist = "jaccard")
fun.get.beta.div.ethnicity(my.glom.ps = microbiome::transform(ps.table, "clr"), my.dist = "euclidean")

rm(list = ls(pattern = "[.]?beta[.]?"))
rm(list = ls(pattern = "[.]?bdiv[.]?"))
rm(list = ls(pattern = "[.]?pcoa[.]?"))

# Confounders

fun.get.beta.div.confounders <- function(my.glom.ps, my.dist = "bray") {
  
  my.glom.tb <- merge(tax_table(my.glom.ps), otu_table(my.glom.ps), by = "row.names", all = T) %>% select(-c(Kingdom:Species))
  
  my.metad <- filter(tb.metad, sample_id %in% sample_names(my.glom.ps))
  
  pcoa.factors <- my.metad
  
  pcoa.values <- 
    my.glom.tb %>% 
    rename("taxa" = 1) %>% 
    column_to_rownames("taxa") %>% 
    select(my.metad$sample_id) %>% 
    mutate(across(where(is.numeric), ~replace_na(., 0))) %>% 
    t()
  
  if (my.dist == "euclidean") {
    
    pcoa.dist <- phyloseq::distance(my.glom.ps, my.dist)
    
  } else {
    
    pcoa.dist <- phyloseq::distance(phyloseq_standardize_otu_abundance(physeq = my.glom.ps, method = 'total'), my.dist)
    
  }
  
  pcoa.cmds <- cmdscale(pcoa.dist, eig = TRUE, k = 3)
  
  pcoa.site.score <- 
    data.frame(pcoa.cmds$points) %>% 
    rename("PCoA1" = 1, "PCoA2" = 2, "PCoA3" = 3) %>% 
    rownames_to_column("sample_id") %>% 
    merge(., my.metad)
  
  # Sex
  
  pcoa.perma.comp.1 <- adonis2(pcoa.dist ~ Group_tribe * Sex, data = my.metad, method = my.dist, permutations = 9999, seed = 123, by = "terms")
  
  pcoa.perma.df.comp.1 <- 
    pcoa.perma.comp.1 %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column() %>% 
    dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
    mutate(Source = str_to_title(Source),
           sig = case_when(
             P <= 0.001 ~ "***",
             P <= 0.01 ~ "**",
             P <= 0.05 ~ "*",
             P <= 0.1 ~ "~",
             .default = "ns"))
  
  # Axes 1:2
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA2, color = Sex, fill = Sex),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA2, fill = Sex, shape = Group_tribe), 
               color = "white", size = 2.25, alpha = 1) +
    annotate("richtext", x = Inf, y = -Inf, size = 2.5,
             label = paste0("PERMANOVA: *R*<sup>2</sup> = ", round(pcoa.perma.df.comp.1[3, "R2"], 2), "; *p* = ", ifelse(pcoa.perma.df.comp.1[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(pcoa.perma.df.comp.1[3, "P"], 3)))),
             fill = NA, label.color = NA, hjust = 1, vjust = 0, color = "black") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_shape_manual(values = c(21, 22, 23, 24)) +
    scale_color_manual(values = colors.sx) +
    scale_fill_manual(values = colors.sx) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA2 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[2], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes12
  
  gg.pcoa.axes12.param <- ggplot_build(gg.pcoa.axes12)
  gg.pcoa.axes12.param.ylimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes12.param.xlimits <- gg.pcoa.axes12.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes12 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA2"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Sex)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.xlimits[1], gg.pcoa.axes12.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.sx) + 
    scale_color_manual(values = colors.sx) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes12
  
  pcoa.site.score.longer.axes12 %>% 
    filter(var == "PCoA2") %>% 
    ggplot(., aes(y = value, fill = Sex)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes12.param.ylimits[1], gg.pcoa.axes12.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.sx) + 
    scale_color_manual(values = colors.sx) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes12
  
  # Age
  
  pcoa.perma.comp.2 <- adonis2(pcoa.dist ~ Group_tribe * Age_group, data = my.metad, method = my.dist, permutations = 9999, seed = 123, by = "terms")
  
  pcoa.perma.df.comp.2 <- 
    pcoa.perma.comp.2 %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column() %>% 
    dplyr::rename("Source" = 1, "DF" = 2, "SS" = 3, "F" = 5, "P" = 6) %>% 
    mutate(Source = str_to_title(Source),
           sig = case_when(
             P <= 0.001 ~ "***",
             P <= 0.01 ~ "**",
             P <= 0.05 ~ "*",
             P <= 0.1 ~ "~",
             .default = "ns"))
  
  
  # Axes 1:3
  
  ggplot() +
    stat_ellipse(data = pcoa.site.score,
                 aes(x = PCoA1, y = PCoA2, color = Age_group, fill = Age_group),
                 geom = "polygon", linetype = "dashed", linewidth = 0.25, alpha = .05, show.legend = F, type = "norm") +
    geom_point(pcoa.site.score, 
               mapping = aes(x = PCoA1, y = PCoA2, fill = Age_group, shape = Group_tribe), 
               color = "white", size = 2.25, alpha = 1) +
    annotate("richtext", x = Inf, y = -Inf, size = 2.5,
             label = paste0("PERMANOVA: *R*<sup>2</sup> = ", round(pcoa.perma.df.comp.2[3, "R2"], 2), "; *p* = ", ifelse(pcoa.perma.df.comp.2[3, "P"] < 0.001, "<0.001", sprintf("%1.3f", round(pcoa.perma.df.comp.2[3, "P"], 3)))),
             fill = NA, label.color = NA, hjust = 1, vjust = 0, color = "black") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted") +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    my.theme.2 +
    scale_shape_manual(values = c(21, 22, 23, 24)) +
    scale_color_manual(values = colors.ag) +
    scale_fill_manual(values = colors.ag) +
    labs(x = paste0("<br>PCoA1 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[1], "%)"),
         y = paste0("PCoA2 (", round(pcoa.cmds$eig / sum(pcoa.cmds$eig) * 100, 2)[2], "%)<br>")) + 
    theme(plot.subtitle = element_blank(),
          legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.axes13
  
  gg.pcoa.axes13.param <- ggplot_build(gg.pcoa.axes13)
  gg.pcoa.axes13.param.ylimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$y$continuous_range
  gg.pcoa.axes13.param.xlimits <- gg.pcoa.axes13.param$layout$panel_params[[1]]$x$continuous_range
  
  pcoa.site.score.longer.axes13 <- 
    pcoa.site.score %>% 
    pivot_longer(cols = c("PCoA1", "PCoA2"), names_to = "var", values_to = "value") %>% 
    distinct()
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA1") %>% 
    ggplot(., aes(y = value, fill = Age_group)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = .25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.xlimits[1], gg.pcoa.axes13.param.xlimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.ag) + 
    scale_color_manual(values = colors.ag) + 
    coord_flip() + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc1.compm.axes13
  
  pcoa.site.score.longer.axes13 %>% 
    filter(var == "PCoA2") %>% 
    ggplot(., aes(y = value, fill = Age_group)) +
    geom_density(alpha = .25, linewidth = .35, color = "white") + 
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted") +
    scale_y_continuous(limits = c(gg.pcoa.axes13.param.ylimits[1], gg.pcoa.axes13.param.ylimits[2]), expand = c(0, 0)) +
    scale_fill_manual(values = colors.ag) + 
    scale_color_manual(values = colors.ag) + 
    theme_void() +
    theme(legend.position = "none",
          plot.margin = unit(c(0, 0, 0, 0), 'cm')) -> gg.pcoa.pc2.compm.axes13
  
  gg.pcoa.panel <- 
    gg.pcoa.pc1.compm.axes12 + (plot_spacer() + theme_void()) + (plot_spacer() + theme_void()) + gg.pcoa.pc1.compm.axes13 + (plot_spacer() + theme_void()) +
    
    gg.pcoa.axes12 + gg.pcoa.pc2.compm.axes12 + (plot_spacer() + theme_void()) + gg.pcoa.axes13 + gg.pcoa.pc2.compm.axes13 + 
    
    plot_layout(ncol = 5, heights = c(.2, .8), widths = c(.8, .2, .05, .8, .2)); gg.pcoa.panel
  
  
  {
    png(filename = paste0(path.fg.dir, "/diversity/beta-div-confounders-panel-", str_to_lower(my.dist), ".png"), width = 5000 * 1.75, height = 5000 * .85, units = "px", res = 1200, type = "cairo")
    
    print(gg.pcoa.panel)
    
    dev.off()
  }
  
  ls.pcoa <-
    
    list(
      
      "PERMANOVA (Sex)" = pcoa.perma.df.comp.1,
      "PERMANOVA (Age)" = pcoa.perma.df.comp.2 
    )
  
  openxlsx::write.xlsx(x = ls.pcoa, file = paste0(path.tb.dir, "/diversity/beta-div-confounders-", str_to_lower(my.dist), ".xlsx"), rowNames = F)
  
}

fun.get.beta.div.confounders(my.glom.ps = ps.table, my.dist = "bray")
fun.get.beta.div.confounders(my.glom.ps = ps.table, my.dist = "jaccard")
fun.get.beta.div.confounders(my.glom.ps = microbiome::transform(ps.table, "clr"), my.dist = "euclidean")

rm(list = ls(pattern = "[.]?beta[.]?"))
rm(list = ls(pattern = "[.]?bdiv[.]?"))
rm(list = ls(pattern = "[.]?pcoa[.]?"))

## Profiles --------------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/profiles"))) { dir.create(str_glue("{path.fg.dir}/profiles"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/profiles"))) { dir.create(str_glue("{path.tb.dir}/profiles"), recursive = T) }

tb.work.fun.ko <-
  tb.work %>% 
  select(ortholog_id, any_of(tb.metad$sample_id)) %>%
  group_by(ortholog_id) %>%
  summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop") %>%
  merge(tb.ann, ., all.y = T) %>%
  separate_longer_delim(., ko_id, delim = ",") %>%
  merge(., tb.aux.ann.ko.def, all.x = T) %>%
  select(ortholog_id, starts_with("ko_"), any_of(tb.metad$sample_id)) %>%
  filter(!is.na(ko_class))

openxlsx::write.xlsx(x = tb.work.fun.ko, file = paste0(path.tb.dir, "/profiles/tb-work-ko.xlsx"), rowNames = F)

names(tb.work.fun.ko)


### KEGG class -----------------------------------------------------------------


# Sample

tb.ann.ko.prof.1 <-
  tb.work.fun.ko %>%
  select(ortholog_id, ko_class, tb.metad$sample_id) %>%
  distinct() %>%
  group_by(ko_class) %>%
  summarise(across(.cols = tb.metad$sample_id, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(ko_class) %>%
  data.frame(check.names = F)

tb.ann.ko.prof.2 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class %in% levels(tb.aux.ann.ko$ko_class)) %>%
  mutate(ko_class = factor(ko_class, levels(tb.aux.ann.ko$ko_class))) %>%
  pivot_longer(cols = -ko_class, names_to = "sample_id", values_to = "cpm") %>%
  merge(tb.metad, .)

tb.ann.ko.prof.3 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class %in% levels(tb.aux.ann.ko$ko_class)) %>%
  mutate(ko_class = factor(ko_class, levels(tb.aux.ann.ko$ko_class))) %>%
  mutate(across(.cols = tb.metad$sample_id, .fns = ~./sum(.))) %>%
  pivot_longer(cols = -ko_class, names_to = "sample_id", values_to = "perc") %>%
  merge(tb.metad, .)

tb.ann.ko.prof.4 <- merge(tb.ann.ko.prof.2, tb.ann.ko.prof.3)

ggplot(tb.ann.ko.prof.4, aes(x = sample_id, y = cpm, fill = ko_class)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'sum', width = .95) +
  facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = 0), labels = fun.get.scientific) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko) +
  xlab("") + ylab("CPM mapped reads<br>") +
  my.theme.1 +
  theme(axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.title.x = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(size = 6, colour = 'black', angle = 75, hjust = 1, vjust = 1)) -> gg.ko.barprof.abs; gg.ko.barprof.abs

ggplot(tb.ann.ko.prof.4, aes(x = sample_id, y = perc, fill = ko_class)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'sum', width = .95) +
  facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko) +
  xlab("") + ylab("Relative abundance (%)<br>") +
  my.theme.1 +
  theme(axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.title.x = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(size = 6, colour = 'black', angle = 75, hjust = 1, vjust = 1)) -> gg.ko.barprof.rel; gg.ko.barprof.rel

gg.ko.barprof.abs + gg.leg.ko + plot_layout(ncol = 2, widths = c(.5, .5)) -> gg.ko.barprof.a; gg.ko.barprof.a
gg.ko.barprof.rel + gg.leg.ko + plot_layout(ncol = 2, widths = c(.5, .5)) -> gg.ko.barprof.b; gg.ko.barprof.b

(gg.ko.barprof.a / gg.ko.barprof.b)

{
  png(filename = paste0(path.fg.dir, "/profiles/bp-ko-class_sample.png"), width = 2500 * 4.5, height = 2500 * 1.5, units = "px", res = 600, type = "cairo")
  
  print((gg.ko.barprof.a / gg.ko.barprof.b))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?prof[.]?"))
rm(list = ls(pattern = "[.]?barprof[.]?"))

# Group

tb.ann.ko.prof.1 <-
  tb.work.fun.ko %>%
  select(ortholog_id, ko_class, tb.metad$sample_id) %>%
  distinct() %>%
  group_by(ko_class) %>%
  summarise(across(.cols = tb.metad$sample_id, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(ko_class) %>%
  data.frame(check.names = F)

tb.ann.ko.prof.2 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class %in% levels(tb.aux.ann.ko$ko_class)) %>%
  mutate(ko_class = factor(ko_class, levels(tb.aux.ann.ko$ko_class))) %>%
  pivot_longer(cols = -ko_class, names_to = "sample_id", values_to = "cpm") %>%
  merge(tb.metad, .) %>%
  group_by(Group, ko_class) %>%
  summarise(cpm = mean(cpm, na.rm = T), .groups = "drop")

tb.ann.ko.prof.3 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class %in% levels(tb.aux.ann.ko$ko_class)) %>%
  mutate(ko_class = factor(ko_class, levels(tb.aux.ann.ko$ko_class))) %>%
  pivot_longer(cols = -ko_class, names_to = "sample_id", values_to = "perc") %>%
  merge(tb.metad, .) %>%
  group_by(sample_id, Group, ko_class) %>%
  summarise(perc = sum(perc, na.rm = T), .groups = "drop") %>%
  group_by(Group, ko_class) %>%
  summarise(perc = mean(perc, na.rm = T), .groups = "drop") %>%
  group_by(Group) %>%
  mutate(perc = perc/sum(perc, na.rm = T))

tb.ann.ko.prof.4 <- merge(tb.ann.ko.prof.2, tb.ann.ko.prof.3)

ggplot(tb.ann.ko.prof.4, aes(fill = ko_class, x = Group, y = cpm)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
  facet_grid(. ~ Group, scales = "free", space = "free") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = 0), labels = fun.get.scientific) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko) +
  xlab("") + ylab("CPM mapped reads<br>") +
  my.theme.1 +
  theme(strip.text = element_blank(),
        strip.background = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)) -> gg.ko.barprof.abs; gg.ko.barprof.abs

ggplot(tb.ann.ko.prof.4, aes(fill = ko_class, x = Group, y = perc)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
  facet_grid(. ~ Group, scales = "free", space = "free") +
  scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko) +
  xlab("") + ylab("Relative abundance (%)<br>") +
  my.theme.1 +
  theme(strip.text = element_blank(),
        strip.background = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)) -> gg.ko.barprof.rel; gg.ko.barprof.rel

gg.ko.barprof.abs + gg.leg.ko + plot_layout(ncol = 2, widths = c(.1, .9)) -> gg.ko.barprof.a; gg.ko.barprof.a
gg.ko.barprof.rel + gg.leg.ko + plot_layout(ncol = 2, widths = c(.1, .9)) -> gg.ko.barprof.b; gg.ko.barprof.b

(gg.ko.barprof.a / gg.ko.barprof.b)

{
  png(filename = paste0(path.fg.dir, "/profiles/bp-ko-class_group.png"), width = 2500 * 3, height = 2500 * 1.3, units = "px", res = 600, type = "cairo")
  
  print((gg.ko.barprof.a / gg.ko.barprof.b))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?prof[.]?"))
rm(list = ls(pattern = "[.]?barprof[.]?"))


### KEGG metab -----------------------------------------------------------------


# Sample

tb.ann.ko.prof.1 <-
  tb.work.fun.ko %>%
  select(ortholog_id, ko_class, ko_subclass, tb.metad$sample_id) %>%
  distinct() %>%
  group_by(ko_class, ko_subclass) %>%
  summarise(across(.cols = tb.metad$sample_id, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(ko_class, ko_subclass) %>%
  data.frame(check.names = F)

tb.ann.ko.prof.2 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class == "Metabolism") %>%
  mutate(ko_subclass = factor(ko_subclass, unique(.$ko_subclass))) %>%
  pivot_longer(cols = -c(ko_class, ko_subclass), names_to = "sample_id", values_to = "cpm") %>%
  merge(tb.metad, .)

tb.ann.ko.prof.3 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class == "Metabolism") %>%
  mutate(ko_subclass = factor(ko_subclass, unique(.$ko_subclass))) %>%
  mutate(across(.cols = tb.metad$sample_id, .fns = ~./sum(.))) %>%
  pivot_longer(cols = -c(ko_class, ko_subclass), names_to = "sample_id", values_to = "perc") %>%
  merge(tb.metad, .)

tb.ann.ko.prof.4 <- merge(tb.ann.ko.prof.2, tb.ann.ko.prof.3)

ggplot(tb.ann.ko.prof.4, aes(x = sample_id, y = cpm, fill = ko_subclass)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'sum', width = .95) +
  facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = 0), labels = fun.get.scientific) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko.met) +
  xlab("") + ylab("CPM mapped reads<br>") +
  my.theme.1 +
  theme(axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.title.x = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(size = 6, colour = 'black', angle = 75, hjust = 1, vjust = 1)) -> gg.ko.barprof.abs; gg.ko.barprof.abs

ggplot(tb.ann.ko.prof.4, aes(x = sample_id, y = perc, fill = ko_subclass)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'sum', width = .95) +
  facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko.met) +
  xlab("") + ylab("Relative abundance (%)<br>") +
  my.theme.1 +
  theme(axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.title.x = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(size = 6, colour = 'black', angle = 75, hjust = 1, vjust = 1)) -> gg.ko.barprof.rel; gg.ko.barprof.rel

gg.ko.barprof.abs + gg.leg.ko.met + plot_layout(ncol = 2, widths = c(.5, .5)) -> gg.ko.barprof.a; gg.ko.barprof.a
gg.ko.barprof.rel + gg.leg.ko.met + plot_layout(ncol = 2, widths = c(.5, .5)) -> gg.ko.barprof.b; gg.ko.barprof.b

(gg.ko.barprof.a / gg.ko.barprof.b)

{
  png(filename = paste0(path.fg.dir, "/profiles/bp-ko-class-met_sample.png"), width = 2500 * 4.5, height = 2500 * 1.5, units = "px", res = 600, type = "cairo")
  
  print((gg.ko.barprof.a / gg.ko.barprof.b))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?prof[.]?"))
rm(list = ls(pattern = "[.]?barprof[.]?"))

# Group

tb.ann.ko.prof.1 <-
  tb.work.fun.ko %>%
  select(ortholog_id, ko_class, ko_subclass, tb.metad$sample_id) %>%
  distinct() %>%
  group_by(ko_class, ko_subclass) %>%
  summarise(across(.cols = tb.metad$sample_id, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(ko_class, ko_subclass) %>%
  data.frame(check.names = F)

tb.ann.ko.prof.2 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class == "Metabolism") %>%
  mutate(ko_subclass = factor(ko_subclass, unique(.$ko_subclass))) %>%
  pivot_longer(cols = -c(ko_class, ko_subclass), names_to = "sample_id", values_to = "cpm") %>%
  merge(tb.metad, .) %>%
  group_by(Group, ko_class, ko_subclass) %>%
  summarise(cpm = mean(cpm, na.rm = T), .groups = "drop")

tb.ann.ko.prof.3 <-
  tb.ann.ko.prof.1 %>%
  filter(ko_class == "Metabolism") %>%
  mutate(ko_subclass = factor(ko_subclass, unique(.$ko_subclass))) %>%
  pivot_longer(cols = -c(ko_class, ko_subclass), names_to = "sample_id", values_to = "perc") %>%
  merge(tb.metad, .) %>%
  group_by(sample_id, Group, ko_class, ko_subclass) %>%
  summarise(perc = sum(perc, na.rm = T), .groups = "drop") %>%
  group_by(Group, ko_class, ko_subclass) %>%
  summarise(perc = mean(perc, na.rm = T), .groups = "drop") %>%
  group_by(Group) %>%
  mutate(perc = perc/sum(perc, na.rm = T))

tb.ann.ko.prof.4 <- merge(tb.ann.ko.prof.2, tb.ann.ko.prof.3)

ggplot(tb.ann.ko.prof.4, aes(fill = ko_subclass, x = Group, y = cpm)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
  facet_grid(. ~ Group, scales = "free", space = "free") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = 0), labels = fun.get.scientific) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko.met) +
  xlab("") + ylab("CPM mapped reads<br>") +
  my.theme.1 +
  theme(strip.text = element_blank(),
        strip.background = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)) -> gg.ko.barprof.abs; gg.ko.barprof.abs

ggplot(tb.ann.ko.prof.4, aes(fill = ko_subclass, x = Group, y = perc)) +
  geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
  facet_grid(. ~ Group, scales = "free", space = "free") +
  scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
  scale_fill_manual(values = colors.ko.met) +
  xlab("") + ylab("Relative abundance (%)<br>") +
  my.theme.1 +
  theme(strip.text = element_blank(),
        strip.background = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)) -> gg.ko.barprof.rel; gg.ko.barprof.rel

gg.ko.barprof.abs + gg.leg.ko + plot_layout(ncol = 2, widths = c(.1, .9)) -> gg.ko.barprof.a; gg.ko.barprof.a
gg.ko.barprof.rel + gg.leg.ko + plot_layout(ncol = 2, widths = c(.1, .9)) -> gg.ko.barprof.b; gg.ko.barprof.b

(gg.ko.barprof.a / gg.ko.barprof.b)

{
  png(filename = paste0(path.fg.dir, "/profiles/bp-ko-class-met_group.png"), width = 2500 * 3, height = 2500 * 1.3, units = "px", res = 600, type = "cairo")
  
  print((gg.ko.barprof.a / gg.ko.barprof.b))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?prof[.]?"))
rm(list = ls(pattern = "[.]?barprof[.]?"))


## Diff. Abund. ----------------------------------------------------------------


### MaAsLin2: KOs --------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/diff_abund"))) { dir.create(str_glue("{path.fg.dir}/diff_abund"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/diff_abund"))) { dir.create(str_glue("{path.tb.dir}/diff_abund"), recursive = T) }

tmp.ls.msl <- list()

# Ethnicity

comps <- c("Belgian (n=39)|Yanomami (n=78)")

for (j in seq_along(comps)) {
  
  for (i in seq_along(ranks)) {
    
    tmp.comp.factor <- "Ethnicity" 
    tmp.comp <- comps[[j]]
    tmp.meta <- tb.metad %>% filter(!!as.symbol(tmp.comp.factor) %in% unlist(str_split(tmp.comp, "\\|"))) %>% column_to_rownames("sample_id")
    tmp.tax.table <- ls.glom.tb[[i]] %>% rename(!!as.symbol(ranks[[i]]) := 1) %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
    tmp.rel.tax.id <- tmp.tax.table %>% select(tmpID, any_of(ranks[[i]]))
    tmp.tax.table <- tmp.tax.table %>% column_to_rownames("tmpID") %>% select(any_of(rownames(tmp.meta)))
    
    tmp.msl.comp <- 
      Maaslin2(input_data = tmp.tax.table, 
               input_metadata = tmp.meta, 
               output = "/tmp/",
               normalization = "TSS",
               correction = "BH",
               fixed_effects = c(tmp.comp.factor),
               reference = paste0(tmp.comp.factor, ",", str_remove({tmp.comp}, '\\|.*')),
               min_abundance = 0,
               min_prevalence = 0,
               plot_heatmap = F, 
               plot_scatter = F); head(tmp.msl.comp)
    
    tmp.ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)

# Group tribe

comps <- c("Belgium (n=39)|Bicho-Açu (n=31)",
           "Belgium (n=39)|Curuá (n=20)",
           "Belgium (n=39)|Xamakorona (n=27)",
           "Bicho-Açu (n=31)|Curuá (n=20)",
           "Bicho-Açu (n=31)|Xamakorona (n=27)",
           "Curuá (n=20)|Xamakorona (n=27)")

for (j in seq_along(comps)) {
  
  for (i in seq_along(ranks)) {
    
    tmp.comp.factor <- "Group_tribe" 
    tmp.comp <- comps[[j]]
    tmp.meta <- tb.metad %>% filter(!!as.symbol(tmp.comp.factor) %in% unlist(str_split(tmp.comp, "\\|"))) %>% column_to_rownames("sample_id")
    tmp.tax.table <- ls.glom.tb[[i]] %>% rename(!!as.symbol(ranks[[i]]) := 1) %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
    tmp.rel.tax.id <- tmp.tax.table %>% select(tmpID, any_of(ranks[[i]]))
    tmp.tax.table <- tmp.tax.table %>% column_to_rownames("tmpID") %>% select(any_of(rownames(tmp.meta)))
    
    tmp.msl.comp <- 
      Maaslin2(input_data = tmp.tax.table, 
               input_metadata = tmp.meta, 
               output = "/tmp/",
               normalization = "TSS",
               correction = "BH",
               fixed_effects = c(tmp.comp.factor),
               reference = paste0(tmp.comp.factor, ",", str_remove({tmp.comp}, '\\|.*')),
               min_abundance = 0,
               min_prevalence = 0,
               plot_heatmap = F, 
               plot_scatter = F); head(tmp.msl.comp)
    
    tmp.ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)

# Group Markers

comps <- c("Bicho-Açu (n=31)|Others",
           "Curuá (n=20)|Others",
           "Xamakorona (n=27)|Others")

for (j in seq_along(comps)) {
  
  for (i in seq_along(ranks)) {
    
    tmp.comp.factor <- "Group_tribe" 
    tmp.comp <- comps[[j]]
    tmp.meta <- tb.metad %>% mutate(!!as.symbol(tmp.comp.factor) := ifelse(!!as.symbol(tmp.comp.factor) == unlist(str_split(tmp.comp, "\\|"))[1], unlist(str_split(tmp.comp, "\\|"))[1], "Others"))
    tmp.meta <- tmp.meta %>% filter(!!as.symbol(tmp.comp.factor) %in% unlist(str_split(tmp.comp, "\\|"))) %>% column_to_rownames("sample_id")
    tmp.tax.table <- ls.glom.tb[[i]] %>% rename(!!as.symbol(ranks[[i]]) := 1) %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
    tmp.rel.tax.id <- tmp.tax.table %>% select(tmpID, any_of(ranks[[i]]))
    tmp.tax.table <- tmp.tax.table %>% column_to_rownames("tmpID") %>% select(any_of(rownames(tmp.meta)))
    
    tmp.msl.comp <- 
      Maaslin2(input_data = tmp.tax.table, 
               input_metadata = tmp.meta, 
               output = "/tmp/",
               normalization = "TSS",
               correction = "BH",
               fixed_effects = c(tmp.comp.factor),
               reference = paste0(tmp.comp.factor, ",", str_remove({tmp.comp}, '\\|.*')),
               min_abundance = 0,
               min_prevalence = 0,
               plot_heatmap = F, 
               plot_scatter = F); head(tmp.msl.comp)
    
    tmp.ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)

# Filtering

df.msl.raw <-
  lapply(tmp.ls.msl, bind_rows) %>% bind_rows(.) %>% 
  mutate(comp = factor(comp, levels = unique(comp))) %>%
  mutate(enrich_group = factor(enrich_group, levels = unique(c(levels(tb.metad$Ethnicity), levels(tb.metad$Group_tribe), "Others")))) %>% 
  mutate(rank = factor(rank, levels = ranks)) %>%
  select(rank, feature, comp, enrich_group, coef:N.not.zero) %>%
  arrange(rank, comp, enrich_group, -abs(coef))

df.msl.filt <-
  df.msl.raw %>%
  filter(qval < 0.05 & abs(coef) > 1)

df.msl <- list("Raw" = df.msl.raw, "Filtered" = df.msl.filt)

openxlsx::write.xlsx(x = df.msl, file = paste0(path.tb.dir, "/diff_abund/maaslin.xlsx"), rowNames = F)

rm(list = ls(pattern = "[.]?tmp[.]?"))


### DESeq2: KOs ----------------------------------------------------------------


fun.get.daa.deseq2 <- function(my.ps.table) {
  
  tb.daa.rawcounts.all <- 
    my.ps.table %>% 
    rename(fun_id = 1) %>% 
    select(fun_id, tb.metad$sample_id) %>%
    mutate(across(where(is.numeric), ~round(., 0)))
  
  tb.daa.rel.all <- 
    my.ps.table %>% 
    rename(fun_id = 1) %>% 
    select(fun_id, tb.metad$sample_id) %>%
    mutate(across(where(is.numeric), ~./sum(.)))
  
  # Comp1: Ethnicity
  daa.matrix.comp1 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp1 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% select(conditions = Ethnicity) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp1 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp1 %>% select(row.names(daa.conditions.comp1)),
      colData = daa.conditions.comp1,
      design = ~ conditions)
  
  daa.dds.deseq.comp1 <- DESeq(daa.dds.table.comp1)
  
  daa.contrast.comp1 <- c("conditions", names(table(daa.conditions.comp1))[1], names(table(daa.conditions.comp1))[2])
  daa.res.comp1 <- results(daa.dds.deseq.comp1, daa.contrast.comp1, pAdjustMethod = "fdr")
  daa.basemean.a.comp1 <- rowMeans(counts(daa.dds.deseq.comp1, normalized=F)[,colData(daa.dds.deseq.comp1)$conditions == names(table(daa.conditions.comp1))[1]])
  daa.basemean.b.comp1 <- rowMeans(counts(daa.dds.deseq.comp1, normalized=F)[,colData(daa.dds.deseq.comp1)$conditions == names(table(daa.conditions.comp1))[2]])
  daa.res.comp1 <- cbind(basemeanA = daa.basemean.a.comp1, basemeanB = daa.basemean.b.comp1, as.data.frame(daa.res.comp1))
  daa.res.comp1 <- cbind(sampleA = names(table(daa.conditions.comp1))[1], sampleB = names(table(daa.conditions.comp1))[2], as.data.frame(daa.res.comp1))
  daa.res.comp1$padj[is.na(daa.res.comp1$padj)]  <- 1
  
  daa.comp1 <- 
    as.data.frame(daa.res.comp1[order(daa.res.comp1$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp1))[2], names(table(daa.conditions.comp1))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Belgian (n=39)|Yanomami (n=78)"); head(daa.comp1)
  
  daa.relmean.comp1 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Ethnicity == names(table(daa.conditions.comp1))[1] | Ethnicity == names(table(daa.conditions.comp1))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp1 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Ethnicity == names(table(daa.conditions.comp1))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp1 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Ethnicity == names(table(daa.conditions.comp1))[2]) %>% pull(sample_id)))
  
  daa.comp1 <- 
    reduce(list(daa.comp1, 
                data.frame("fun_id" = names(daa.relmean.comp1), "relMean" = daa.relmean.comp1), 
                data.frame("fun_id" = names(daa.relmean.a.comp1), "relmeanA" = daa.relmean.a.comp1), 
                data.frame("fun_id" = names(daa.relmean.b.comp1), "relmeanB" = daa.relmean.b.comp1)), full_join, by = "fun_id"); head(daa.comp1)
  
  
  # Comp2: BEL|BIC
  daa.matrix.comp2 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp2 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Belgium (n=39)", "Bicho-Açu (n=31)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp2 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp2 %>% select(row.names(daa.conditions.comp2)),
      colData = daa.conditions.comp2,
      design = ~ conditions)
  
  daa.dds.deseq.comp2 <- DESeq(daa.dds.table.comp2)
  
  daa.contrast.comp2 <- c("conditions", names(table(daa.conditions.comp2))[1], names(table(daa.conditions.comp2))[2])
  daa.res.comp2 <- results(daa.dds.deseq.comp2, daa.contrast.comp2, pAdjustMethod = "fdr")
  daa.basemean.a.comp2 <- rowMeans(counts(daa.dds.deseq.comp2, normalized=F)[,colData(daa.dds.deseq.comp2)$conditions == names(table(daa.conditions.comp2))[1]])
  daa.basemean.b.comp2 <- rowMeans(counts(daa.dds.deseq.comp2, normalized=F)[,colData(daa.dds.deseq.comp2)$conditions == names(table(daa.conditions.comp2))[2]])
  daa.res.comp2 <- cbind(basemeanA = daa.basemean.a.comp2, basemeanB = daa.basemean.b.comp2, as.data.frame(daa.res.comp2))
  daa.res.comp2 <- cbind(sampleA = names(table(daa.conditions.comp2))[1], sampleB = names(table(daa.conditions.comp2))[2], as.data.frame(daa.res.comp2))
  daa.res.comp2$padj[is.na(daa.res.comp2$padj)]  <- 1
  
  daa.comp2 <- 
    as.data.frame(daa.res.comp2[order(daa.res.comp2$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp2))[2], names(table(daa.conditions.comp2))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Belgium (n=39)|Bicho-Açu (n=31)"); head(daa.comp2)
  
  daa.relmean.comp2 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp2))[1] | Group_tribe == names(table(daa.conditions.comp2))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp2 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp2))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp2 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp2))[2]) %>% pull(sample_id)))
  
  daa.comp2 <- 
    reduce(list(daa.comp2, 
                data.frame("fun_id" = names(daa.relmean.comp2), "relMean" = daa.relmean.comp2), 
                data.frame("fun_id" = names(daa.relmean.a.comp2), "relmeanA" = daa.relmean.a.comp2), 
                data.frame("fun_id" = names(daa.relmean.b.comp2), "relmeanB" = daa.relmean.b.comp2)), full_join, by = "fun_id"); head(daa.comp2)
  
  # Comp3: BEL|CUR
  daa.matrix.comp3 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp3 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Belgium (n=39)", "Curuá (n=20)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp3 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp3 %>% select(row.names(daa.conditions.comp3)),
      colData = daa.conditions.comp3,
      design = ~ conditions)
  
  daa.dds.deseq.comp3 <- DESeq(daa.dds.table.comp3)
  
  daa.contrast.comp3 <- c("conditions", names(table(daa.conditions.comp3))[1], names(table(daa.conditions.comp3))[2])
  daa.res.comp3 <- results(daa.dds.deseq.comp3, daa.contrast.comp3, pAdjustMethod = "fdr")
  daa.basemean.a.comp3 <- rowMeans(counts(daa.dds.deseq.comp3, normalized=F)[,colData(daa.dds.deseq.comp3)$conditions == names(table(daa.conditions.comp3))[1]])
  daa.basemean.b.comp3 <- rowMeans(counts(daa.dds.deseq.comp3, normalized=F)[,colData(daa.dds.deseq.comp3)$conditions == names(table(daa.conditions.comp3))[2]])
  daa.res.comp3 <- cbind(basemeanA = daa.basemean.a.comp3, basemeanB = daa.basemean.b.comp3, as.data.frame(daa.res.comp3))
  daa.res.comp3 <- cbind(sampleA = names(table(daa.conditions.comp3))[1], sampleB = names(table(daa.conditions.comp3))[2], as.data.frame(daa.res.comp3))
  daa.res.comp3$padj[is.na(daa.res.comp3$padj)]  <- 1
  
  daa.comp3 <- 
    as.data.frame(daa.res.comp3[order(daa.res.comp3$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp3))[2], names(table(daa.conditions.comp3))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Belgium (n=39)|Curuá (n=20)"); head(daa.comp3)
  
  daa.relmean.comp3 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp3))[1] | Group_tribe == names(table(daa.conditions.comp3))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp3 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp3))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp3 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp3))[2]) %>% pull(sample_id)))
  
  daa.comp3 <- 
    reduce(list(daa.comp3, 
                data.frame("fun_id" = names(daa.relmean.comp3), "relMean" = daa.relmean.comp3), 
                data.frame("fun_id" = names(daa.relmean.a.comp3), "relmeanA" = daa.relmean.a.comp3), 
                data.frame("fun_id" = names(daa.relmean.b.comp3), "relmeanB" = daa.relmean.b.comp3)), full_join, by = "fun_id"); head(daa.comp3)
  
  # Comp4: BEL|XAM
  daa.matrix.comp4 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp4 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Belgium (n=39)", "Xamakorona (n=27)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp4 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp4 %>% select(row.names(daa.conditions.comp4)),
      colData = daa.conditions.comp4,
      design = ~ conditions)
  
  daa.dds.deseq.comp4 <- DESeq(daa.dds.table.comp4)
  
  daa.contrast.comp4 <- c("conditions", names(table(daa.conditions.comp4))[1], names(table(daa.conditions.comp4))[2])
  daa.res.comp4 <- results(daa.dds.deseq.comp4, daa.contrast.comp4, pAdjustMethod = "fdr")
  daa.basemean.a.comp4 <- rowMeans(counts(daa.dds.deseq.comp4, normalized=F)[,colData(daa.dds.deseq.comp4)$conditions == names(table(daa.conditions.comp4))[1]])
  daa.basemean.b.comp4 <- rowMeans(counts(daa.dds.deseq.comp4, normalized=F)[,colData(daa.dds.deseq.comp4)$conditions == names(table(daa.conditions.comp4))[2]])
  daa.res.comp4 <- cbind(basemeanA = daa.basemean.a.comp4, basemeanB = daa.basemean.b.comp4, as.data.frame(daa.res.comp4))
  daa.res.comp4 <- cbind(sampleA = names(table(daa.conditions.comp4))[1], sampleB = names(table(daa.conditions.comp4))[2], as.data.frame(daa.res.comp4))
  daa.res.comp4$padj[is.na(daa.res.comp4$padj)]  <- 1
  
  daa.comp4 <- 
    as.data.frame(daa.res.comp4[order(daa.res.comp4$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp4))[2], names(table(daa.conditions.comp4))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Belgium (n=39)|Xamakorona (n=27)"); head(daa.comp4)
  
  daa.relmean.comp4 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp4))[1] | Group_tribe == names(table(daa.conditions.comp4))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp4 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp4))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp4 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp4))[2]) %>% pull(sample_id)))
  
  daa.comp4 <- 
    reduce(list(daa.comp4, 
                data.frame("fun_id" = names(daa.relmean.comp4), "relMean" = daa.relmean.comp4), 
                data.frame("fun_id" = names(daa.relmean.a.comp4), "relmeanA" = daa.relmean.a.comp4), 
                data.frame("fun_id" = names(daa.relmean.b.comp4), "relmeanB" = daa.relmean.b.comp4)), full_join, by = "fun_id"); head(daa.comp4)
  
  # Comp5: BIC|CUR
  daa.matrix.comp5 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp5 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Bicho-Açu (n=31)", "Curuá (n=20)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp5 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp5 %>% select(row.names(daa.conditions.comp5)),
      colData = daa.conditions.comp5,
      design = ~ conditions)
  
  daa.dds.deseq.comp5 <- DESeq(daa.dds.table.comp5)
  
  daa.contrast.comp5 <- c("conditions", names(table(daa.conditions.comp5))[1], names(table(daa.conditions.comp5))[2])
  daa.res.comp5 <- results(daa.dds.deseq.comp5, daa.contrast.comp5, pAdjustMethod = "fdr")
  daa.basemean.a.comp5 <- rowMeans(counts(daa.dds.deseq.comp5, normalized=F)[,colData(daa.dds.deseq.comp5)$conditions == names(table(daa.conditions.comp5))[1]])
  daa.basemean.b.comp5 <- rowMeans(counts(daa.dds.deseq.comp5, normalized=F)[,colData(daa.dds.deseq.comp5)$conditions == names(table(daa.conditions.comp5))[2]])
  daa.res.comp5 <- cbind(basemeanA = daa.basemean.a.comp5, basemeanB = daa.basemean.b.comp5, as.data.frame(daa.res.comp5))
  daa.res.comp5 <- cbind(sampleA = names(table(daa.conditions.comp5))[1], sampleB = names(table(daa.conditions.comp5))[2], as.data.frame(daa.res.comp5))
  daa.res.comp5$padj[is.na(daa.res.comp5$padj)]  <- 1
  
  daa.comp5 <- 
    as.data.frame(daa.res.comp5[order(daa.res.comp5$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp5))[2], names(table(daa.conditions.comp5))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Bicho-Açu (n=31)|Curuá (n=20)"); head(daa.comp5)
  
  daa.relmean.comp5 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp5))[1] | Group_tribe == names(table(daa.conditions.comp5))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp5 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp5))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp5 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp5))[2]) %>% pull(sample_id)))
  
  daa.comp5 <- 
    reduce(list(daa.comp5, 
                data.frame("fun_id" = names(daa.relmean.comp5), "relMean" = daa.relmean.comp5), 
                data.frame("fun_id" = names(daa.relmean.a.comp5), "relmeanA" = daa.relmean.a.comp5), 
                data.frame("fun_id" = names(daa.relmean.b.comp5), "relmeanB" = daa.relmean.b.comp5)), full_join, by = "fun_id"); head(daa.comp5)
  
  # Comp6: BIC|XAM
  daa.matrix.comp6 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp6 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Bicho-Açu (n=31)", "Xamakorona (n=27)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp6 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp6 %>% select(row.names(daa.conditions.comp6)),
      colData = daa.conditions.comp6,
      design = ~ conditions)
  
  daa.dds.deseq.comp6 <- DESeq(daa.dds.table.comp6)
  
  daa.contrast.comp6 <- c("conditions", names(table(daa.conditions.comp6))[1], names(table(daa.conditions.comp6))[2])
  daa.res.comp6 <- results(daa.dds.deseq.comp6, daa.contrast.comp6, pAdjustMethod = "fdr")
  daa.basemean.a.comp6 <- rowMeans(counts(daa.dds.deseq.comp6, normalized=F)[,colData(daa.dds.deseq.comp6)$conditions == names(table(daa.conditions.comp6))[1]])
  daa.basemean.b.comp6 <- rowMeans(counts(daa.dds.deseq.comp6, normalized=F)[,colData(daa.dds.deseq.comp6)$conditions == names(table(daa.conditions.comp6))[2]])
  daa.res.comp6 <- cbind(basemeanA = daa.basemean.a.comp6, basemeanB = daa.basemean.b.comp6, as.data.frame(daa.res.comp6))
  daa.res.comp6 <- cbind(sampleA = names(table(daa.conditions.comp6))[1], sampleB = names(table(daa.conditions.comp6))[2], as.data.frame(daa.res.comp6))
  daa.res.comp6$padj[is.na(daa.res.comp6$padj)]  <- 1
  
  daa.comp6 <- 
    as.data.frame(daa.res.comp6[order(daa.res.comp6$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp6))[2], names(table(daa.conditions.comp6))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Bicho-Açu (n=31)|Xamakorona (n=27)"); head(daa.comp6)
  
  daa.relmean.comp6 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp6))[1] | Group_tribe == names(table(daa.conditions.comp6))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp6 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp6))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp6 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp6))[2]) %>% pull(sample_id)))
  
  daa.comp6 <- 
    reduce(list(daa.comp6, 
                data.frame("fun_id" = names(daa.relmean.comp6), "relMean" = daa.relmean.comp6), 
                data.frame("fun_id" = names(daa.relmean.a.comp6), "relmeanA" = daa.relmean.a.comp6), 
                data.frame("fun_id" = names(daa.relmean.b.comp6), "relmeanB" = daa.relmean.b.comp6)), full_join, by = "fun_id"); head(daa.comp6)
  
  # Comp7: CUR|XAM
  daa.matrix.comp7 <- tb.daa.rawcounts.all %>% column_to_rownames("fun_id") %>% select(tb.metad$sample_id)
  daa.conditions.comp7 <- tb.metad %>% mutate(tmp = sample_id) %>% column_to_rownames("tmp") %>% filter(Group_tribe %in% c("Curuá (n=20)", "Xamakorona (n=27)")) %>% droplevels() %>%  select(conditions = Group_tribe) %>% mutate(conditions = fct_rev(conditions)) %>% arrange(conditions)
  
  daa.dds.table.comp7 <- 
    DESeqDataSetFromMatrix(
      countData = daa.matrix.comp7 %>% select(row.names(daa.conditions.comp7)),
      colData = daa.conditions.comp7,
      design = ~ conditions)
  
  daa.dds.deseq.comp7 <- DESeq(daa.dds.table.comp7)
  
  daa.contrast.comp7 <- c("conditions", names(table(daa.conditions.comp7))[1], names(table(daa.conditions.comp7))[2])
  daa.res.comp7 <- results(daa.dds.deseq.comp7, daa.contrast.comp7, pAdjustMethod = "fdr")
  daa.basemean.a.comp7 <- rowMeans(counts(daa.dds.deseq.comp7, normalized=F)[,colData(daa.dds.deseq.comp7)$conditions == names(table(daa.conditions.comp7))[1]])
  daa.basemean.b.comp7 <- rowMeans(counts(daa.dds.deseq.comp7, normalized=F)[,colData(daa.dds.deseq.comp7)$conditions == names(table(daa.conditions.comp7))[2]])
  daa.res.comp7 <- cbind(basemeanA = daa.basemean.a.comp7, basemeanB = daa.basemean.b.comp7, as.data.frame(daa.res.comp7))
  daa.res.comp7 <- cbind(sampleA = names(table(daa.conditions.comp7))[1], sampleB = names(table(daa.conditions.comp7))[2], as.data.frame(daa.res.comp7))
  daa.res.comp7$padj[is.na(daa.res.comp7$padj)]  <- 1
  
  daa.comp7 <- 
    as.data.frame(daa.res.comp7[order(daa.res.comp7$pvalue),]) %>% 
    rownames_to_column("fun_id") %>% 
    mutate(sig = 
             case_when(padj < .05 & log2FoldChange > log2(2) ~ sampleA, 
                       padj < .05 & log2FoldChange < -log2(2) ~ sampleB, 
                       .default = "Not Sig.")) %>% 
    mutate(sig = factor(sig, c(names(table(daa.conditions.comp7))[2], names(table(daa.conditions.comp7))[1], "Not Sig."))) %>% 
    arrange(sig, -abs(baseMean)) %>%
    filter(baseMean > 0) %>% 
    group_by(sig) %>% 
    mutate(top = 1:n()) %>% 
    ungroup() %>% 
    data.frame(check.names = F) %>% 
    mutate(comp = "Curuá (n=20)|Xamakorona (n=27)"); head(daa.comp7)
  
  daa.relmean.comp7 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp7))[1] | Group_tribe == names(table(daa.conditions.comp7))[2]) %>% pull(sample_id)))
  daa.relmean.a.comp7 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp7))[1]) %>% pull(sample_id)))
  daa.relmean.b.comp7 <- rowMeans(tb.daa.rel.all %>% column_to_rownames("fun_id") %>% select(tb.metad %>% filter(Group_tribe == names(table(daa.conditions.comp7))[2]) %>% pull(sample_id)))
  
  daa.comp7 <- 
    reduce(list(daa.comp7, 
                data.frame("fun_id" = names(daa.relmean.comp7), "relMean" = daa.relmean.comp7), 
                data.frame("fun_id" = names(daa.relmean.a.comp7), "relmeanA" = daa.relmean.a.comp7), 
                data.frame("fun_id" = names(daa.relmean.b.comp7), "relmeanB" = daa.relmean.b.comp7)), full_join, by = "fun_id"); head(daa.comp7)
  
  # Final table
  tb.daa.all <-
    bind_rows(daa.comp1, 
              daa.comp2, 
              daa.comp3, 
              daa.comp4, 
              daa.comp5, 
              daa.comp6, 
              daa.comp7) %>% 
    filter(!is.na(comp)) %>% 
    mutate(comp = factor(comp, unique(comp))) %>% 
    mutate(padj = ifelse(padj < 1e-300, 1e-300, padj))
  
  return(tb.daa.all)
  
}

df.daa.raw <- fun.get.daa.deseq2(tb.ko.counts.raw); head(df.daa.raw)

df.daa.filt <-
  df.daa.raw %>%
  filter(padj < 0.05 & abs(log2FoldChange) > log2(2))

df.daa <- list("Raw" = df.daa.raw, "Filtered" = df.daa.filt)

openxlsx::write.xlsx(x = df.daa, file = paste0(path.tb.dir, "/diff_abund/deseq2.xlsx"), rowNames = F)


#### Volcano Plot --------------------------------------------------------------


tmp.ls.daa.vp <- list()

for (i in levels(df.daa.raw$comp)) {
  
  tmp.daa.lim.x <- max(sqrt(abs(df.daa.filt$log2FoldChange)))
  tmp.daa.lim.y <- max(-log10(df.daa.filt$padj))
  
  tmp.df.daa.filt <- df.daa.filt %>% filter(comp == i)
  tmp.df.daa.raw <- df.daa.raw %>% filter(comp == i)
  
  tmp.daa.labels <-
    tmp.df.daa.filt %>%
    select(comp, sig) %>%
    table() %>%
    data.frame(check.names = F) %>%
    filter(Freq != 0) %>%
    mutate(
      my.x = case_when(
        str_remove(sig, "\\|.*") == str_remove_all(comp, "\\|.*") ~ -3.162278,
        str_remove(sig, "\\|.*") == str_remove_all(comp, ".*\\|") ~ 3.162278),
      my.hjust = case_when(
        str_remove(sig, "\\|.*") == str_remove_all(comp, "\\|.*") ~ 0.5,
        str_remove(sig, "\\|.*") == str_remove_all(comp, ".*\\|") ~ 0.5)
    ) %>%
    mutate(sig2 = str_replace(sig, " \\(", "<br>(")) %>% 
    mutate(sig = factor(sig, levels = c(names(colors.et), names(colors.gt))),
           comp = factor(comp, levels = levels(df.daa.filt$comp))) %>%
    arrange(comp, sig) %>% 
    mutate(sig2 = factor(sig2, levels = unique(sig2))); head(tmp.daa.labels)
  
  tmp.gg.daa.vp.plot.1 <- 
    tmp.df.daa.raw %>%
    filter(!is.na(log2FoldChange)) %>%
    ggplot(., aes(x = ifelse(log2FoldChange > 0, sqrt(log2FoldChange), -sqrt(abs(log2FoldChange))), y = -log10(padj), color = sig)) + 
    geom_point(shape = 16, alpha = 1, size = 1, fill = "white") +
    geom_hline(yintercept = -log10(0.05), color = c("black"), linetype = "dashed", linewidth = .25) +
    geom_vline(xintercept = c(-1, 1), color = c("black"), linetype = "dashed", linewidth = .25) +
    geom_richtext(mapping = aes(label = str_glue("**{Freq}**"), x = my.x, y = Inf, hjust = my.hjust),
                  data = tmp.daa.labels, size = 3.5, vjust = 2.5, color = "black",
                  inherit.aes = T, label.padding = unit(2, "pt"), label.r = unit(0, "pt"), fill = "white", label.color = "gray80", show.legend = F) +
    ylab("-log<sub>10</sub> (adjusted <i>p</i>-value)<br>") +
    xlab("<br>|log<sub>2</sub> (fold-change)|<br>") +
    scale_x_continuous(limits = ~ c(-1.1, 1.1) * tmp.daa.lim.x, labels = function(x) round(x^2, 0), breaks = c(-5.477226, -3.162278, -1, 0, 1, 3.162278, 5.477226)) + 
    scale_y_continuous(limits = c(0, tmp.daa.lim.y), expand = expansion(mult = c(0.001, 0.075)), trans = "sqrt", breaks = c(0, 2, 6, 10, 14, 18)^2) +
    scale_color_manual(name = "Group", values = c(colors.et, colors.gt, "Not Sig." = "gray75")) +
    my.theme.2 + 
    theme(strip.text.x = element_blank(),
          plot.margin = unit(c(0.1, 0.25, 0.1, 0.25), 'cm')); tmp.gg.daa.vp.plot.1
  
  tmp.gg.daa.vp.labels.1 <-
    ggplot(tmp.daa.labels, aes(x = sig, y = 1)) +
    geom_tile(fill = "white") +
    geom_richtext(aes(label = sig2), fill = NA, label.color = NA, size = 3.5, fontface = "bold") +
    facet_grid(. ~ comp, scales = "free_x") +
    scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
    scale_x_discrete(expand = expansion(mult = 0.1, add = 0)) +
    theme_void(base_family = "Liberation Sans") +
    theme(strip.text.x = element_blank(),
          plot.margin = unit(c(0.1, 0.25, 0.1, 0.25), 'cm')); tmp.gg.daa.vp.labels.1
  
  tmp.ls.daa.vp[[i]] <- tmp.gg.daa.vp.labels.1 / tmp.gg.daa.vp.plot.1 + plot_layout(heights = c(0.15, 1))
  
  print(tmp.ls.daa.vp[[i]])
  
}; rm(i)

print(wrap_plots(tmp.ls.daa.vp) + plot_layout(nrow = 1))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/daa-volcano.png"), width = 5000 * 5, height = 5000 * 0.75, units = "px", res = 1200, type = "cairo")
  
  print(wrap_plots(tmp.ls.daa.vp) + plot_layout(nrow = 1))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))


#### Stacked Barplot -----------------------------------------------------------


tmp.ls.enrich.res <- list()

for (i in levels(df.daa.raw$comp)) {
  
  tmp.enrich.bg <- 
    df.daa.raw %>% 
    filter(comp == i) %>%
    merge(., tb.aux.ann.ko.def %>% select(fun_id = ko_id, ko_class) %>% distinct(), all.x = T) %>% 
    filter(ko_class == "Metabolism") %>% 
    pull(fun_id) %>% 
    unique()
  
  tmp.enrich.cat.rel <-
    tb.aux.ann.ko.def %>% 
    filter(ko_class == "Metabolism") %>% 
    filter(ko_id %in% tmp.enrich.bg) %>% 
    select(category = ko_subclass, fun_id = ko_id) %>% distinct()
  
  
  for (j in unlist(str_split(i, "\\|"))) {
    
    tmp.enrich.da <- 
      df.daa.raw %>% 
      filter(comp == i) %>%
      merge(., tb.aux.ann.ko.def %>% select(fun_id = ko_id, ko_class) %>% distinct(), all.x = T) %>% 
      filter(ko_class == "Metabolism") %>% 
      filter(sig == j) %>% 
      pull(fun_id) %>% 
      unique()
    
    tmp.enrich.res <- 
      clusterProfiler::enricher(
        gene = tmp.enrich.da,
        universe = tmp.enrich.bg,
        TERM2GENE = tmp.enrich.cat.rel,
        pAdjustMethod = "fdr", 
        minGSSize = 0,
        maxGSSize = Inf)
    
    tmp.enrich.res.df <-
      tmp.enrich.res@result %>% 
      data.frame(check.names = F) %>% 
      mutate(comp = i, sig = j) %>% 
      remove_rownames()
    
    tmp.ls.enrich.res[[i]][[j]] <- tmp.enrich.res.df
    
  }
  
}; rm(i, j)

df.enrich.subclass.raw <- lapply(tmp.ls.enrich.res, bind_rows) %>% 
  bind_rows(.) %>% 
  mutate(ko_class = "Metabolism") %>% 
  select(ko_class, ko_subclass = ID, GeneRatio:sig) %>% 
  mutate(ko_subclass = factor(ko_subclass, levels(tb.aux.ann.ko.met$ko_subclass))) %>% 
  mutate(comp = factor(comp, levels(df.daa.raw$comp))) %>% 
  mutate(sig = factor(sig, levels(df.daa.raw$sig)[levels(df.daa.raw$sig) != "Not Sig."])); head(df.enrich.subclass.raw)

tmp.ls.enrich.res <- list()

for (i in levels(df.daa.raw$comp)) {
  
  tmp.enrich.bg <- 
    df.daa.raw %>% 
    filter(comp == i) %>%
    merge(., tb.aux.ann.ko.def %>% select(fun_id = ko_id, ko_class) %>% distinct(), all.x = T) %>% 
    filter(ko_class == "Metabolism") %>% 
    pull(fun_id) %>% 
    unique()
  
  tmp.enrich.cat.rel <-
    tb.aux.ann.ko.def %>% 
    filter(ko_class == "Metabolism") %>% 
    filter(ko_id %in% tmp.enrich.bg) %>% 
    mutate(category = paste(ko_subclass, ko_pathway, sep = "||")) %>% 
    select(category, fun_id = ko_id) %>% distinct()
  
  
  for (j in unlist(str_split(i, "\\|"))) {
    
    tmp.enrich.da <- 
      df.daa.raw %>% 
      filter(comp == i) %>%
      merge(., tb.aux.ann.ko.def %>% select(fun_id = ko_id, ko_class) %>% distinct(), all.x = T) %>% 
      filter(ko_class == "Metabolism") %>% 
      filter(sig == j) %>% 
      pull(fun_id) %>% 
      unique()
    
    tmp.enrich.res <- 
      clusterProfiler::enricher(
        gene = tmp.enrich.da,
        universe = tmp.enrich.bg,
        TERM2GENE = tmp.enrich.cat.rel,
        pAdjustMethod = "fdr", 
        minGSSize = 0,
        maxGSSize = Inf)
    
    tmp.enrich.res.df <-
      tmp.enrich.res@result %>% 
      data.frame(check.names = F) %>% 
      mutate(comp = i, sig = j) %>% 
      remove_rownames()
    
    tmp.ls.enrich.res[[i]][[j]] <- tmp.enrich.res.df
    
  }
  
}; rm(i, j)

df.enrich.pathway.raw <- lapply(tmp.ls.enrich.res, bind_rows) %>% 
  bind_rows(.) %>% 
  mutate(ko_class = "Metabolism") %>% 
  mutate(ko_subclass = str_remove(ID, "\\|\\|.*")) %>% 
  mutate(ko_pathway = str_remove(ID, ".*\\|\\|")) %>% 
  select(ko_class, ko_subclass, ko_pathway, GeneRatio:sig) %>% 
  mutate(ko_subclass = factor(ko_subclass, levels(tb.aux.ann.ko.met$ko_subclass))) %>% 
  mutate(comp = factor(comp, levels(df.daa.raw$comp))) %>% 
  mutate(sig = factor(sig, levels(df.daa.raw$sig)[levels(df.daa.raw$sig) != "Not Sig."])); head(df.enrich.pathway.raw)

df.enrich <- list("KO subclass" = df.enrich.subclass.raw, "KO pathway" = df.enrich.pathway.raw)

openxlsx::write.xlsx(x = df.enrich, file = paste0(path.tb.dir, "/diff_abund/enrichr.xlsx"), rowNames = F)

rm(list = ls(pattern = "[.]?tmp[.]?"))

# Freq plot

tmp.daa.met.raw <- 
  df.daa.raw %>% 
  filter(fun_id %in% (tb.aux.ann.ko.def %>% filter(ko_class == "Metabolism") %>% pull(ko_id) %>% unique()))

tmp.daa.met.sig <- 
  tmp.daa.met.raw %>% 
  select(ko_id = fun_id, sig, comp) %>% 
  merge(., tb.aux.ann.ko.def %>% filter(ko_class == "Metabolism") %>% select(ko_id, ko_class, ko_subclass) %>% distinct(), all.x = T)

tmp.daa.met.freq <- 
  tmp.daa.met.sig %>% 
  group_by(sig, ko_class, ko_subclass, comp) %>% 
  summarise(freq = n(), .groups = "drop") %>% 
  data.frame(check.names = F) %>% 
  mutate(sig = factor(sig, c(rev(names(c(colors.et, colors.gt))), "Not Sig."))); head(tmp.daa.met.freq)

tmp.daa.met.enrich <-
  df.enrich.subclass.raw %>%
  filter(p.adjust <= 0.05) %>% 
  select(sig, ko_class, ko_subclass, comp, RichFactor) %>% 
  mutate(my.shape = ifelse(RichFactor > 0, 24, 23)) %>% 
  select(-RichFactor)

tmp.daa.met.freq <- 
  merge(tmp.daa.met.freq, tmp.daa.met.enrich, all.x = T) %>% 
  group_by(ko_subclass, comp) %>% 
  mutate(my.pos = ifelse(!is.na(my.shape), sum(freq) + 100, NA_integer_)) %>% 
  ungroup() %>% 
  data.frame(check.names = F) %>% 
  arrange(comp) %>% 
  mutate(comp2 = 
           case_when(
             comp == "Belgian (n=39)|Yanomami (n=78)" ~ "BEL × YANO", 
             comp == "Belgium (n=39)|Bicho-Açu (n=31)" ~ "BEL × BIC", 
             comp == "Belgium (n=39)|Curuá (n=20)" ~ "BEL × CUR", 
             comp == "Belgium (n=39)|Xamakorona (n=27)" ~ "BEL × XAM", 
             comp == "Bicho-Açu (n=31)|Curuá (n=20)" ~ "BIC × CUR", 
             comp == "Bicho-Açu (n=31)|Xamakorona (n=27)" ~ "BIC × XAM", 
             comp == "Curuá (n=20)|Xamakorona (n=27)" ~ "CUR × XAM"
           )) %>% 
  mutate(comp2 = factor(comp2, unique(comp2))); head(tmp.daa.met.freq)

# Side annotation bar
tmp.gg.daa.met.freq.1 <- 
  ggplot(tmp.daa.met.freq, aes(x = 1, y = ko_subclass, fill = ko_subclass)) +
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.ko.met) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.daa.met.freq.1

tmp.colors <- c(colors.et, colors.gt)[names(c(colors.et, colors.gt)) %in% unique(tmp.daa.met.freq$sig)]

# main plot
tmp.gg.daa.met.freq.2 <-
  ggplot(tmp.daa.met.freq, aes(x = freq, y = ko_subclass, fill = sig)) + 
  facet_grid(. ~ comp2) +
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_bar(position="stack", stat="identity") +
  geom_point(aes(shape = my.shape, x = my.pos, fill = sig), size = 1.75, color = "black") +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_shape_identity() +
  scale_fill_manual(name = "", values = c(tmp.colors, "Not Sig." = "gray75")) +  
  xlab("<br>Orthologous gene count") + ylab("") + 
  my.theme.2 +
  theme(panel.spacing = unit(.35, "lines")) + 
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.daa.met.freq.2

tmp.gg.daa.met.freq <- tmp.gg.daa.met.freq.1 + tmp.gg.daa.met.freq.2 + plot_layout(nrow = 1, widths = c(.75, 99.25)); tmp.gg.daa.met.freq

{
  png(filename = paste0(path.fg.dir, "/diff_abund/daa-freq-enrich.png"), width = 5000 * 2.75, height = 5000 * 0.55, units = "px", res = 1200, type = "cairo")
  
  print(tmp.gg.daa.met.freq)
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))


#### Enriched Pathways ---------------------------------------------------------


tmp.ls.enrich.gg <- list()

# Belgium vs. Yanomami

tmp.comps <- c("Belgium (n=39)|Bicho-Açu (n=31)", 
               "Belgium (n=39)|Curuá (n=20)", 
               "Belgium (n=39)|Xamakorona (n=27)")


tmp.tb.enrich.pathway.gg <- 
  df.enrich.pathway.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(p.adjust <= 0.05) %>% 
  arrange(comp) %>% 
  mutate(comp2 = 
           case_when(
             comp == "Belgian (n=39)|Yanomami (n=78)" ~ "BEL × YANO", 
             comp == "Belgium (n=39)|Bicho-Açu (n=31)" ~ "BEL × BIC", 
             comp == "Belgium (n=39)|Curuá (n=20)" ~ "BEL × CUR", 
             comp == "Belgium (n=39)|Xamakorona (n=27)" ~ "BEL × XAM", 
             comp == "Bicho-Açu (n=31)|Curuá (n=20)" ~ "BIC × CUR", 
             comp == "Bicho-Açu (n=31)|Xamakorona (n=27)" ~ "BIC × XAM", 
             comp == "Curuá (n=20)|Xamakorona (n=27)" ~ "CUR × XAM"
           )) %>% 
  mutate(comp2 = factor(comp2, unique(comp2))) %>% 
  mutate(ko_pathway = str_replace(ko_pathway, "\\[PATH:", "[")) %>% 
  mutate(
    tmp1 = str_trunc(ko_pathway, width = 30, side = "right"), 
    tmp2 = str_replace_all(ko_pathway, ".* \\[", "["),
    ko_pathway = ifelse(str_detect(tmp1, "\\["), ko_pathway, str_glue("{tmp1} {tmp2}")),
    ko_pathway = str_replace(ko_pathway, "\\.\\.\\.", "[...]")) %>% 
  arrange(comp2, abs(RichFactor)) %>% 
  select(-starts_with("tmp")) %>% 
  mutate(ko_pathway = make.unique(ko_pathway, "#")) %>% 
  mutate(ko_pathway = factor(ko_pathway, levels = unique(ko_pathway))); head(tmp.tb.enrich.pathway.gg)

# annotation bar
tmp.gg.enrich.pathway.1 <- 
  ggplot(tmp.tb.enrich.pathway.gg, aes(x = 1, y = ko_pathway, fill = ko_subclass)) +
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1) +
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.02, 0.02)), labels = function(x) str_remove(x, "#.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.ko.met) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        strip.text = element_markdown(color = "#00000000"),
        strip.background = element_rect(fill = "#00000000", color = "#00000000"),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8),
        axis.text.x = element_markdown(color = "#00000000"),
        axis.ticks.x = element_line(color = "#00000000"),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.enrich.pathway.1

# main plot
tmp.gg.enrich.pathway.2 <-
  ggplot(tmp.tb.enrich.pathway.gg %>% mutate(count = as.numeric(str_remove(GeneRatio, "\\/.*"))), aes(x = RichFactor, y = ko_pathway, color = sig, fill = sig)) + 
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1) +
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_segment(aes(x = 0, xend = RichFactor), linetype = "dashed", linewidth = .25, color = "black") +
  geom_point(aes(size = count, fill = sig), color = "black", shape = 21, position = position_dodge(width = .7)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_size_continuous(range = c(1, 5)) +
  scale_fill_manual(values = c(colors.gt)) +  
  guides(fill = "none") + 
  xlab("<br>Rich factor<br>") + 
  my.theme.2 +
  
  theme(legend.position = "right") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.enrich.pathway.2


tmp.ls.enrich.gg[[1]] <- tmp.gg.enrich.pathway.1 +  tmp.gg.enrich.pathway.2 + plot_layout(nrow = 1, widths = c(7, 93))

# Yanomami vs. Yanomami

tmp.comps <- c("Bicho-Açu (n=31)|Curuá (n=20)", 
               "Bicho-Açu (n=31)|Xamakorona (n=27)", 
               "Curuá (n=20)|Xamakorona (n=27)")

tmp.tb.enrich.pathway.gg <- 
  df.enrich.pathway.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(p.adjust <= 0.05) %>% 
  arrange(comp) %>% 
  mutate(comp2 = 
           case_when(
             comp == "Belgian (n=39)|Yanomami (n=78)" ~ "BEL × YANO", 
             comp == "Belgium (n=39)|Bicho-Açu (n=31)" ~ "BEL × BIC", 
             comp == "Belgium (n=39)|Curuá (n=20)" ~ "BEL × CUR", 
             comp == "Belgium (n=39)|Xamakorona (n=27)" ~ "BEL × XAM", 
             comp == "Bicho-Açu (n=31)|Curuá (n=20)" ~ "BIC × CUR", 
             comp == "Bicho-Açu (n=31)|Xamakorona (n=27)" ~ "BIC × XAM", 
             comp == "Curuá (n=20)|Xamakorona (n=27)" ~ "CUR × XAM"
           )) %>% 
  mutate(comp2 = factor(comp2, unique(comp2))) %>% 
  mutate(ko_pathway = str_replace(ko_pathway, "\\[PATH:", "[")) %>% 
  mutate(
    tmp1 = str_trunc(ko_pathway, width = 30, side = "right"), 
    tmp2 = str_replace_all(ko_pathway, ".* \\[", "["),
    ko_pathway = ifelse(str_detect(tmp1, "\\["), ko_pathway, str_glue("{tmp1} {tmp2}")),
    ko_pathway = str_replace(ko_pathway, "\\.\\.\\.", "[...]")) %>% 
  arrange(comp2, abs(RichFactor)) %>% 
  select(-starts_with("tmp")) %>% 
  mutate(ko_pathway = make.unique(ko_pathway, "#")) %>% 
  mutate(ko_pathway = factor(ko_pathway, levels = unique(ko_pathway))); head(tmp.tb.enrich.pathway.gg)

# annotation bar
tmp.gg.enrich.pathway.1 <- 
  ggplot(tmp.tb.enrich.pathway.gg, aes(x = 1, y = ko_pathway, fill = ko_subclass)) +
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1) +
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.02, 0.02)), labels = function(x) str_remove(x, "#.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.ko.met) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        strip.text = element_markdown(color = "#00000000"),
        strip.background = element_rect(fill = "#00000000", color = "#00000000"),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8),
        axis.text.x = element_markdown(color = "#00000000"),
        axis.ticks.x = element_line(color = "#00000000"),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.enrich.pathway.1

# main plot
tmp.gg.enrich.pathway.2 <-
  ggplot(tmp.tb.enrich.pathway.gg %>% mutate(count = as.numeric(str_remove(GeneRatio, "\\/.*"))), aes(x = RichFactor, y = ko_pathway, color = sig, fill = sig)) + 
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1) +
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_segment(aes(x = 0, xend = RichFactor), linetype = "dashed", linewidth = .25, color = "black") +
  geom_point(aes(size = count, fill = sig), color = "black", shape = 21, position = position_dodge(width = .7)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_size_continuous(range = c(1, 5)) +
  scale_fill_manual(values = c(colors.gt)) +  
  guides(fill = "none") + 
  xlab("<br>Rich factor<br>") + 
  my.theme.2 +
  
  theme(legend.position = "right") +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.enrich.pathway.2


tmp.ls.enrich.gg[[2]] <- tmp.gg.enrich.pathway.1 +  tmp.gg.enrich.pathway.2 + plot_layout(nrow = 1, widths = c(7, 93))

print(wrap_plots(tmp.ls.enrich.gg) + plot_layout(ncol = 1, heights = c(2, 1)))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/daa-enrich-pw.png"), width = 5000 * 1.1, height = 5000 * 1.25, units = "px", res = 1200, type = "cairo")
  
  print(wrap_plots(tmp.ls.enrich.gg) + plot_layout(ncol = 1, heights = c(2, 1)))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))


### LEfSe: KO pathway ----------------------------------------------------------


tb.ko.pw.counts <-
  tb.work.fun.ko %>%
  filter(!is.na(ko_pathway)) %>%
  select(ortholog_id, ko_pathway, tb.metad$sample_id) %>%
  distinct() %>%
  group_by(ko_pathway) %>%
  summarise(across(.cols = tb.metad$sample_id, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  arrange(ko_pathway) %>%
  data.frame(check.names = F)

tmp.tb.metad <- tb.metad %>% rename(ID = sample_id)
tmp.tb.count <- tb.ko.pw.counts %>% select(ID = ko_pathway, tmp.tb.metad$ID)

tmp.tb.taxon <-
  tb.ko.pw.counts %>%
  mutate(Kingdom = ko_pathway,
         Phylum = ko_pathway,
         Class = ko_pathway,
         Order = ko_pathway,
         Family = ko_pathway,
         Genus = ko_pathway,
         Species = ko_pathway) %>%
  select(ID = ko_pathway, Kingdom:Species)

row.names(tmp.tb.count) <- tmp.tb.count$ID
row.names(tmp.tb.taxon) <- tmp.tb.taxon$ID
row.names(tmp.tb.metad) <- tmp.tb.metad$ID

tmp.tb.count <- tmp.tb.count %>% select(-ID)
tmp.tb.taxon <- tmp.tb.taxon %>% select(-ID)

tmp.tb.count <- as.matrix(tmp.tb.count)
tmp.tb.taxon <- as.matrix(tmp.tb.taxon)

tmp.tb.count <- otu_table(tmp.tb.count, taxa_are_rows = TRUE)
tmp.tb.taxon <- tax_table(tmp.tb.taxon)
tmp.tb.metad <- sample_data(tmp.tb.metad)

ps.table.ko.pw <- phyloseq(tmp.tb.count, tmp.tb.taxon, tmp.tb.metad)

rm(list = ls(pattern = "^tmp."))

# Comps:	

# 1. Bel vs. Yanom	 

# 2. Bel vs. Bic		
# 3. Bel vs. Cur		
# 4. Bel vs. Xam		

# 5. Bic vs. Cur		
# 6. Bic vs. Xam
# 7. Cur vs. Xam

# 8. Bic vs. Others
# 9. Cur vs. Others
# 10. Xam vs. Others

# Comp 1: Ethnicity

tmp.ps.tables <- ps.table.ko.pw
tmp.comp.factor <- "Ethnicity" 
tmp.comp <- "Belgian (n=39)|Yanomami (n=78)"

tmp.lefse.comp1 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp1)

# Comp 2: Group_tribe::BEL|BIC

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "BEL"), subset_samples(ps.table.ko.pw, Group == "BIC"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Belgium (n=39)|Bicho-Açu (n=31)"

tmp.lefse.comp2 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp2)

# Comp 3: Group_tribe::BEL|CUR

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "BEL"), subset_samples(ps.table.ko.pw, Group == "CUR"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Belgium (n=39)|Curuá (n=20)"

tmp.lefse.comp3 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp3)

# Comp 4: Group_tribe::BEL|XAM

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "BEL"), subset_samples(ps.table.ko.pw, Group == "XAM"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Belgium (n=39)|Xamakorona (n=27)"

tmp.lefse.comp4 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp4)

## Comp 5: Group_tribe::BIC|CUR

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "BIC"), subset_samples(ps.table.ko.pw, Group == "CUR"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Bicho-Açu (n=31)|Curuá (n=20)"

tmp.lefse.comp5 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp5)

## Comp 6: Group_tribe::BIC|XAM

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "BIC"), subset_samples(ps.table.ko.pw, Group == "XAM"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Bicho-Açu (n=31)|Xamakorona (n=27)"

tmp.lefse.comp6 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp6)

# Comp 7: Group_tribe::CUR|XAM

tmp.ps.tables <- merge_phyloseq(subset_samples(ps.table.ko.pw, Group == "CUR"), subset_samples(ps.table.ko.pw, Group == "XAM"))
tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Curuá (n=20)|Xamakorona (n=27)"

tmp.lefse.comp7 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp7)

# Comp 8: Group_tribe::BIC|Others

tmp.ps.tables <- ps.table.ko.pw
sample_data(tmp.ps.tables) <- data.frame(check.names = F, sample_data(tmp.ps.tables)) %>% mutate(Group_tribe = ifelse(Group_tribe == levels(tb.metad$Group_tribe)[2], levels(tb.metad$Group_tribe)[2], "Others"))

tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Bicho-Açu (n=31)|Others"

tmp.lefse.comp8 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp8)

# Comp 9: Group_tribe::CUR|Others

tmp.ps.tables <- ps.table.ko.pw
sample_data(tmp.ps.tables) <- data.frame(check.names = F, sample_data(tmp.ps.tables)) %>% mutate(Group_tribe = ifelse(Group_tribe == levels(tb.metad$Group_tribe)[3], levels(tb.metad$Group_tribe)[3], "Others"))

tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Curuá (n=20)|Others"

tmp.lefse.comp9 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp9)

# Comp 10: Group_tribe::XAM|Others

tmp.ps.tables <- ps.table.ko.pw
sample_data(tmp.ps.tables) <- data.frame(check.names = F, sample_data(tmp.ps.tables)) %>% mutate(Group_tribe = ifelse(Group_tribe == levels(tb.metad$Group_tribe)[4], levels(tb.metad$Group_tribe)[4], "Others"))

tmp.comp.factor <- "Group_tribe" 
tmp.comp <- "Xamakorona (n=27)|Others"

tmp.lefse.comp10 <- 
  tmp.ps.tables %>% 
  run_lefse(taxa_rank = "Kingdom", 
            wilcoxon_cutoff = Inf,
            group = tmp.comp.factor,
            kw_cutoff = Inf,
            multigrp_strat = TRUE,
            lda_cutoff = 0) %>% 
  marker_table() %>% 
  data.frame() %>% 
  remove_rownames() %>% 
  mutate(comp = tmp.comp, padj = p.adjust(pvalue, method = "fdr")); head(tmp.lefse.comp10)

# Filtering

df.lefse.raw <- 
  bind_rows(lapply(ls(pattern = "tmp.lefse.comp"), get)) %>% 
  mutate(comp = factor(comp, levels = unique(comp)))

df.lefse.raw <- 
  merge(tb.aux.ann.ko.def %>% select(ko_class:ko_pathway) %>% distinct(), df.lefse.raw, by.x = "ko_pathway", by.y = "feature", all.y = T) %>% 
  select(ko_class, ko_subclass, feature = ko_pathway, everything()) %>% 
  arrange(comp, enrich_group, -ef_lda)

df.lefse.filt <-
  df.lefse.raw %>% 
  filter(ef_lda > 2, padj < 0.05) %>% 
  filter(enrich_group != "Others")

df.lefse <- list("Raw" = df.lefse.raw, "Filtered LDA>2" = df.lefse.filt)

openxlsx::write.xlsx(x = df.lefse, file = paste0(path.tb.dir, "/diff_abund/lefse.xlsx"), rowNames = F)

# Graphs

# Belgium vs. Yanomami

tmp.comps <- c("Belgium (n=39)|Bicho-Açu (n=31)", 
               "Belgium (n=39)|Curuá (n=20)", 
               "Belgium (n=39)|Xamakorona (n=27)")

tmp.lefse.features <-
  df.lefse.filt %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(ko_class == "Metabolism") %>% 
  pull(feature) %>% 
  unique()

tmp.lefse.features <- 
  df.lefse.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(feature %in% tmp.lefse.features) %>% 
  group_by(across(ko_class:feature)) %>%
  mutate(ef_lda = ifelse(enrich_group == str_remove(comp, "\\|.*"), -ef_lda, ef_lda)) %>% 
  summarize(ef_lda = mean(ef_lda), .groups = "drop") %>% 
  arrange(ef_lda) %>% 
  pull(feature) %>% 
  unique()

tmp.colors <- c("#558B2FFF", "#0277BDFF", "#4527A0FF", 
                "#AED581FF", "#81D4FAFF", "#9575CDFF")

names(tmp.colors) <- c("Bicho-Açu (n=31); q-value < 0.05", 
                       "Curuá (n=20); q-value < 0.05", 
                       "Xamakorona (n=27); q-value < 0.05",
                       "Bicho-Açu (n=31); q-value ≥ 0.05",
                       "Curuá (n=20); q-value ≥ 0.05",
                       "Xamakorona (n=27); q-value ≥ 0.05"); tmp.colors

gg.leg.daa <-
  ggplot(names(tmp.colors) %>% data.frame() %>% mutate(across(everything(), .fns = ~factor(., unique(.)))), aes(x = 1, y = ., fill = .)) + 
  geom_point(shape = 22, size = 3) + 
  scale_fill_manual(name = "", values = tmp.colors) +  
  my.theme.1 + 
  theme(legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8, colour = 'black', margin = margin(0, 0, 0, 5)),
        legend.key.size = unit(.5, 'lines'),
        legend.justification = c(0, .5), 
        plot.margin = unit(c(0, 0, 0, 0), 'cm'))

gg.leg.daa <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.daa)); gg.leg.daa

{
  png(filename = paste0(path.fg.dir, "/legends-daa.png"), width = 5000 * .65, height = 5000 * .5, units = "px", res = 1200, type = "cairo")
  
  print(gg.leg.daa)
  
  dev.off()
}

tmp.tb.lefse.gg <- 
  df.lefse.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(feature %in% tmp.lefse.features) %>% 
  mutate(feature = factor(feature, levels = tmp.lefse.features)) %>% 
  arrange(comp, feature) %>% 
  mutate(enrich_group2 = ifelse(padj < .05, 
                                paste0(str_remove(comp, "^.*\\|"),"; q-value < 0.05"), 
                                paste0(str_remove(comp, "^.*\\|"),"; q-value ≥ 0.05"))) %>% 
  mutate(feature = str_replace(feature, "\\[PATH:", "[")) %>% 
  mutate(
    tmp1 = str_trunc(feature, width = 30, side = "right"), 
    tmp2 = str_replace_all(feature, ".* \\[", "["),
    feature = ifelse(str_detect(tmp1, "\\["), feature, str_glue("{tmp1} {tmp2}")),
    feature = str_replace(feature, "\\.\\.\\.", "[...]")) %>% 
  select(-starts_with("tmp")) %>% 
  mutate(feature = factor(feature, levels = unique(feature))) %>% 
  
  mutate(ko_subclass2 = case_when(
    ko_subclass == "Carbohydrate metabolism" ~ "Carbohydrate and energy",
    ko_subclass == "Energy metabolism" ~ "Carbohydrate and energy",
    
    ko_subclass == "Amino acid metabolism" ~ "Amino acids",
    ko_subclass == "Metabolism of other amino acids" ~ "Amino acids",
    
    ko_subclass == "Lipid metabolism" ~ "Lipids and glycans",
    ko_subclass == "Glycan biosynthesis and metabolism" ~ "Lipids and glycans",
    
    ko_subclass == "Nucleotide metabolism" ~ "Nucleotides, cofactors and vitamins",
    ko_subclass == "Metabolism of cofactors and vitamins" ~ "Nucleotides, cofactors and vitamins",
    
    ko_subclass == "Biosynthesis of other secondary metabolites" ~ "Specialized metabolites",
    ko_subclass == "Metabolism of terpenoids and polyketides" ~ "Specialized metabolites",
    
    ko_subclass == "Xenobiotics biodegradation and metabolism" ~ "Xenobiotics", 
    .default = NA_character_)) %>% 
  mutate(ko_subclass2 = factor(ko_subclass2, levels = c("Carbohydrate and energy",
                                                        "Amino acids",
                                                        "Lipids and glycans",
                                                        "Nucleotides, cofactors and vitamins",
                                                        "Specialized metabolites",
                                                        "Xenobiotics")))

tmp.ls.lefse.gg <- list()
tmp.ls.lefse.gg.alt <- list()
tmp.ls.lefse.gg.hei <- list()

for (i in levels(tmp.tb.lefse.gg$ko_subclass2)) {
  
  tmp.top.15.features <- 
    tmp.tb.lefse.gg %>% 
    mutate(ef_lda = ifelse(enrich_group == str_remove(comp, "\\|.*"), -ef_lda, ef_lda)) %>% 
    filter(ko_subclass2 == i) %>% 
    group_by(across(ko_class:feature)) %>% 
    summarize(ef_lda = mean(ef_lda), .groups = "drop") %>% 
    arrange(-abs(ef_lda)) %>% 
    slice_head(n = 10) %>% 
    arrange(ef_lda) %>% 
    pull(feature)
  
  # annotation bar
  tmp.gg.lefse.1 <- 
    
    tmp.tb.lefse.gg %>% 
    filter(ko_subclass2 == i) %>% 
    filter(feature %in% tmp.top.15.features) %>% 
    
    ggplot(., aes(x = 1, y = feature, fill = ko_subclass)) +
    geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
    scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(name = "", values = colors.ko.met) +  
    my.theme.2 + 
    theme(panel.border = element_rect(colour = "#00000000", fill = NA),
          
          axis.line.y = element_line(color = "#00000000"),
          axis.line.x = element_line(color = "#00000000"),
          
          axis.text.y = element_markdown(size = 8),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.lefse.1
  
  # heatmap
  tmp.dt.mean <-
    ps.table.ko.pw %>% 
    phyloseq_standardize_otu_abundance(physeq = ., method = 'total') %>% 
    otu_table() %>% 
    t() %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column("sample_id") %>% 
    pivot_longer(cols = -sample_id, names_to = "feature", values_to = "perc") %>% 
    merge(tb.metad, .) %>% 
    group_by(Group_tribe, feature) %>% 
    summarise(perc = mean(perc, na.rm = T), .groups = "drop")
  
  tmp.mt.mean <- 
    tmp.dt.mean %>% 
    pivot_wider(names_from = "feature", values_from = "perc") %>% 
    column_to_rownames("Group_tribe") %>% 
    as.matrix()
  
  tmp.tb.clr <-
    microbiome::transform(tmp.mt.mean, transform = "clr") %>% 
    scale() %>% t() %>% 
    data.frame(check.names = F) %>% 
    rownames_to_column("feature") %>% 
    pivot_longer(cols = any_of(tb.metad$Group_tribe), names_to = "Group_tribe", values_to = "groupwise_zscore") %>% 
    data.frame(check.names = F) %>% 
    mutate(feature = str_replace(feature, "\\[PATH:", "[")) %>% 
    mutate(
      tmp1 = str_trunc(feature, width = 30, side = "right"), 
      tmp2 = str_replace_all(feature, ".* \\[", "["),
      feature = ifelse(str_detect(tmp1, "\\["), feature, str_glue("{tmp1} {tmp2}")),
      feature = str_replace(feature, "\\.\\.\\.", "[...]")) %>% 
    select(-starts_with("tmp")) %>% 
    filter(feature %in% tmp.tb.lefse.gg$feature) %>% 
    merge(., tmp.tb.lefse.gg %>% 
            select(ko_class, ko_subclass, ko_subclass2, feature) %>% 
            distinct(), all.x = T) %>% 
    mutate(feature = factor(feature, levels(tmp.tb.lefse.gg$feature))) 
  
  
  tmp.tb.clr.gg <- 
    tmp.tb.clr %>% filter(ko_subclass2 == i) %>% 
    filter(feature %in% tmp.top.15.features) 
  
  tmp.gg.lefse.2 <- 
    ggplot(data = tmp.tb.clr.gg, mapping = aes(x = Group_tribe, y = feature, fill = round(groupwise_zscore, 3))) +
    geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
    scale_fill_gradientn(colours = c("#4A7BB7FF", "#6EA6CDFF", "#98CAE1FF", "#FFFFFFFF", "#FDB366FF", "#F67E4BFF", "#DD3D2DFF"), 
                         breaks = seq(-max(ceiling(tmp.tb.clr$groupwise_zscore)), max(ceiling(tmp.tb.clr$groupwise_zscore)), 1), 
                         limits = c(-max(abs(ceiling(tmp.tb.clr$groupwise_zscore * 10^3) / 10^3)), 
                                    max(abs(ceiling(tmp.tb.clr$groupwise_zscore * 10^3) / 10^3))),
                         name = "Z-score") + 
    guides(fill = guide_colourbar(barwidth = 3.5, 
                                  barheight = 0.25,
                                  label.position = "bottom", 
                                  title.position = "top", 
                                  title.hjust = .5, 
                                  draw.ulim = T, 
                                  draw.llim = T)) +
    scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
    scale_x_discrete(expand = expansion(mult = c(0, 0)), position = "top") +
    my.theme.1 + 
    theme(legend.position = "bottom", 
          legend.title = element_text(size = 8),
          legend.text = element_text(size = 6),
          
          axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = .5),
          axis.text.y = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks.y = element_blank(), 
          plot.margin = unit(c(0, .25, 0, .25), 'cm')); tmp.gg.lefse.2
  
  # main plot
  tmp.gg.lefse.3 <-
    
    tmp.tb.lefse.gg %>% 
    filter(ko_subclass2 == i) %>% 
    filter(feature %in% tmp.top.15.features) %>% 
    mutate(ef_lda = ifelse(enrich_group == str_remove(comp, "\\|.*"), -ef_lda, ef_lda)) %>% 
    
    ggplot(., aes(x = ef_lda, y = feature, color = enrich_group2, fill = enrich_group2)) +
    ggstats::geom_stripped_rows(color = NA) +
    geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
    geom_bar(position = position_dodge(), stat = "identity", width = .75, color = "black", linewidth = .15) +
    geom_vline(xintercept = 0, color = "gray10", linetype = "solid", linewidth = .25) +
    scale_x_continuous(expand = expansion(mult = c(0.025, 0.025)), 
                       limits = ~ c(-1, 1) * max(abs(tmp.tb.lefse.gg$ef_lda), na.rm = T)) +
    scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
    scale_fill_manual(values = c(tmp.colors)) +  
    scale_color_manual(values = c(tmp.colors)) +  
    xlab("<br>LDA score (log<sub>10</sub>)") + ylab("<br>") +
    my.theme.2 +
    theme(axis.title.y = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.lefse.3
  
  # title
  tmp.gg.lefse.4 <-
    
    tmp.tb.clr %>% filter(ko_subclass2 == i) %>% 
    
    ggplot(., aes(x = 1, y = 1)) +
    geom_tile(fill = "white") +
    geom_text(aes(label = ko_subclass2), size = 3.5, fontface = "bold", check_overlap = T) +
    scale_y_continuous(expand = expansion(mult = 0, add = 0)) +
    scale_x_discrete(expand = expansion(mult = 0.1, add = 0)) +
    theme_void(base_family = "Liberation Sans") +
    theme(strip.text.x = element_blank(),
          plot.margin = unit(c(0, .25, 0, .25), 'cm')); tmp.gg.lefse.4
  
  # saving
  
  tmp.ls.lefse.gg[[i]] <- 
    tmp.gg.lefse.1 +
    tmp.gg.lefse.2 + 
    tmp.gg.lefse.3 + 
    tmp.gg.lefse.4 + plot_layout(nrow = 1, widths = c(1.5, 13.5, 29, 56))
  
  tmp.ls.lefse.gg.alt[[i]] <- 
    tmp.gg.lefse.1 +
    tmp.gg.lefse.3 + plot_layout(nrow = 1, widths = c(5, 95))
  
  tmp.ls.lefse.gg.hei[[i]] <-
    tmp.tb.lefse.gg %>% 
    filter(ko_subclass2 == i) %>% 
    filter(feature %in% tmp.top.15.features) %>% 
    pull(feature) %>% 
    unique() %>% 
    length()
  
}; rm(i)

print(wrap_plots(tmp.ls.lefse.gg) + plot_layout(ncol = 1, heights = unlist(tmp.ls.lefse.gg.hei)))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/lefse-panel-a.png"), width = 2500 * 1.5, height = 2500 * 4.7, units = "px", res = 600, type = "cairo")
  
  print(wrap_plots(tmp.ls.lefse.gg) + plot_layout(ncol = 1, heights = unlist(tmp.ls.lefse.gg.hei)))
  
  dev.off()
}

# saving


print(wrap_plots(tmp.ls.lefse.gg.alt) + plot_layout(ncol = 1, heights = unlist(tmp.ls.lefse.gg.hei)))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/lefse-panel-a-alt.png"), width = 2500 * .85, height = 2500 * 2.25, units = "px", res = 600, type = "cairo")
  
  print(wrap_plots(tmp.ls.lefse.gg.alt) + plot_layout(ncol = 1, heights = unlist(tmp.ls.lefse.gg.hei)))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))

# Yanomami vs. Yanomami

tmp.comps <- c("Bicho-Açu (n=31)|Curuá (n=20)", 
               "Bicho-Açu (n=31)|Xamakorona (n=27)", 
               "Curuá (n=20)|Xamakorona (n=27)")

tmp.df.lefse.filt.mult <- 
  df.lefse.filt %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(ko_class == "Metabolism") %>% 
  mutate(ef_lda = ifelse(enrich_group == str_remove(comp, "\\|.*"), -ef_lda, ef_lda)) %>% 
  mutate(feature = str_replace(feature, "\\[PATH:", "[")) %>% 
  mutate(
    tmp1 = str_trunc(feature, width = 30, side = "right"), 
    tmp2 = str_replace_all(feature, ".* \\[", "["),
    feature = ifelse(str_detect(tmp1, "\\["), feature, str_glue("{tmp1} {tmp2}")),
    feature = str_replace(feature, "\\.\\.\\.", "[...]")) %>% 
  select(-starts_with("tmp")) %>% 
  arrange(comp, ef_lda) %>% 
  mutate(feature = make.unique(feature, "#")) %>% 
  mutate(feature = factor(feature, levels = unique(feature))) %>% 
  mutate(comp2 = 
           case_when(
             comp == "Belgian (n=39)|Yanomami (n=78)" ~ "BEL × YANO", 
             comp == "Belgium (n=39)|Bicho-Açu (n=31)" ~ "BEL × BIC", 
             comp == "Belgium (n=39)|Curuá (n=20)" ~ "BEL × CUR", 
             comp == "Belgium (n=39)|Xamakorona (n=27)" ~ "BEL × XAM", 
             comp == "Bicho-Açu (n=31)|Curuá (n=20)" ~ "BIC × CUR", 
             comp == "Bicho-Açu (n=31)|Xamakorona (n=27)" ~ "BIC × XAM", 
             comp == "Curuá (n=20)|Xamakorona (n=27)" ~ "CUR × XAM"
           )) %>% 
  mutate(comp2 = factor(comp2, unique(comp2))); tmp.df.lefse.filt.mult


# Side annotation bar
tmp.gg.lefse.1 <- 
  
  tmp.df.lefse.filt.mult %>% 
  
  ggplot(., aes(x = 1, y = feature, fill = ko_subclass)) +  
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1, axes = "all") +
  
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01)), labels = function(x) str_remove(x, "#.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.ko.met) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        strip.text = element_markdown(color = "#00000000"),
        strip.background = element_rect(fill = "#00000000", color = "#00000000"),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8),
        axis.text.x = element_markdown(color = "#00000000"),
        axis.ticks.x = element_line(color = "#00000000"),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.lefse.1

tmp.gg.lefse.2 <- 
  
  tmp.df.lefse.filt.mult %>% 
  
  ggplot(., aes(x = ef_lda, y = feature, color = enrich_group, fill = enrich_group)) + 
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1, axes = "all") +
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_bar(position = position_dodge(), stat = "identity", width = .75, color = "black", linewidth = .15) +
  geom_vline(xintercept = 0, color = "gray10", linetype = "solid", linewidth = .25) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01)), labels = function(x) str_remove(x, "#.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0.025, 0.025))) +
  scale_fill_manual(values = c(colors.gt)) +  
  xlab("<br>LDA score (log<sub>10</sub>)<br>") + 
  my.theme.2 +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.lefse.2


tmp.gg.lefse.1 + tmp.gg.lefse.2 + plot_layout(nrow = 1, widths = c(5, 95))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/lefse-panel-b.png"), width = 5000 * .85, height = 5000 * 2.5, units = "px", res = 1200, type = "cairo")
  
  print(tmp.gg.lefse.1 + tmp.gg.lefse.2 + plot_layout(nrow = 1, widths = c(5, 95)))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))


## SCFA ------------------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/scfa"))) { dir.create(str_glue("{path.fg.dir}/scfa"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/scfa"))) { dir.create(str_glue("{path.tb.dir}/scfa"), recursive = T) }


### SCFA classes ---------------------------------------------------------------


tb.work.fun.ko2 <-
  tb.work %>% 
  select(ortholog_id, any_of(tb.metad$sample_id)) %>%
  group_by(ortholog_id) %>%
  summarise(across(where(is.numeric), ~sum(.x, na.rm = T)), .groups = "drop") %>%
  merge(tb.ann, ., all.y = T) %>%
  separate_longer_delim(., ko_id, delim = ",") %>%
  select(ortholog_id, starts_with("ko_"), any_of(tb.metad$sample_id)); tb.work.fun.ko2

tb.scfa.info <- 
  bind_rows(
    ls.info.ko[["md"]] %>% 
      filter(str_detect(md_id, "M00377|M00579")) %>% 
      pull(md_definition) %>% 
      str_split(., "[[:punct:]]") %>% 
      unlist() %>% 
      str_split(., "\\|") %>% 
      unlist() %>% 
      c(., "K01905") %>% 
      unique() %>% 
      data.frame(check.names = F, ko_id = .) %>% 
      filter(ko_id != "") %>% 
      mutate(scfa_pathway = "Acetogenesis"),
    
    ls.info.ko[["def"]] %>% 
      filter(str_detect(D3, "Butanoate metabolism")) %>% 
      pull(ko_id) %>% 
      unique() %>% 
      data.frame(check.names = F, ko_id = .) %>% 
      filter(ko_id != "") %>% 
      mutate(scfa_pathway = "Butanogenesis"),
    
    ls.info.ko[["def"]] %>% 
      filter(str_detect(D3, "Propanoate metabolism")) %>% 
      pull(ko_id) %>% 
      unique() %>% 
      data.frame(check.names = F, ko_id = .) %>% 
      filter(ko_id != "") %>% 
      mutate(scfa_pathway = "Propanogenesis")
  ) %>% 
  mutate(scfa_pathway = factor(scfa_pathway, levels = unique(scfa_pathway))) %>% 
  arrange(scfa_pathway, ko_id)

tb.scfa.work <- 
  merge(tb.work.fun.ko2, tb.scfa.info) %>% 
  select(ortholog_id, var = scfa_pathway, any_of(tb.metad$sample_id)) %>% 
  distinct() %>%
  group_by(var) %>%
  summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = any_of(tb.metad$sample_id), names_to = "sample_id", values_to = "value") %>% 
  merge(., tb.metad); tb.scfa.work


# Group

tmp.scfa.summ <- 
  fun.get.summary(tb = tb.scfa.work,
                  gp_comp = "Group_tribe", 
                  gp_facet = "var",
                  value_var = "value"); tmp.scfa.summ

tmp.scfa.kruskal <- 
  fun.get.kruskal(tb = tb.scfa.work, 
                  gp_comp = "Group", 
                  gp_facet = "var", 
                  value_var = "value"); tmp.scfa.kruskal

tmp.scfa.compm <- 
  fun.get.wilcox(tb = tb.scfa.work, 
                 gp_comp = "Group", 
                 gp_facet = "var", 
                 value_var = "value", 
                 tb.stat = tmp.scfa.kruskal, 
                 alpha.global = 0.1, 
                 p_adjust_method = "fdr"); tmp.scfa.compm

tmp.scfa.gg <- 
  fun.get.boxp.compm.group(tb = tb.scfa.work, 
                           tb.compm = tmp.scfa.compm, 
                           tb.kruskal = tmp.scfa.kruskal,
                           gp_facet = "var", 
                           gp_comp = "Group",
                           gp_fill = "Group_tribe",
                           value_var = "value",
                           only.sig = T,
                           alpha = 0.1, 
                           label.type = "star", 
                           color.set = colors.gt) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)), label = fun.get.scientific) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(1, "cm"),
        plot.title = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); tmp.scfa.gg

# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-scfa-group.png"), width = 5000 * 1.65, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(tmp.scfa.gg)
  
  dev.off()
}

# Saving tables

tmp.scfa <- list(
  
  "Measures" = tb.scfa.work,
  
  "Summary" = tmp.scfa.summ,
  
  "Kruskal" = tmp.scfa.kruskal,
  
  "post-hoc" = tmp.scfa.compm
  
)

openxlsx::write.xlsx(x = tmp.scfa, file = paste0(path.tb.dir, "/scfa/scfa-group.xlsx"), rowNames = F)

# Ethnicity

tmp.scfa.work <- tb.scfa.work %>% mutate(Ethnicity2 = str_replace(Ethnicity, " \\(", "<br>("))

tmp.scfa.summ <- 
  fun.get.summary(tb = tmp.scfa.work,
                  gp_comp = "Ethnicity2", 
                  gp_facet = "var",
                  value_var = "value"); tmp.scfa.summ

tmp.scfa.compm <- 
  fun.get.wilcox(tb = tmp.scfa.work, 
                 gp_comp = "Ethnicity2", 
                 gp_facet = "var", 
                 value_var = "value",
                 p_adjust_method = "fdr"); tmp.scfa.compm

tmp.scfa.gg <- 
  fun.get.boxp.compm.pair(tb = tmp.scfa.work, 
                          tb.compm = tmp.scfa.compm, 
                          gp_facet = "var", 
                          gp_comp = "Ethnicity2",
                          gp_fill = "Ethnicity",
                          value_var = "value",
                          only.sig = T,
                          alpha = 0.1, 
                          label.type = "star", 
                          color.set = colors.et) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)), label = fun.get.scientific) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(1, "cm"),
        plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(lineheight = 1.15)); tmp.scfa.gg


# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-scfa-ethnicity.png"), width = 5000 * 1.65, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(tmp.scfa.gg)
  
  dev.off()
}

# Saving tables

tmp.scfa <- list(
  
  "Measures" = tb.scfa.work,
  
  "Summary" = tmp.scfa.summ,
  
  "Wilcoxon" = tmp.scfa.compm
  
)

openxlsx::write.xlsx(x = tmp.scfa, file = paste0(path.tb.dir, "/scfa/scfa-ethnicity.xlsx"), rowNames = F)

rm(list = ls(pattern = "[.]?scfa[.]?"))
rm(list = ls(pattern = "[.]?tmp[.]?"))


### Butyrate synthesis PW ------------------------------------------------------


# Data wrangling

tb.work
tb.work.fun.ko2
tb.ann

tb.buty.info <- 
  read.delim(paste0(path.wk.dir, "/misc/pathways-but.tsv"), header = T, sep = "\t") %>% 
  rename(ko_id = fun_id, buty_pathway = pathway) %>% 
  mutate(buty_pathway2 = case_when(
    buty_pathway == "P1" ~ "Acetyl-CoA pathway",
    buty_pathway == "P2" ~ "4-aminobutyrate/Succinate pathway",
    buty_pathway == "P3" ~ "Glutamate pathway",
    buty_pathway == "P4" ~ "Lysine pathway",
    buty_pathway == "T" ~ "Terminal enzymes",
    .default = NA_character_)) %>% 
  select(ko_id, ec, starts_with("buty_")) %>% 
  mutate(across(where(is.character), ~factor(., unique(.)))); head(tb.buty.info)





tb.buty.info2 <- 
  tb.work.fun.ko2 %>% 
  select(ortholog_id:ko_id) %>% 
  merge(., tb.buty.info, by = "ko_id") %>% 
  filter(!is.na(buty_pathway2)); head(tb.buty.info2)

# Analysis

# overall diff in pathways

tb.buty.work.fun.ko <- 
  merge(tb.work.fun.ko2, tb.buty.info) %>% 
  select(ortholog_id, ko_id, ec:buty_pathway2, any_of(tb.metad$sample_id)) %>% 
  distinct()

tmp.buty.work <- 
  tb.buty.work.fun.ko %>%  
  select(ortholog_id, var = buty_pathway, any_of(tb.metad$sample_id)) %>% 
  distinct() %>%
  group_by(var) %>%
  summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = any_of(tb.metad$sample_id), names_to = "sample_id", values_to = "value") %>% 
  merge(., tb.metad); tmp.buty.work


# Group

tmp.buty.summ <- 
  fun.get.summary(tb = tmp.buty.work,
                  gp_comp = "Group_tribe", 
                  gp_facet = "var",
                  value_var = "value"); tmp.buty.summ

tmp.buty.kruskal <- 
  fun.get.kruskal(tb = tmp.buty.work, 
                  gp_comp = "Group", 
                  gp_facet = "var", 
                  value_var = "value"); tmp.buty.kruskal

tmp.buty.compm <- 
  fun.get.wilcox(tb = tmp.buty.work, 
                 gp_comp = "Group", 
                 gp_facet = "var", 
                 value_var = "value", 
                 tb.stat = tmp.buty.kruskal, 
                 alpha.global = 0.1, 
                 p_adjust_method = "fdr"); tmp.buty.compm

tmp.buty.gg <- 
  fun.get.boxp.compm.group(tb = tmp.buty.work, 
                           tb.compm = tmp.buty.compm, 
                           tb.kruskal = tmp.buty.kruskal,
                           gp_facet = "var", 
                           gp_comp = "Group",
                           gp_fill = "Group_tribe",
                           value_var = "value",
                           only.sig = T,
                           alpha = 0.1, 
                           label.type = "star", 
                           color.set = colors.gt) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(1, "cm"),
        plot.title = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); tmp.buty.gg

# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-buty-group.png"), width = 5000 * 2.45, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(tmp.buty.gg)
  
  dev.off()
}

# Saving tables

tmp.buty <- list(
  
  "Measures" = tmp.buty.work,
  
  "Summary" = tmp.buty.summ,
  
  "Kruskal" = tmp.buty.kruskal,
  
  "post-hoc" = tmp.buty.compm
  
)

openxlsx::write.xlsx(x = tmp.buty, file = paste0(path.tb.dir, "/scfa/buty-group.xlsx"), rowNames = F)

# Ethnicity

tmp.buty.work <- tmp.buty.work %>% mutate(Ethnicity2 = str_replace(Ethnicity, " \\(", "<br>("))

tmp.buty.summ <- 
  fun.get.summary(tb = tmp.buty.work,
                  gp_comp = "Ethnicity2", 
                  gp_facet = "var",
                  value_var = "value"); tmp.buty.summ

tmp.buty.compm <- 
  fun.get.wilcox(tb = tmp.buty.work, 
                 gp_comp = "Ethnicity2", 
                 gp_facet = "var", 
                 value_var = "value",
                 p_adjust_method = "fdr"); tmp.buty.compm

tmp.buty.gg <- 
  fun.get.boxp.compm.pair(tb = tmp.buty.work, 
                          tb.compm = tmp.buty.compm, 
                          gp_facet = "var", 
                          gp_comp = "Ethnicity2",
                          gp_fill = "Ethnicity",
                          value_var = "value",
                          only.sig = T,
                          alpha = 0.1, 
                          label.type = "star", 
                          color.set = colors.et) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(1, "cm"),
        plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(lineheight = 1.15)); tmp.buty.gg


# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-buty-ethnicity.png"), width = 5000 * 2.45, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(tmp.buty.gg)
  
  dev.off()
}

# Saving tables

tmp.buty <- list(
  
  "Measures" = tmp.buty.work,
  
  "Summary" = tmp.buty.summ,
  
  "Wilcoxon" = tmp.buty.compm
  
)

openxlsx::write.xlsx(x = tmp.buty, file = paste0(path.tb.dir, "/scfa/buty-ethnicity.xlsx"), rowNames = F)

# diffs w/ deseq2 on selected

tb.buty.daa <- merge(tb.buty.info, df.daa.raw %>% rename(ko_id = fun_id)); head(tb.buty.daa)

tb.buty.daa %>% 
  filter(as.numeric(comp) %in% c(1)) %>% 
  arrange(comp, buty_pathway) -> tmp.buty.daa.comp1; tmp.buty.daa.comp1

tb.buty.daa %>% 
  filter(as.numeric(comp) %in% c(2:7)) %>% 
  arrange(comp, buty_pathway) -> tmp.buty.daa.comp27; tmp.buty.daa.comp27

openxlsx::write.xlsx(x = tb.buty.info, file = paste0(path.tb.dir, "/scfa/buty-info.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = tmp.buty.daa.comp1, file = paste0(path.tb.dir, "/scfa/buty-daa-comp1.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = tmp.buty.daa.comp27, file = paste0(path.tb.dir, "/scfa/buty-daa-comp27.xlsx"), rowNames = F)

tmp.buty.daa.list <- 
  tb.buty.daa %>% 
  filter(as.numeric(comp) %in% c(1)) %>% 
  filter(sig != "Not Sig.") %>% 
  select(ko_id:buty_pathway2, sig) %>% 
  arrange(buty_pathway, ec); tmp.buty.daa.list

tmp.buty.work <- 
  merge(tmp.buty.daa.list, tb.buty.work.fun.ko) %>% 
  arrange(ko_id) %>% 
  mutate(var = paste0(buty_pathway, ": ", ko_id)) %>% 
  mutate(var = factor(var, unique(var))) %>% 
  select(ortholog_id, var, any_of(tb.metad$sample_id)) %>% 
  distinct() %>%
  group_by(var) %>%
  summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = any_of(tb.metad$sample_id), names_to = "sample_id", values_to = "value") %>% 
  merge(., tb.metad); tmp.buty.work

# Group

tmp.buty.summ <- 
  fun.get.summary(tb = tmp.buty.work,
                  gp_comp = "Group_tribe", 
                  gp_facet = "var",
                  value_var = "value"); tmp.buty.summ

tmp.buty.kruskal <- 
  fun.get.kruskal(tb = tmp.buty.work, 
                  gp_comp = "Group", 
                  gp_facet = "var", 
                  value_var = "value"); tmp.buty.kruskal

tmp.buty.compm <- 
  fun.get.wilcox(tb = tmp.buty.work, 
                 gp_comp = "Group", 
                 gp_facet = "var", 
                 value_var = "value", 
                 tb.stat = tmp.buty.kruskal, 
                 alpha.global = 0.1, 
                 p_adjust_method = "fdr"); tmp.buty.compm


tmp.buty.compm2 <- 
  tb.buty.daa %>% 
  filter(ko_id %in% tmp.buty.daa.list$ko_id) %>% 
  filter(as.numeric(comp) %in% c(2:7)) %>% 
  mutate(var = paste0(buty_pathway, ": ", ko_id)) %>% 
  select(var, group1 = sampleB, group2 = sampleA, adj.p.value = padj) %>% 
  mutate(across(c(group1, group2), ~ case_when(
    .x == "Belgium (n=39)" ~ "BEL", 
    .x == "Bicho-Açu (n=31)" ~ "BIC", 
    .x == "Curuá (n=20)" ~ "CUR", 
    .x == "Xamakorona (n=27)" ~ "XAM",
    .default = NA_character_))) %>% 
  mutate(across(c(group1, group2), ~ factor(.x, levels = c("BEL", "BIC", "CUR", "XAM")))) %>% 
  merge(tmp.buty.compm %>% 
          select(var, group1, group2), .); tmp.buty.compm2


tmp.buty.gg <- 
  fun.get.boxp.compm.group.mod(tb = tmp.buty.work, 
                               tb.compm = tmp.buty.compm2, 
                               gp_facet = "var", 
                               gp_comp = "Group",
                               gp_fill = "Group_tribe",
                               value_var = "value",
                               only.sig = T,
                               alpha = 0.1, 
                               label.type = "star", 
                               color.set = colors.gt) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(.5, "cm"),
        plot.title = element_blank(),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); tmp.buty.gg

# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-buty-daa-group.png"), width = 5000 * 2.65, height = 5000 * 0.65, units = "px", res = 1200, type = "cairo")
  
  print(tmp.buty.gg)
  
  dev.off()
}

# Saving tables

tmp.buty <- list(
  
  "Measures" = tmp.buty.work,
  
  "Summary" = tmp.buty.summ,
  
  "Kruskal" = tmp.buty.kruskal,
  
  "post-hoc" = tmp.buty.compm2
  
)

openxlsx::write.xlsx(x = tmp.buty, file = paste0(path.tb.dir, "/scfa/buty-daa-group.xlsx"), rowNames = F)

# Ethnicity

tmp.buty.work <- tmp.buty.work %>% mutate(Ethnicity2 = str_replace(Ethnicity, " \\(", "<br>("))

tmp.buty.summ <- 
  fun.get.summary(tb = tmp.buty.work,
                  gp_comp = "Ethnicity2", 
                  gp_facet = "var",
                  value_var = "value"); tmp.buty.summ

tmp.buty.compm <- 
  fun.get.wilcox(tb = tmp.buty.work, 
                 gp_comp = "Ethnicity2", 
                 gp_facet = "var", 
                 value_var = "value",
                 p_adjust_method = "fdr"); tmp.buty.compm

tmp.buty.compm2 <- 
  tb.buty.daa %>% 
  filter(ko_id %in% tmp.buty.daa.list$ko_id) %>% 
  filter(as.numeric(comp) %in% c(1)) %>% 
  mutate(var = paste0(buty_pathway, ": ", ko_id)) %>% 
  select(var, group1 = sampleB, group2 = sampleA, adj.p.value = padj) %>% 
  mutate(across(c(group1, group2), ~ case_when(
    .x == "Belgian (n=39)" ~ "Belgian<br>(n=39)", 
    .x == "Yanomami (n=78)" ~ "Yanomami<br>(n=78)",
    .default = NA_character_))) %>% 
  mutate(across(c(group1, group2), ~ factor(.x, levels = c("Belgian<br>(n=39)", "Yanomami<br>(n=78)")))) %>% 
  merge(tmp.buty.compm %>% 
          select(var, group1, group2), .); tmp.buty.compm2


tmp.buty.gg <- 
  fun.get.boxp.compm.pair(tb = tmp.buty.work, 
                          tb.compm = tmp.buty.compm2, 
                          gp_facet = "var", 
                          gp_comp = "Ethnicity2",
                          gp_fill = "Ethnicity",
                          value_var = "value",
                          only.sig = T,
                          alpha = 0.1, 
                          label.type = "star", 
                          color.set = colors.et) + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + 
  ylab("Counts per million<br>") +
  my.theme.1 + 
  theme(panel.spacing = unit(.5, "cm"),
        plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
        axis.title.y = element_markdown(size = 10, colour = 'black'),
        axis.text.x = element_markdown(lineheight = 1.15)); tmp.buty.gg


# Saving graphs

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-buty-daa-ethnicity.png"), width = 5000 * 2.65, height = 5000 * 0.65, units = "px", res = 1200, type = "cairo")
  
  print(tmp.buty.gg)
  
  dev.off()
}

# Saving tables

tmp.buty <- list(
  
  "Measures" = tmp.buty.work,
  
  "Summary" = tmp.buty.summ,
  
  "Wilcoxon" = tmp.buty.compm
  
)

openxlsx::write.xlsx(x = tmp.buty, file = paste0(path.tb.dir, "/scfa/buty-daa-ethnicity.xlsx"), rowNames = F)

# pathway contribution

tb.buty.funtax <- 
  tb.work %>% 
  merge(., tb.buty.info2 %>% select(ko_id, ortholog_id) %>% distinct(), by = "ortholog_id") %>% 
  select(ortholog_id, ko_id, tax_id, any_of(tb.metad$sample_id)) %>% 
  distinct(); head(tb.buty.funtax)

tmp.buty.funtax.tax <- tb.tax
tmp.buty.funtax.fun <- tb.buty.info2 %>% select(-ortholog_id) %>% distinct() %>% arrange(buty_pathway)

tmp.ls.buty.funtax <- list()
tmp.ls.buty.funtax2 <- list()

for (tmp.funtax.pw in levels(tmp.buty.funtax.fun$buty_pathway)) {
  
  tmp.buty.funtax.fun2 <- tmp.buty.funtax.fun %>% filter(buty_pathway == tmp.funtax.pw)
  
  # Getting the most functionally active genus
  
  tmp.buty.funtax.genus <- 
    
    tb.buty.funtax %>% 
    filter(ko_id %in% tmp.buty.funtax.fun2$ko_id) %>% 
    select(ortholog_id, tax_id, any_of(tb.metad$sample_id)) %>% 
    distinct() %>% 
    group_by(tax_id) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    merge(., tmp.buty.funtax.tax, by = "tax_id", all.x = T) %>% 
    mutate(across(any_of(tb.metad$sample_id), ~replace_na(., 0))) %>% 
    select(Kingdom:Genus, any_of(tb.metad$sample_id)) %>% 
    group_by(across(-any_of(tb.metad$sample_id))) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    rowwise() %>%
    mutate(median_of_cols = mean(c_across(any_of(tb.metad$sample_id)), na.rm = TRUE)) %>%
    ungroup() %>%
    arrange(-median_of_cols) %>% 
    select(median_of_cols, everything()); tmp.buty.funtax.genus
  
  tmp.buty.funtax.top.genus <- 
    tmp.buty.funtax.genus %>% select(Phylum, Genus); tmp.buty.funtax.top.genus
  
  tmp.buty.funtax.top.genus <- 
    tmp.buty.funtax.top.genus %>% 
    mutate(Genus = ifelse(!Genus %in% c(tmp.buty.funtax.genus$Genus %>% head(10)), "Others", Genus)) %>% 
    mutate(Genus = factor(Genus, levels = c(tmp.buty.funtax.genus$Genus %>% head(10), "Others"))) %>% 
    mutate(Phylum = str_remove(Phylum, 'p: ')) %>% 
    mutate(Phylum = ifelse(!Phylum %in% c("Bacteroidota", 
                                          "Bacillota",
                                          "Actinomycetota", 
                                          "Pseudomonadota", 
                                          "Verrucomicrobiota"), "Others", Phylum)) %>% 
    mutate(Phylum = factor(Phylum, 
                           levels = c("Bacteroidota", 
                                      "Bacillota", 
                                      "Actinomycetota", 
                                      "Pseudomonadota", 
                                      "Verrucomicrobiota",
                                      "Others")))
  
  tmp.colors <- 
    list(
      "P1" = c("#905810FF", "#F8D048FF", "#F8F8F8FF", "#D8B050FF", "#E0A030FF", 
               "#F0D888FF", "#D0B070FF", "#705800FF", "#F8E8B8FF", "#805800FF"),
      
      "P2" = c("#B01818FF","#E89888FF","#F8F8F8FF","#A84020FF","#F8A060FF",
               "#F8D0D0FF","#D83030FF","#680000FF","#F88058FF","#D03000FF"),
      
      "P3" = c("#602858FF", "#C080B8FF", "#A84888FF", "#F8F8F8FF", "#385050FF", 
               "#B0B8E0FF", "#404058FF", "#F8A8B8FF", "#E85890FF", "#584078FF"),
      
      "P4" = c("#404058FF","#6090C8FF","#A8D0F8FF","#3868A0FF","#D0E8F8FF",
               "#484868FF","#5870A0FF","#88A0D0FF","#F8F8F8FF","#204088FF"),
      
      "T" = c("#385028FF","#E0E8B0FF","#60C080FF","#F8F8F8FF","#789050FF",
              "#192E27FF","#78A878FF","#486048FF","#B0C880FF","#606840FF"))
  
  tmp.buty.funtax.top.genus$my.colors <- 
    c(tmp.colors[[tmp.funtax.pw]], "#C8C8C8FF")[as.numeric(tmp.buty.funtax.top.genus$Genus)]
  
  tmp.colors <- tmp.buty.funtax.top.genus$my.colors
  names(tmp.colors) <- levels(tmp.buty.funtax.top.genus$Genus)
  
  # Creating funtax top gen legend
  
  tmp.gg.leg.funtax <- 
    
    ggpubr::as_ggplot(ggpubr::get_legend(
      
      ggplot(tmp.buty.funtax.top.genus, aes(x = 1, y = Genus, fill = Genus)) + 
        geom_point(shape = 22, size = 3, stroke = 0.25) + 
        scale_fill_manual(name = "", values = tmp.buty.funtax.top.genus$my.colors) +  
        guides(shape = guide_legend(override.aes = list(size = 2)),
               color = guide_legend(override.aes = list(size = 2)),
               fill = guide_legend(ncol = 1, override.aes = list(size = 2))) +
        my.theme.1 + 
        theme(legend.position = "right",
              legend.title = element_text(size = 7, colour = 'black', face = "bold"),
              legend.text = element_text(size = 6, colour = 'black', margin = margin(0, 0, 0, 2)),
              legend.key.size = unit(6, 'pt'),
              legend.justification = c(0, .5))))
  
  # Group
  
  tmp.tb.gg.buty.funtax.genus <- 
    tmp.buty.funtax.genus %>% 
    mutate(Phylum = str_remove(Phylum, 'p: ')) %>% 
    mutate(Phylum2 = factor(Phylum, levels(tmp.buty.funtax.top.genus$Phylum))) %>% 
    mutate(Genus = ifelse(!Genus %in% c(tmp.buty.funtax.genus$Genus %>% head(10)), "Others", Genus)) %>% 
    mutate(Genus2 = factor(Genus, levels(tmp.buty.funtax.top.genus$Genus))) %>% 
    select(Genus2, tb.metad$sample_id) %>% 
    group_by(Genus2) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    pivot_longer(cols = where(is.numeric), names_to = "sample_id", values_to = "value") %>% 
    merge(tb.metad, .) %>% 
    group_by(Group, Genus2) %>% 
    summarise(value = mean(value, na.rm = T), .groups = "drop") %>% 
    mutate(tmp_pathway = tmp.funtax.pw); tmp.tb.gg.buty.funtax.genus
  
  tmp.gg.buty.funtax.genus <- 
    ggplot(tmp.tb.gg.buty.funtax.genus, 
           aes(x = Group, stratum = Genus2, alluvium = Genus2, y = value, fill = Genus2)) + 
    geom_stratum(color = "#000000FF", alpha = 1, width = .5, linewidth = .15) +
    geom_flow(width = .5) + 
    facet_grid(. ~ tmp_pathway, scales = "free", space = "free") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = 0)) +
    scale_x_discrete(expand = expansion(mult = 0.15, add = 0)) +
    scale_fill_manual(values = tmp.colors) +  
    xlab("") + ylab("Counts per million<br>") + 
    my.theme.2 +
    theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); tmp.gg.buty.funtax.genus
  
  tmp.ls.buty.funtax[[tmp.funtax.pw]] <- tmp.gg.buty.funtax.genus + tmp.gg.leg.funtax + plot_layout(nrow = 1, widths = c(.15, .85))
  
  tmp.ls.buty.funtax2[[tmp.funtax.pw]] <- 
    tmp.tb.gg.buty.funtax.genus %>% 
    select(-tmp_pathway) %>% 
    pivot_wider(names_from = "Group", values_from = "value") %>% 
    rename(Genus = Genus2)
  
}

print(wrap_plots(tmp.ls.buty.funtax) + plot_layout(ncol = 1))

{
  png(filename = paste0(path.fg.dir, "/scfa/bp-buty-taxa-contr-group.png"), width = 5000 * 1.5, height = 5000 * 3, units = "px", res = 1200, type = "cairo")
  
  print(wrap_plots(tmp.ls.buty.funtax) + plot_layout(ncol = 1))
  
  dev.off()
}

openxlsx::write.xlsx(x = tmp.ls.buty.funtax2, file = paste0(path.tb.dir, "/scfa/buty-taxa-contr-group.xlsx"), rowNames = F)

rm(list = ls(pattern = "[.]?tmp[.]?"))

save.image(paste0(path.wk.dir, "functional_260807.RData"))


# End --------------------------------------------------------------------------


# __DUMP__ ---------------------------------------------------------------------


# fun.test <- function(my.id) {
#   
#   ps.table.raw %>% 
#     otu_table() %>% 
#     data.frame(check.names = F) %>% 
#     filter(rownames(.) %in% my.id) %>%
#     t() %>% 
#     data.frame(check.names = F) %>% 
#     rownames_to_column("sample_id") %>% 
#     rename(value = 2) %>% 
#     merge(tb.metad, .) %>% 
#     mutate(var = my.id) -> test.1
#   
#   test.1
#   
#   ls.adiv.summ <- list()
#   ls.adiv.kruskal <- list()
#   ls.adiv.compm <- list()
#   ls.adiv.gg <- list()
#   
#   tmp.adiv <- test.1
#   
#   ls.adiv.summ[[1]] <- 
#     fun.get.summary(tb = tmp.adiv,
#                     gp_comp = "Group_tribe", 
#                     gp_facet = "var",
#                     value_var = "value"); ls.adiv.summ[[1]]
#   
#   ls.adiv.kruskal[[1]] <- 
#     fun.get.kruskal(tb = tmp.adiv, 
#                     gp_comp = "Group", 
#                     gp_facet = "var", 
#                     value_var = "value"); ls.adiv.kruskal[[1]]
#   
#   ls.adiv.compm[[1]] <- 
#     fun.get.wilcox(tb = tmp.adiv, 
#                    gp_comp = "Group", 
#                    gp_facet = "var", 
#                    value_var = "value", 
#                    tb.stat = ls.adiv.kruskal[[1]], 
#                    p_adjust_method = "fdr"); ls.adiv.compm[[1]]
#   
#   ls.adiv.gg[[1]] <- 
#     fun.get.boxp.compm.group(tb = tmp.adiv, 
#                              tb.compm = ls.adiv.compm[[1]], 
#                              tb.kruskal = ls.adiv.kruskal[[1]],
#                              gp_facet = "var", 
#                              gp_comp = "Group",
#                              gp_fill = "Group_tribe",
#                              value_var = "value",
#                              only.sig = T,
#                              alpha = 0.1, 
#                              label.type = "star", 
#                              color.set = colors.gt) + 
#     theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
#           axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8))
#   
#   print(ls.adiv.gg[[1]])
#   
# }
# 
# fun.test("K19709")
# 
# 
# fun.test <- function(my.id) {
#   
#   ps.table.ko.pw %>% 
#     phyloseq_standardize_otu_abundance(physeq = ., method = 'total') %>% 
#     otu_table() %>% 
#     data.frame(check.names = F) %>% 
#     filter(rownames(.) %in% my.id) %>%
#     t() %>% 
#     data.frame(check.names = F) %>% 
#     rownames_to_column("sample_id") %>% 
#     rename(value = 2) %>% 
#     merge(tb.metad, .) %>% 
#     mutate(var = my.id) -> test.1
#   
#   test.1
#   
#   ls.adiv.summ <- list()
#   ls.adiv.kruskal <- list()
#   ls.adiv.compm <- list()
#   ls.adiv.gg <- list()
#   
#   tmp.adiv <- test.1
#   
#   ls.adiv.summ[[1]] <- 
#     fun.get.summary(tb = tmp.adiv,
#                     gp_comp = "Group_tribe", 
#                     gp_facet = "var",
#                     value_var = "value"); ls.adiv.summ[[1]]
#   
#   ls.adiv.kruskal[[1]] <- 
#     fun.get.kruskal(tb = tmp.adiv, 
#                     gp_comp = "Group", 
#                     gp_facet = "var", 
#                     value_var = "value"); ls.adiv.kruskal[[1]]
#   
#   ls.adiv.compm[[1]] <- 
#     fun.get.wilcox(tb = tmp.adiv, 
#                    gp_comp = "Group", 
#                    gp_facet = "var", 
#                    value_var = "value", 
#                    tb.stat = ls.adiv.kruskal[[1]], 
#                    p_adjust_method = "fdr"); ls.adiv.compm[[1]]
#   
#   ls.adiv.gg[[1]] <- 
#     fun.get.boxp.compm.group(tb = tmp.adiv, 
#                              tb.compm = ls.adiv.compm[[1]], 
#                              tb.kruskal = ls.adiv.kruskal[[1]],
#                              gp_facet = "var", 
#                              gp_comp = "Group",
#                              gp_fill = "Group_tribe",
#                              value_var = "value",
#                              only.sig = T,
#                              alpha = 0.1, 
#                              label.type = "star", 
#                              color.set = colors.gt) + 
#     theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
#           axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8))
#   
#   print(ls.adiv.gg[[1]])
#   
# }
# 
# 
# fun.test("Butanoate metabolism [PATH:ko00650]")
# fun.test("K01843")
# fun.test("K01844")
# fun.test("K18011")
# fun.test("K18012")
# fun.test("K18013")
# fun.test("K18014")
# 
# fun.test("K01034")
# fun.test("K00248")
# 
# 
# my.id = "Butanoate metabolism [PATH:ko00650]"
# 
# 
# ps.table.ko.pw %>% 
#   phyloseq_standardize_otu_abundance(physeq = ., method = 'total') %>% 
#   otu_table() %>% 
#   data.frame(check.names = F) %>% 
#   filter(rownames(.) %in% my.id) %>%
#   t() %>% 
#   data.frame(check.names = F) %>% 
#   rownames_to_column("sample_id") %>% 
#   rename(value = 2) %>% 
#   merge(tb.metad, .) %>% 
#   mutate(var = my.id) -> test
# 
# fun.get.summary(tb = test,
#                 gp_comp = "Group_tribe", 
#                 gp_facet = "var",
#                 value_var = "value")
# 
# 
# 
# ps.table.ko.pw %>% 
#   phyloseq_standardize_otu_abundance(physeq = ., method = 'total') %>% 
#   merge_samples(., group = "Group_tribe", fun = rowMeans) %>% 
#   otu_table() %>% t() %>% colSums()

