
# Network Analysis -------------------------------------------------------------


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
library("ggtext")
library("ggstar")
library("patchwork")
library("cowplot")
library("svglite")
library("ComplexHeatmap")
library("openxlsx")
library("xlsx")
library("vegan")
library("phyloseq")
library("microbiome")
library("metagMisc")
library("psych")
library("igraph")
library("qgraph")
library("MCL")
library("SpiecEasi")
library("NetSwan")
library("tidyverse")

getwd()
setwd("~/YanomamiMicrobiome2/")
getwd()

list.dirs()

path.wk.dir <- file.path(getwd(), "task260724_network/")
path.dt.dir <- file.path(getwd(), "tables")

path.fg.dir <- file.path(path.wk.dir, "figures")
path.tb.dir <- file.path(path.wk.dir, "tables")

for (i in c(path.fg.dir, path.tb.dir)) {
  
  if (!dir.exists(i)) { dir.create(i, recursive = T) }
  
}; rm(i)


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


### Network functions ----------------------------------------------------------


# flattenCorrMatrix
# cormat : matrix of the correlation coefficients
# pmat : matrix of the correlation p-values

flattenCorrMatrix <- function(cormat, pmat) {
  ut <- upper.tri(cormat)
  data.frame(
    from = rownames(cormat)[row(cormat)[ut]],
    to = rownames(cormat)[col(cormat)[ut]],
    r  = cormat[ut],
    p = pmat[ut]
  )
}

# Get lower triangle of the correlation matrix
get_lower_tri<-function(cormat){
  cormat[upper.tri(cormat)] <- NA
  return(cormat)
}

# Get upper triangle of the correlation matrix
get_upper_tri <- function(cormat){
  cormat[lower.tri(cormat)]<- NA
  return(cormat)
}

reorder_cormat <- function(cormat){
  # Use correlation between variables as distance
  dd <- as.dist((1-cormat)/2)
  hc <- hclust(dd)
  cormat <-cormat[hc$order, hc$order]
}

reorder_cor_and_p <- function(cormat, pmat){
  dd <- as.dist((1-cormat)/2)
  hc <- hclust(dd)
  cormat <-cormat[hc$order, hc$order]
  pmat <- pmat[hc$order, hc$order]
  list(r = cormat, p = pmat)
}


# Data loading -----------------------------------------------------------------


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

tb.glom.g <- openxlsx::read.xlsx(xlsxFile = paste0("task260722_taxonomy-ecology/tables/profiles/taxa-glom-filt-table.xlsx"), sheet = 5, rowNames = F); tb.glom.g

top.phylum <- c("p: Bacillota", "p: Bacteroidota", "p: Actinomycetota", "p: Pseudomonadota", "p: Verrucomicrobiota")

tb.glom.g.fix <- 
  tb.glom.g %>% 
  filter(!str_detect(Genus, " Un.\\)$")) %>% 
  mutate(Phylum2 = ifelse(Phylum %in% top.phylum, Phylum, "Others")) %>% 
  mutate(Phylum = case_when(
    Phylum2 == Phylum ~ Phylum,
    Phylum2 == "Others" & !str_detect(Kingdom, "d: Bacteria") ~ "Other: Domains",
    Phylum2 == "Others" & str_detect(Kingdom, "d: Bacteria") ~ "Other: Bacteria"))

colors.tax <- c("#B06888FF", "#5080C8FF", "#18C898FF", "#F88048FF", "#E8B800FF", "#C8C8C8FF", "#303028FF")
names(colors.tax) <- c("p: Bacillota", "p: Bacteroidota", "p: Actinomycetota", "p: Pseudomonadota", "p: Verrucomicrobiota", "Other: Bacteria", "Other: Domains")

tb.net.g.abs <- tb.glom.g.fix 

my.group.1 <- (tb.metad$Group_tribe %>% levels(.))[[1]]
my.group.2 <- (tb.metad$Group_tribe %>% levels(.))[[2]]
my.group.3 <- (tb.metad$Group_tribe %>% levels(.))[[3]]
my.group.4 <- (tb.metad$Group_tribe %>% levels(.))[[4]]

my.samples.group.1 <- tb.metad %>% filter(Group_tribe == my.group.1) %>% pull(sample_id)
my.samples.group.2 <- tb.metad %>% filter(Group_tribe == my.group.2) %>% pull(sample_id)
my.samples.group.3 <- tb.metad %>% filter(Group_tribe == my.group.3) %>% pull(sample_id)
my.samples.group.4 <- tb.metad %>% filter(Group_tribe == my.group.4) %>% pull(sample_id)

tb.net.g.rel <- 
  tb.net.g.abs %>% 
  mutate(!!sym(my.group.1) := rowSums(select(., any_of(my.samples.group.1)))) %>% 
  mutate(!!sym(my.group.2) := rowSums(select(., any_of(my.samples.group.2)))) %>% 
  mutate(!!sym(my.group.3) := rowSums(select(., any_of(my.samples.group.3)))) %>% 
  mutate(!!sym(my.group.4) := rowSums(select(., any_of(my.samples.group.4)))) %>% 
  select(-any_of(tb.metad$sample_id)) %>% 
  mutate(across(where(is.numeric), ~./sum(.)))

names(tb.net.g.rel) <- paste0(names(tb.net.g.rel), ".rel")

tb.net.g <- 
  cbind(tb.net.g.abs, tb.net.g.rel) %>% 
  select(Phylum, Taxa = Genus, 
         any_of(my.samples.group.1), starts_with(my.group.1),
         any_of(my.samples.group.2), starts_with(my.group.2),
         any_of(my.samples.group.3), starts_with(my.group.3),
         any_of(my.samples.group.4), starts_with(my.group.4)) %>% 
  mutate(RowSum = (rowSums(select(., any_of(tb.metad$sample_id)))) / sum(rowSums(select(., any_of(tb.metad$sample_id)))),
         RowName = make.unique(Taxa)) %>% 
  arrange(-RowSum) %>% 
  column_to_rownames(., "RowName")

# Subset by treat
tb.count.1 <- tb.net.g %>% select(any_of(my.samples.group.1)) %>% t() %>% data.frame(check.names = F) %>% select(where(~ sum(.) != 0))
tb.count.2 <- tb.net.g %>% select(any_of(my.samples.group.2)) %>% t() %>% data.frame(check.names = F) %>% select(where(~ sum(.) != 0))
tb.count.3 <- tb.net.g %>% select(any_of(my.samples.group.3)) %>% t() %>% data.frame(check.names = F) %>% select(where(~ sum(.) != 0))
tb.count.4 <- tb.net.g %>% select(any_of(my.samples.group.4)) %>% t() %>% data.frame(check.names = F) %>% select(where(~ sum(.) != 0))

# Correlation tables
otu.corr.pearson.1 <- corr.test(tb.count.1, method = "pearson", use = "pairwise", adjust = "fdr", alpha = 0.05)
otu.corr.pearson.2 <- corr.test(tb.count.2, method = "pearson", use = "pairwise", adjust = "fdr", alpha = 0.05)
otu.corr.pearson.3 <- corr.test(tb.count.3, method = "pearson", use = "pairwise", adjust = "fdr", alpha = 0.05)
otu.corr.pearson.4 <- corr.test(tb.count.4, method = "pearson", use = "pairwise", adjust = "fdr", alpha = 0.05)


# Correlation Analysis ---------------------------------------------------------


otu.corr.pearson.flatten.1 <- flattenCorrMatrix(otu.corr.pearson.1$r, otu.corr.pearson.1$p)
otu.corr.pearson.flatten.2 <- flattenCorrMatrix(otu.corr.pearson.2$r, otu.corr.pearson.2$p)
otu.corr.pearson.flatten.3 <- flattenCorrMatrix(otu.corr.pearson.3$r, otu.corr.pearson.3$p)
otu.corr.pearson.flatten.4 <- flattenCorrMatrix(otu.corr.pearson.4$r, otu.corr.pearson.4$p)

bind_rows(
  
  otu.corr.pearson.flatten.1 %>% 
    filter(abs(r) >= 0.5 & p <= 0.05) %>% 
    mutate(group = my.group.1) %>% 
    select(group, everything()),
  
  otu.corr.pearson.flatten.2 %>% 
    filter(abs(r) >= 0.5 & p <= 0.05) %>% 
    mutate(group = my.group.2) %>% 
    select(group, everything()),  
  
  otu.corr.pearson.flatten.3 %>% 
    filter(abs(r) >= 0.5 & p <= 0.05) %>% 
    mutate(group = my.group.3) %>% 
    select(group, everything()),  
  
  otu.corr.pearson.flatten.4 %>% 
    filter(abs(r) >= 0.5 & p <= 0.05) %>% 
    mutate(group = my.group.4) %>% 
    select(group, everything())
  
) -> tmp.correlations; tmp.correlations

openxlsx::write.xlsx(x = tmp.correlations, file = paste0(path.tb.dir, "/network-correlations.xlsx"), rowNames = F)


## Getting edges and nodes -----------------------------------------------------


# Net 1
otu.corr.edges.1 <- 
  otu.corr.pearson.flatten.1 %>% 
  filter(abs(r) >= 0.5 & p <= 0.05) %>%
  dplyr::rename(correlation = r, p.value = p) %>% 
  mutate(type = if_else(correlation > 0, 2, 1))

otu.corr.nodes.1 <- 
  merge(x = sort(unique(c(otu.corr.edges.1$from, otu.corr.edges.1$to))), y = tb.net.g, by.x = 1, by.y = 0, all.x = T) %>% 
  select(Phylum, Taxa = x, any_of(my.samples.group.1), starts_with(my.group.1)) 

# Net 2
otu.corr.edges.2 <- 
  otu.corr.pearson.flatten.2 %>% 
  filter(abs(r) >= 0.5 & p <= 0.05) %>%
  dplyr::rename(correlation = r, p.value = p) %>% 
  mutate(type = if_else(correlation > 0, 2, 1))

otu.corr.nodes.2 <- 
  merge(x = sort(unique(c(otu.corr.edges.2$from, otu.corr.edges.2$to))), y = tb.net.g, by.x = 1, by.y = 0, all.x = T) %>% 
  select(Phylum, Taxa = x, any_of(my.samples.group.2), starts_with(my.group.2)) 

# Net 3
otu.corr.edges.3 <- 
  otu.corr.pearson.flatten.3 %>% 
  filter(abs(r) >= 0.5 & p <= 0.05) %>%
  dplyr::rename(correlation = r, p.value = p) %>% 
  mutate(type = if_else(correlation > 0, 2, 1))

otu.corr.nodes.3 <- 
  merge(x = sort(unique(c(otu.corr.edges.3$from, otu.corr.edges.3$to))), y = tb.net.g, by.x = 1, by.y = 0, all.x = T) %>% 
  select(Phylum, Taxa = x, any_of(my.samples.group.3), starts_with(my.group.3)) 

# Net 4
otu.corr.edges.4 <- 
  otu.corr.pearson.flatten.4 %>% 
  filter(abs(r) >= 0.5 & p <= 0.05) %>%
  dplyr::rename(correlation = r, p.value = p) %>% 
  mutate(type = if_else(correlation > 0, 2, 1))

otu.corr.nodes.4 <- 
  merge(x = sort(unique(c(otu.corr.edges.4$from, otu.corr.edges.4$to))), y = tb.net.g, by.x = 1, by.y = 0, all.x = T) %>% 
  select(Phylum, Taxa = x, any_of(my.samples.group.4), starts_with(my.group.4)) 


## Getting IDs -----------------------------------------------------------------


top.p <- names(colors.tax)

all.ids <- 
  reduce(list(otu.corr.nodes.1, otu.corr.nodes.2, otu.corr.nodes.3, otu.corr.nodes.4), full_join, by = c("Phylum", "Taxa")) %>% 
  mutate(Sum = rowSums(select(., matches(".rel")), na.rm = TRUE)) %>%
  arrange(desc(Sum)) %>% 
  mutate(IDT = seq_len(nrow(.))) %>%
  mutate(Phylum = factor(Phylum, levels = top.p)) %>%
  mutate(IDP = as.numeric(Phylum)) %>% 
  mutate(IDP2 = case_when(
    Phylum == "Other: Domains" ~ 2, 
    .default = 1)) %>% 
  mutate(ID = Taxa) %>% 
  select(ID, IDP, IDP2, Phylum, IDT, Taxa)

otu.corr.nodes.1 <- merge(all.ids, otu.corr.nodes.1, sort = F) %>% select(ID, IDP, IDP2, Phylum, IDT, Taxa, everything())
otu.corr.nodes.2 <- merge(all.ids, otu.corr.nodes.2, sort = F) %>% select(ID, IDP, IDP2, Phylum, IDT, Taxa, everything())
otu.corr.nodes.3 <- merge(all.ids, otu.corr.nodes.3, sort = F) %>% select(ID, IDP, IDP2, Phylum, IDT, Taxa, everything())
otu.corr.nodes.4 <- merge(all.ids, otu.corr.nodes.4, sort = F) %>% select(ID, IDP, IDP2, Phylum, IDT, Taxa, everything())


## Getting nets ---------------------------------------------------------------


net.1 <- graph_from_data_frame(d=otu.corr.edges.1, vertices=otu.corr.nodes.1, directed = F)
net.2 <- graph_from_data_frame(d=otu.corr.edges.2, vertices=otu.corr.nodes.2, directed = F)
net.3 <- graph_from_data_frame(d=otu.corr.edges.3, vertices=otu.corr.nodes.3, directed = F)
net.4 <- graph_from_data_frame(d=otu.corr.edges.4, vertices=otu.corr.nodes.4, directed = F)


## Getting net measures -------------------------------------------------------


# Adding degree, bet and clos

otu.corr.nodes.1 <- 
  merge(otu.corr.nodes.1, 
        reduce(list(data.frame(degree = degree(net.1, mode="all")) %>% rownames_to_column("Taxa"), 
                    data.frame(betweenness = betweenness(net.1, directed=T, weights=NA, normalized = T)) %>% rownames_to_column("Taxa"), 
                    data.frame(closeness = closeness(net.1, mode="all", normalized = T)) %>% rownames_to_column("Taxa"),
                    data.frame(hub_klein = hub.score(net.1)$vector) %>% rownames_to_column("Taxa")), 
               full_join, by = "Taxa")) %>% 
  arrange(-hub_klein) %>% 
  mutate(tmp = 1:n()) %>% 
  mutate(sig = ifelse(tmp <= 5, "*", "")) %>% 
  mutate(sig2 = ifelse(tmp <= 5, tmp, "")) %>% 
  select(-tmp) %>% 
  select(ID, everything()) %>% 
  dplyr::rename("rel" = paste0(my.group.1, ".rel"))

otu.corr.nodes.2 <- 
  merge(otu.corr.nodes.2, 
        reduce(list(data.frame(degree = degree(net.2, mode="all")) %>% rownames_to_column("Taxa"), 
                    data.frame(betweenness = betweenness(net.2, directed=T, weights=NA, normalized = T)) %>% rownames_to_column("Taxa"), 
                    data.frame(closeness = closeness(net.2, mode="all", normalized = T)) %>% rownames_to_column("Taxa"),
                    data.frame(hub_klein = hub.score(net.2)$vector) %>% rownames_to_column("Taxa")), 
               full_join, by = "Taxa")) %>%   
  arrange(-hub_klein) %>% 
  mutate(tmp = 1:n()) %>% 
  mutate(sig = ifelse(tmp <= 5, "*", "")) %>% 
  mutate(sig2 = ifelse(tmp <= 5, tmp, "")) %>% 
  select(-tmp) %>% 
  select(ID, everything()) %>% 
  dplyr::rename("rel" = paste0(my.group.2, ".rel"))

otu.corr.nodes.3 <- 
  merge(otu.corr.nodes.3, 
        reduce(list(data.frame(degree = degree(net.3, mode="all")) %>% rownames_to_column("Taxa"), 
                    data.frame(betweenness = betweenness(net.3, directed=T, weights=NA, normalized = T)) %>% rownames_to_column("Taxa"), 
                    data.frame(closeness = closeness(net.3, mode="all", normalized = T)) %>% rownames_to_column("Taxa"),
                    data.frame(hub_klein = hub.score(net.3)$vector) %>% rownames_to_column("Taxa")), 
               full_join, by = "Taxa")) %>%   
  arrange(-hub_klein) %>% 
  mutate(tmp = 1:n()) %>% 
  mutate(sig = ifelse(tmp <= 5, "*", "")) %>% 
  mutate(sig2 = ifelse(tmp <= 5, tmp, "")) %>% 
  select(-tmp) %>% 
  select(ID, everything()) %>% 
  dplyr::rename("rel" = paste0(my.group.3, ".rel"))

otu.corr.nodes.4 <- 
  merge(otu.corr.nodes.4, 
        reduce(list(data.frame(degree = degree(net.4, mode="all")) %>% rownames_to_column("Taxa"), 
                    data.frame(betweenness = betweenness(net.4, directed=T, weights=NA, normalized = T)) %>% rownames_to_column("Taxa"), 
                    data.frame(closeness = closeness(net.4, mode="all", normalized = T)) %>% rownames_to_column("Taxa"),
                    data.frame(hub_klein = hub.score(net.4)$vector) %>% rownames_to_column("Taxa")), 
               full_join, by = "Taxa")) %>%   
  arrange(-hub_klein) %>% 
  mutate(tmp = 1:n()) %>% 
  mutate(sig = ifelse(tmp <= 5, "*", "")) %>% 
  mutate(sig2 = ifelse(tmp <= 5, tmp, "")) %>% 
  select(-tmp) %>% 
  select(ID, everything()) %>% 
  dplyr::rename("rel" = paste0(my.group.4, ".rel"))


## Getting net layout ----------------------------------------------------------


# Net 1
net.1 <- graph_from_data_frame(d=otu.corr.edges.1, vertices=otu.corr.nodes.1, directed = F)

V(net.1)$name <- seq(1, length(V(net.1)$name)) # Customized layout to avoid nodes overlapping. Convert node label from names to numerical IDs
e.1 <- get.edgelist(net.1) ; class(e.1) <- "numeric"
l.1 <- qgraph.layout.fruchtermanreingold(e.1, vcount=vcount(net.1), area=8*(vcount(net.1)^1.85), repulse.rad=(vcount(net.1)^2.6))
#marks.1 <- lapply(1:length(articulation.points(net.1)), function(x) which(V(net.1)$name == articulation.points(net.1)[[x]]))

# Net 2
net.2 <- graph_from_data_frame(d=otu.corr.edges.2, vertices=otu.corr.nodes.2, directed = F)

V(net.2)$name <- seq(1, length(V(net.2)$name)) # Customized layout to avoid nodes overlapping. Convert node label from names to numerical IDs
e.2 <- get.edgelist(net.2) ; class(e.2) <- "numeric"
l.2 <- qgraph.layout.fruchtermanreingold(e.2, vcount=vcount(net.2), area=8*(vcount(net.2)^1.85), repulse.rad=(vcount(net.2)^2.6))
#marks.2 <- lapply(1:length(articulation.points(net.2)), function(x) which(V(net.2)$name == articulation.points(net.2)[[x]]))

# Net 2
net.3 <- graph_from_data_frame(d=otu.corr.edges.3, vertices=otu.corr.nodes.3, directed = F)

V(net.3)$name <- seq(1, length(V(net.3)$name)) # Customized layout to avoid nodes overlapping. Convert node label from names to numerical IDs
e.3 <- get.edgelist(net.3) ; class(e.3) <- "numeric"
l.3 <- qgraph.layout.fruchtermanreingold(e.3, vcount=vcount(net.3), area=8*(vcount(net.3)^1.85), repulse.rad=(vcount(net.3)^2.6))
#marks.3 <- lapply(1:length(articulation.points(net.3)), function(x) which(V(net.3)$name == articulation.points(net.3)[[x]]))


# Net 2
net.4 <- graph_from_data_frame(d=otu.corr.edges.4, vertices=otu.corr.nodes.4, directed = F)

V(net.4)$name <- seq(1, length(V(net.4)$name)) # Customized layout to avoid nodes overlapping. Convert node label from names to numerical IDs
e.4 <- get.edgelist(net.4) ; class(e.4) <- "numeric"
l.4 <- qgraph.layout.fruchtermanreingold(e.4, vcount=vcount(net.4), area=8*(vcount(net.4)^1.85), repulse.rad=(vcount(net.4)^2.6))
#marks.4 <- lapply(1:length(articulation.points(net.4)), function(x) which(V(net.4)$name == articulation.points(net.4)[[x]]))


## Getting graphs --------------------------------------------------------------


# triangle vertex shape
mytriangle <- function(coords, v = NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.size <- 0.025
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- 2.5
  }
  
  symbols(
    x = coords[, 1], y = coords[, 2], bg = vertex.color,
    stars = cbind(vertex.size, vertex.size, vertex.size),
    add = TRUE, inches = FALSE
  )
}
# clips as a circle
add_shape("triangle",
          clip = shapes("circle")$clip,
          plot = mytriangle
)

# generic star vertex shape, with a parameter for number of rays
mystar <- function(coords, v = NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.size <- 0.025
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- 2.5
  }
  norays <- params("vertex", "norays")
  if (length(norays) != 1 && !is.null(v)) {
    norays <- norays[v]
  }
  
  mapply(coords[, 1], coords[, 2], vertex.color, vertex.size, norays,
         FUN = function(x, y, bg, size, nor) {
           symbols(
             x = x, y = y, bg = bg,
             stars = matrix(c(size, size / 2), nrow = 1, ncol = nor * 2),
             add = TRUE, inches = FALSE
           )
         }
  )
}

# no clipping, edges will be below the vertices anyway
add_shape("star",
          clip = shape_noclip,
          plot = mystar, parameters = list(vertex.norays = 5)
)

# cols

cols.cor <- c("#D8263266", "#75B7D166")
names(cols.cor) <- c("Negative", "Positive")

shapes.p <- c("circle", "square")

# Main plot function

png(filename = paste0(path.fg.dir, "/network.png"), width = 5000 * 3, height = 5000 * .75, units = "px", res = 1200, type = "cairo")

par(mfrow = c(1, 4), mai = c(0, 0, 0.5, 0), bg = 'white')

plot.igraph(net.1, 
            vertex.size = 8,
            #vertex.size = 0,
            vertex.label = V(net.1)$sig2,
            vertex.label.cex = .8,
            vertex.label.color = "black",
            vertex.frame.color = "#00000000",
            vertex.color = colors.tax[V(net.1)$Phylum] %>% str_replace(., "FF$", "FF"),
            vertex.shape = shapes.p[V(net.1)$IDP2],
            edge.color = cols.cor[E(net.1)$type],
            edge.width = 1,
            edge.arrow.mode = "-", 
            edge.arrow.size=0,
            #edge.curved=0.5,
            layout = l.1, 
            rescale = T,
            main = my.group.1, 
            margin = c(0, 0, 0, 0))

plot.igraph(net.2, 
            vertex.size = 8,
            #vertex.size = 0,
            vertex.label = V(net.2)$sig2,
            vertex.label.cex = .8,
            vertex.label.color = "black",
            vertex.frame.color = "#00000000",
            vertex.color = colors.tax[V(net.2)$Phylum] %>% str_replace(., "FF$", "FF"),
            vertex.shape = shapes.p[V(net.2)$IDP2],
            edge.color = cols.cor[E(net.2)$type],
            edge.width = 1,
            edge.arrow.mode = "-", 
            edge.arrow.size=0,
            #edge.curved=0.5,
            layout = l.2, 
            rescale = T,
            main = my.group.2, 
            margin = c(0, 0, 0, 0))


plot.igraph(net.3, 
            vertex.size = 8,
            #vertex.size = 0,
            vertex.label = V(net.3)$sig2,
            vertex.label.cex = .8,
            vertex.label.color = "black",
            vertex.frame.color = "#00000000",
            vertex.color = colors.tax[V(net.3)$Phylum] %>% str_replace(., "FF$", "FF"),
            vertex.shape = shapes.p[V(net.3)$IDP2],
            edge.color = cols.cor[E(net.3)$type],
            edge.width = 1,
            edge.arrow.mode = "-", 
            edge.arrow.size=0,
            #edge.curved=0.5,
            layout = l.3, 
            rescale = T,
            main = my.group.3, 
            margin = c(0, 0, 0, 0))

plot.igraph(net.4, 
            vertex.size = 8,
            #vertex.size = 0,
            vertex.label = V(net.4)$sig2,
            vertex.label.cex = .8,
            vertex.label.color = "black",
            vertex.frame.color = "#00000000",
            vertex.color = colors.tax[V(net.4)$Phylum] %>% str_replace(., "FF$", "FF"),
            vertex.shape = shapes.p[V(net.4)$IDP2],
            edge.color = cols.cor[E(net.4)$type],
            edge.width = 1,
            edge.arrow.mode = "-", 
            edge.arrow.size=0,
            #edge.curved=0.5,
            layout = l.4, 
            rescale = T,
            main = my.group.4, 
            margin = c(0, 0, 0, 0))


dev.off() 


## Getting legends -------------------------------------------------------------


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

# Legends

gg.leg.p.full <- 
  ggplot(top.p %>% data.frame(), aes(x = factor(., levels = unique(.)), y = 1:length(top.p))) +
  geom_point(aes(fill = factor(., levels = unique(.))), color = "black", shape = 22, size = 3) +
  scale_fill_manual(values = colors.tax) +  
  labs(fill = "Phylum/Domain") + 
  theme_bw() +
  my.theme.2 + 
  theme(legend.position = "right",
        axis.ticks.length.x = unit(0, "pt"),
        axis.ticks.length.y = unit(2.5, "pt"),
        axis.text.x = element_blank(),
        legend.justification = c(0, .5), 
        legend.box.margin = margin(0, 0, 0, 0),
        legend.title = element_markdown(size = 7 + 2, face = "bold"),
        legend.text  = element_markdown(size = 7),
        legend.key.size = unit(0.65, "lines"))

gg.leg.p <- ggpubr::get_legend(gg.leg.p.full)

gg.leg.line.full <- 
  ggplot(data.frame(y = factor(rep(c("Positive", "Negative"), 2), levels = c("Positive", "Negative")), x = c(1, 2, 2, 1)), aes(x = x, y = y, group = y, color = y)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = cols.cor, name = "Correlation") +  
  theme_bw() +
  my.theme.2 + 
  theme(legend.position = "right",
        axis.ticks.length.x = unit(0, "pt"),
        axis.ticks.length.y = unit(2.5, "pt"),
        axis.text.x = element_blank(),
        legend.justification = c(0, .5), 
        legend.box.margin = margin(0, 0, 0, 0),
        legend.title = element_markdown(size = 7 + 2, face = "bold"),
        legend.text  = element_markdown(size = 7),
        legend.key.width = unit(1.25, "lines"),
        legend.key.size = unit(0.65, "lines"))

gg.leg.line <- ggpubr::get_legend(gg.leg.line.full)

gg.leg.degree.full <- 
  ggplot(data.frame(y = factor(c("Bacteria", "Other"),
                               levels = c("Bacteria", "Other"))), aes(x = 1, y = y, starshape = y)) +
  geom_star(fill = "black") + 
  theme_bw() +
  my.theme.2 + 
  scale_starshape_manual(values = c(15, 13, 11, 1), name = "Domain") +
  scale_size_continuous(range = c(.5, 2), breaks=c(1, 2, 3), labels=c("", "", ""), name = "Degree") +
  theme(legend.position = "right",
        axis.ticks.length.x = unit(0, "pt"),
        axis.ticks.length.y = unit(2.5, "pt"),
        axis.text.x = element_blank(),
        legend.justification = c(0, .5), 
        legend.box.margin = margin(0, 0, 0, 0),
        legend.title = element_markdown(size = 7 + 2, face = "bold"),
        legend.text  = element_markdown(size = 7),
        legend.key.size = unit(0.65, "lines"))

gg.leg.degree <- ggpubr::get_legend(gg.leg.degree.full)

ggpubr::as_ggplot(gg.leg.p) + ggpubr::as_ggplot(gg.leg.line) + ggpubr::as_ggplot(gg.leg.degree) + plot_layout(ncol = 1, heights = c(5, 2, 3))

{
  png(filename = paste0(path.fg.dir, "/network_leg.png"), width = 5000 * .5, height = 5000 * 1, units = "px", res = 1200, type = "cairo")
  
  print(ggpubr::as_ggplot(gg.leg.p) + ggpubr::as_ggplot(gg.leg.line) + ggpubr::as_ggplot(gg.leg.degree) + plot_layout(ncol = 1, heights = c(5, 2, 3)))
  
  dev.off()
}


## Getting keystone ------------------------------------------------------------


tb.keystone <-
  bind_rows(
    otu.corr.nodes.1 %>% select(Phylum, Taxa, degree, betweenness, closeness, hub_klein, sig) %>% mutate(Group_tribe = levels(tb.metad$Group_tribe)[[1]]),
    otu.corr.nodes.2 %>% select(Phylum, Taxa, degree, betweenness, closeness, hub_klein, sig) %>% mutate(Group_tribe = levels(tb.metad$Group_tribe)[[2]]),
    otu.corr.nodes.3 %>% select(Phylum, Taxa, degree, betweenness, closeness, hub_klein, sig) %>% mutate(Group_tribe = levels(tb.metad$Group_tribe)[[3]]),
    otu.corr.nodes.4 %>% select(Phylum, Taxa, degree, betweenness, closeness, hub_klein, sig) %>% mutate(Group_tribe = levels(tb.metad$Group_tribe)[[4]])) %>% 
  mutate(Group_tribe = factor(Group_tribe, levels = levels(tb.metad$Group_tribe))) %>% 
  mutate(my.label = ifelse(sig == "*", as.character(Taxa), NA_character_)) %>% 
  mutate(my.alpha = ifelse(sig == "*", 1, 0.35)) %>% 
  mutate(
    Domain = case_when(
      Phylum == "Other: Domains" ~ "Other",
      .default = "Bacteria") %>% 
      factor(., levels = c("Bacteria", "Other"))) 

ggplot(tb.keystone %>% mutate(Group_tribe = str_replace(Group_tribe, " \\(", "<br>(")), aes(y = hub_klein, x = Group_tribe)) +
  geom_text_repel(
    aes(point.size = 1.5, label = my.label), 
    size = 1.5, point.padding = 0, min.segment.length = 0.1, max.time = 1, color = "black", 
    max.iter = 1e5, position = position_jitter(width = .15,seed = 124), box.padding = 0.25, max.overlaps = Inf) +
  geom_point(aes(fill = Phylum, alpha = my.alpha, shape = Domain), size = 1.5, color = "black", stroke = 0.25,
             position = position_jitter(width = .15, seed = 124)) + 
  scale_y_continuous(limits = c(0, max(tb.keystone$hub_klein)*1.1), expand = expansion(mult = c(0.05, 0.1))) +
  scale_shape_manual(values = c(21, 22), name = "Domain") +
  ylab('Kleinberg’s hub score<br>') + xlab('') + 
  scale_fill_manual(name = "", values = colors.tax) +
  scale_alpha_identity() +
  guides(fill = 
           guide_legend(order = 1, 
                        override.aes = list(shape = 21, 
                                            #fill = cols.p, 
                                            color = "black", 
                                            size = 3,
                                            linetype = 0,
                                            alpha = 1),
                        ncol = 1)) +
  my.theme.2 +
  theme(legend.position = "none", 
        legend.box.background = element_rect(fill = "white", colour = "black", linewidth = .75),
        legend.justification = c(0, .5), 
        legend.box.margin = margin(0, 0, 0, 0),
        legend.text  = element_markdown(size = 7),
        legend.key.size = unit(0.65, "lines"), 
        panel.grid.major = element_line(color = "gray95", linewidth = 0.5, linetype = 1), 
        axis.text.x = element_markdown(size = 7, colour = 'black', face = "bold"),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), 'cm')) -> a

a

ggsave(filename = paste0(path.fg.dir, "/network_key.png"),
       plot = a,
       dpi = 1200,
       width = 5000 * 1.75,
       height = 5000 * .65,
       units = "px")


# Net measures -----------------------------------------------------------------


net.measure.table <- merge(tb.keystone, tb.metad %>% select(Group, Group_tribe, Ethnicity) %>% distinct(), by = "Group_tribe", sort = F)

net.measure.table.longer <- 
  net.measure.table %>% 
  pivot_longer(cols = degree:closeness, names_to = "var", values_to = "value") %>% 
  data.frame(check.names = F) %>% 
  mutate(var = str_to_title(var)) %>% 
  mutate(var = factor(var, levels = unique(var))); head(net.measure.table.longer)

net.measure.table.summary <- 
  fun.get.summary(tb = net.measure.table.longer, 
                  gp_comp = "Group_tribe",
                  gp_facet = "var", 
                  value_var = "value"); head(net.measure.table.summary)

net.measure.kruskal <- 
  fun.get.kruskal(tb = net.measure.table.longer, 
                  gp_comp = "Group", 
                  gp_facet = "var", 
                  value_var = "value"); head(net.measure.kruskal)

net.measure.posthoc <- 
  fun.get.wilcox(tb = net.measure.table.longer, 
                 gp_comp = "Group", 
                 gp_facet = "var", 
                 value_var = "value",
                 tb.stat = net.measure.kruskal,
                 p_adjust_method = "fdr"); head(net.measure.posthoc)


net.measure.gg <- 
  fun.get.boxp.compm.group(tb = net.measure.table.longer, 
                           tb.compm = net.measure.posthoc, 
                           tb.kruskal = net.measure.kruskal,
                           gp_facet = "var", 
                           gp_comp = "Group",
                           gp_fill = "Group_tribe",
                           value_var = "value",
                           only.sig = T,
                           alpha = 0.1, 
                           label.type = "star", 
                           color.set = colors.gt) + 
  theme(plot.title = element_markdown(size = 12, face = 'bold', colour = 'black'),
        axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); net.measure.gg




{
  png(filename = paste0(path.fg.dir, "/network_measures.png"), width = 5000 * 1.25, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(net.measure.gg)
  
  dev.off()
}


## Parameters table ------------------------------------------------------------


nets <- c("net.1", "net.2", "net.3", "net.4")

net.name <- c(levels(tb.metad$Group_tribe)[[1]], levels(tb.metad$Group_tribe)[[2]], 
              levels(tb.metad$Group_tribe)[[3]], levels(tb.metad$Group_tribe)[[4]])

nodes <- c("otu.corr.nodes.1", "otu.corr.nodes.2", "otu.corr.nodes.3", "otu.corr.nodes.4")

net.attr.table <- data.frame("Attributes" = c("n. of nodes", 
                                              "n. of edges", 
                                              "positive edges",
                                              "negative edges",
                                              "n. of clusters",
                                              "size of clusters",
                                              "edge density",
                                              "avg. degree",
                                              "max. degree",
                                              "avg. closeness",
                                              "avg. betweenness",
                                              "max. betweenness",
                                              "keystone taxa",
                                              "modularity coef.",
                                              "articulation points",
                                              "clustering coefficient",
                                              "diameter"))


for (i in seq_along(nets)) {
  
  n <- net.name[i]
  
  net <- get(nets[i])
  
  node <- get(nodes[i])
  
  # Getting IDG back to name
  V(net)$name <- paste0(V(net)$IDT, ") ", V(net)$Taxa)
  
  # n. of vertices
  attr01 <- vcount(net)
  
  # n. of edges
  attr02 <- ecount(net)
  
  # n. of positive edges
  attr03 <- paste0(unname(table(E(net)$type)[2]), " (", round((unname(table(E(net)$type)[2])/ecount(net))*100, 2), "%)")
  
  # n. of negative edges
  attr04 <- paste0(unname(table(E(net)$type)[1]), " (", round((unname(table(E(net)$type)[1])/ecount(net))*100, 2), "%)")
  
  # n. of clusters
  # clusters(net)$membership                                  # Membership of vertices
  attr05 <- components(net)$no                                   # Number of clusters
  attr06 <- paste(components(net)$csize, collapse = ", ")        # Sizes of clusters
  
  # Hub detection
  attr07 <- round(edge_density(net, loops=F), 3) # The proportion of present edges from all possible edges in the network
  
  attr08 <- paste0(round(mean(degree(net, mode = "all")), 3),
                   " (±", round(sd(degree(net, mode = "all")), 3), ")") # Average degrees of nodes
  
  attr09 <- max(degree(net, mode="all")) # Node/s with the most degrees
  
  attr10 <- paste0(round(mean(closeness(net, mode = "all", weights = NA, normalized = T)), 3),
                   " (±", round(sd(closeness(net, mode = "all", weights = NA, normalized = T)), 3), ")") # Average closeness of nodes
  
  attr11 <- paste0(round(mean(betweenness(net, directed=T, weights=NA, normalized = T)), 3),
                   " (±", round(sd(betweenness(net, directed=T, weights=NA, normalized = T)), 3), ")") # Average betweenness of nodes
  
  attr12 <- round(max(betweenness(net, directed=T, weights=NA, normalized = T)), 3) # Node/s with the most degrees
  
  # Sort the species based on hubbiness score
  attr13 <- node %>% 
    mutate(hub_sig = ifelse(sig == "*", paste0(Taxa, "(", round(hub_klein, 2),")"), NA_character_)) %>% 
    filter(sig == "*") %>% pull(hub_sig) %>% paste(collapse = ", ")
  
  # Modularity
  attr14 <- round(modularity(net, membership(components(net))), 4)
  
  # Articulation.points
  attr15 <- length(articulation_points(net))
  
  # Clustering Coeficient
  attr16 <- round(transitivity(net, type="global"), 3)
  
  # Diameter
  attr17 <- diameter(net)
  
  attr.col <- t(rbind(lapply(ls(pattern = "^attr[0-9]"), get)))
  
  net.attr.table <- cbind(net.attr.table, attr.col)
  names(net.attr.table)[i+1] <- n 
  
}

net.attr.table


## Robustness ------------------------------------------------------------------


rob.net <- 
  
  rbind(
    
    data.frame(node_frac = 0, Betweenness = 0, Degree = 0, Cascading = 0, Random = 0, Group = levels(tb.metad$Group_tribe)[[1]]),
    swan_combinatory(net.1,10) %>% data.frame() %>% dplyr::rename(node_frac = 1, Betweenness = 2, Degree = 3, Cascading = 4, Random = 5) %>% 
      mutate(Group = levels(tb.metad$Group_tribe)[[1]]),
    
    data.frame(node_frac = 0, Betweenness = 0, Degree = 0, Cascading = 0, Random = 0, Group = levels(tb.metad$Group_tribe)[[2]]),
    swan_combinatory(net.2,10) %>% data.frame() %>% dplyr::rename(node_frac = 1, Betweenness = 2, Degree = 3, Cascading = 4, Random = 5) %>% 
      mutate(Group = levels(tb.metad$Group_tribe)[[2]]),
    
    data.frame(node_frac = 0, Betweenness = 0, Degree = 0, Cascading = 0, Random = 0, Group = levels(tb.metad$Group_tribe)[[3]]),
    swan_combinatory(net.3,10) %>% data.frame() %>% dplyr::rename(node_frac = 1, Betweenness = 2, Degree = 3, Cascading = 4, Random = 5) %>% 
      mutate(Group = levels(tb.metad$Group_tribe)[[3]]),
    
    data.frame(node_frac = 0, Betweenness = 0, Degree = 0, Cascading = 0, Random = 0, Group = levels(tb.metad$Group_tribe)[[4]]),
    swan_combinatory(net.4,10) %>% data.frame() %>% dplyr::rename(node_frac = 1, Betweenness = 2, Degree = 3, Cascading = 4, Random = 5) %>% 
      mutate(Group = levels(tb.metad$Group_tribe)[[4]])) %>% 
  
  pivot_longer(cols = -c(Group, node_frac), names_to = "attack", values_to = "loss") %>% 
  
  mutate(attack = factor(attack, levels = c("Degree", "Betweenness", "Cascading", "Random")))

ggplot(rob.net %>% filter(attack == "Degree"), aes(x = node_frac, y = loss)) + 
  #facet_wrap(.~attack, scales = "fixed", nrow = 1) +
  #geom_point(fill = NA, aes(color = Group), size = 1, shape = 16) + 
  geom_line(aes(color = Group)) + 
  geom_vline(xintercept = 0.25, linewidth = 0.25, linetype = "dotted") +
  scale_color_manual(values = colors.gt) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.025), add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.025), add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
  #scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)), breaks = c(0, .2, .4, .6, .8, 1)) +
  #scale_x_continuous(expand = expansion(mult = c(0.05, 0.05)), breaks = c(0, .2, .4, .6, .8, 1)) +
  ylab('Connectivity loss (%)<br>') +
  xlab('<br>Removed nodes (%)') +
  my.theme.2 + 
  theme(legend.position = "none",
        panel.spacing = unit(1, "cm")) -> net.rob.gg

net.rob.gg

{
  png(filename = paste0(path.fg.dir, "/network_rob.png"), width = 5000 * .6, height = 5000 * .7, units = "px", res = 1200, type = "cairo")
  
  print(net.rob.gg)
  
  dev.off()
}


{
  png(filename = paste0(path.fg.dir, "/network_measures-rob.png"), width = 5000 * 2, height = 5000 * .85, units = "px", res = 1200, type = "cairo")
  
  print(net.measure.gg + net.rob.gg + plot_layout(widths = c(75, 25)))
  
  dev.off()
}

## ZiPi plot -------------------------------------------------------------------


get.membership <- function(net) {
  
  new.net <- net
  
  set.seed("123")
  
  cluster.net <- cluster_louvain(new.net)
  
  V(new.net)$community <- cluster.net$membership
  
  rain <- 
    colorRampPalette(
      paletteer::paletteer_d("awtools::bpalette")[c(1:14, 16)],
      alpha = T)(max(V(new.net)$community)) %>% str_replace_all(., "FF$", "80")
  
  
  V(new.net)$color <- rain[V(new.net)$community]
  
  E(new.net)$color <- apply(as.data.frame(get.edgelist(new.net)), 1, 
                            function(x) ifelse(V(new.net)$community[x[1]] == V(new.net)$community[x[2]], 
                                               rain[V(new.net)$community[x[1]]], '#00000010'))
  
  
  E(new.net)$lty <- apply(as.data.frame(get.edgelist(new.net)), 1, 
                          function(x) ifelse(V(new.net)$community[x[1]] == V(new.net)$community[x[2]], 
                                             1, 2))
  
  return(list(new.net, cluster.net, rain))
  
}

net.1.n <- get.membership(net.1)
net.2.n <- get.membership(net.2)
net.3.n <- get.membership(net.3)
net.4.n <- get.membership(net.4)

png(filename = paste0(path.fg.dir, "/network_membership.png"), width = 5000 * 3, height = 5000 * .75, units = "px", res = 1200, type = "cairo")

par(mfrow = c(1, 4), mai = c(0, 0, 0.5, 0), bg = 'white')

plot(net.1.n[[2]], net.1.n[[1]],
     col = V(net.1.n[[1]])$color,
     vertex.size = 6,
     #vertex.size = 0,
     vertex.label = "",
     vertex.label.cex = 1 + log2(V(net.1.n[[1]])$degree)/100,
     vertex.label.color = "black",
     vertex.frame.color = "black",
     vertex.shape = shapes.p[V(net.1.n[[1]])$IDP2],
     vertex.color = colors.tax[V(net.1.n[[1]])$IDP],
     edge.color=E(net.1.n[[1]])$color,
     edge.width = 1,
     edge.arrow.mode = "-",
     edge.arrow.size=0,
     #edge.curved=0.5,
     layout = l.1,
     rescale = T,
     main = levels(tb.metad$Group_tribe)[[1]],
     mark.border=str_replace(net.1.n[[3]], "80$", "00"),
     mark.col=str_replace(net.1.n[[3]], "80$", "20"),
     margin = c(0, 0, 0, 0))

plot(net.2.n[[2]], net.2.n[[1]],
     col = V(net.2.n[[1]])$color,
     vertex.size = 6,
     #vertex.size = 0,
     vertex.label = "",
     vertex.label.cex = 1 + log2(V(net.2.n[[1]])$degree)/100,
     vertex.label.color = "black",
     vertex.frame.color = "black",
     vertex.shape = shapes.p[V(net.2.n[[1]])$IDP2],
     vertex.color = colors.tax[V(net.2.n[[1]])$IDP],
     edge.color=E(net.2.n[[1]])$color,
     edge.width = 1,
     edge.arrow.mode = "-",
     edge.arrow.size=0,
     #edge.curved=0.5,
     layout = l.2,
     rescale = T,
     main = levels(tb.metad$Group_tribe)[[2]],
     mark.border=str_replace(net.2.n[[3]], "80$", "00"),
     mark.col=str_replace(net.2.n[[3]], "80$", "20"),
     margin = c(0, 0, 0, 0))

plot(net.3.n[[2]], net.3.n[[1]],
     col = V(net.3.n[[1]])$color,
     vertex.size = 6,
     #vertex.size = 0,
     vertex.label = "",
     vertex.label.cex = 1 + log2(V(net.3.n[[1]])$degree)/100,
     vertex.label.color = "black",
     vertex.frame.color = "black",
     vertex.shape = shapes.p[V(net.3.n[[1]])$IDP2],
     vertex.color = colors.tax[V(net.3.n[[1]])$IDP],
     edge.color=E(net.3.n[[1]])$color,
     edge.width = 1,
     edge.arrow.mode = "-",
     edge.arrow.size=0,
     #edge.curved=0.5,
     layout = l.3,
     rescale = T,
     main = levels(tb.metad$Group_tribe)[[3]],
     mark.border=str_replace(net.3.n[[3]], "80$", "00"),
     mark.col=str_replace(net.3.n[[3]], "80$", "20"),
     margin = c(0, 0, 0, 0))

plot(net.4.n[[2]], net.4.n[[1]],
     col = V(net.4.n[[1]])$color,
     vertex.size = 6,
     #vertex.size = 0,
     vertex.label = "",
     vertex.label.cex = 1 + log2(V(net.4.n[[1]])$degree)/100,
     vertex.label.color = "black",
     vertex.frame.color = "black",
     vertex.shape = shapes.p[V(net.4.n[[1]])$IDP2],
     vertex.color = colors.tax[V(net.4.n[[1]])$IDP],
     edge.color=E(net.4.n[[1]])$color,
     edge.width = 1,
     edge.arrow.mode = "-",
     edge.arrow.size=0,
     #edge.curved=0.5,
     layout = l.4,
     rescale = T,
     main = levels(tb.metad$Group_tribe)[[4]],
     mark.border=str_replace(net.4.n[[3]], "80$", "00"),
     mark.col=str_replace(net.4.n[[3]], "80$", "20"),
     margin = c(0, 0, 0, 0))

# Close the graphics device

dev.off()

#Module hubs, these nodes have a high degree of internal connectivity within their communities, but few connections with other communities. They are the core nodes within the communities, maintaining the stability and consistency of the communities. These nodes are characterized by Zi > 2.5 and Pi < 0.62.
#Connectors, these nodes have a high degree of internal connectivity within their communities, as well as some external connections. They are important nodes within the communities, as well as bridge nodes between communities, facilitating communication and cooperation among communities. These nodes are characterized by Zi < 2.5 and Pi > 0.62.
#Network hubs, these nodes have a high degree of internal connectivity within their communities, as well as many external connections. They are key nodes in the network, connecting different communities, forming the backbone structure of the network, and having a significant impact on the network’s integrity and efficiency. These nodes are characterized by Zi > 2.5 and Pi > 0.62.
#Peripherals, these nodes have a low degree of internal connectivity within their communities, and almost no external connections. They are marginal nodes within the communities, contributing and influencing little to the communities.

#R1, Ultra-peripheral nodes, these nodes have a high degree of internal connectivity within their communities, but very few connections with other communities. They are isolated nodes within the communities, having almost no contact with other nodes. These nodes are characterized by Zi > 2.5 and Pi < 0.05.
#R2, Peripheral nodes, these nodes have a high degree of internal connectivity within their communities, but few connections with other communities. They are marginal nodes within the communities, contributing and influencing little to the communities. These nodes are characterized by Zi > 2.5 and 0.05 <= Pi < 0.62.
#R3, Non-hub connectors, these nodes have a high degree of internal connectivity within their communities, as well as some external connections. They are connecting nodes within the communities, but not bridge nodes between communities, having some role in communication and cooperation among communities. These nodes are characterized by Zi > 2.5 and Pi > 0.62.
#R4, Non-hub kinless nodes, these nodes have a low degree of internal connectivity within their communities, and almost no external connections. They are kinless nodes within the communities, having no contact with other nodes, nor a sense of belonging to the communities. These nodes are characterized by -2.5 <= Zi <= 2.5 and Pi < 0.05.
#R5, Provincial hubs, these nodes have a low degree of internal connectivity within their communities, but few connections with other communities. They are central nodes within the communities, having a significant impact on the stability and consistency of the communities. These nodes are characterized by -2.5 <= Zi <= 2.5 and 0.05 <= Pi < 0.62.
#R6, Connector hubs, these nodes have a low degree of internal connectivity within their communities, as well as many external connections. They are bridge nodes between communities, connecting different communities, having a significant role in communication and cooperation among communities. These nodes are characterized by -2.5 <= Zi <= 2.5 and Pi > 0.62.
#R7, Kinless hubs, these nodes are the key nodes in the network, connecting different communities and forming the backbone structure of the network, has an important impact on the integrity and efficiency of the network. These nodes are characterized by Zi < -2.5 and Pi > 0.62.

get.zipi <- function(net.w.memb, net.name) {
  
  my.net <- net.w.memb[[1]]
  memb.net <- net.w.memb[[2]]
  
  zp.seqdeg <- degree(my.net); zp.seqdeg
  zp.n.nodes <- length(zp.seqdeg); zp.n.nodes
  
  zp.Z <- zp.seqdeg
  zp.Z[] <- 0
  zp.P <- zp.Z
  
  zp.memb <- membership(memb.net)
  zp.seq <- seq(1:zp.n.nodes)
  
  for (i in 1:zp.n.nodes) {
    
    zp.L <- zp.memb==zp.memb[i]         
    zp.neigh <- neighbors(my.net, i)               
    zp.K.i <- sum(zp.L[zp.neigh])
    
    zp.sum <- 0
    zp.sum.sq <- 0	
    zp.sum.P <- 0
    zp.M.iv <- zp.seq[zp.L]
    
    for (j in 1:sum(zp.L)) {
      
      zp.neigh.j <- neighbors(my.net,zp.M.iv[j])
      zp.K.j <- sum(zp.L[zp.neigh.j])
      
      zp.sum <- zp.sum + zp.K.j
      zp.sum.sq <- zp.sum.sq + zp.K.j^2
      
    }
    
    zp.Z[i] <- (zp.K.i - zp.sum/sum(zp.L))/sqrt(zp.sum.sq/sum(zp.L)-(zp.sum/sum(zp.L))^2)
    
    if (zp.K.i - zp.sum/sum(zp.L) == 0) { zp.Z[i] <- 0 }
    
    for (k in 1:max(zp.memb)) {
      
      zp.L.p <- zp.memb == k
      zp.K.i.p <- sum(zp.L.p[zp.neigh])
      zp.sum.P <- zp.sum.P + (zp.K.i.p/zp.seqdeg[i])^2
      
    }
    
    zp.P[i] <- 1 - zp.sum.P
    
  }
  
  return(data.frame(name = V(net.w.memb[[1]])$name, 
                    Taxa = V(net.w.memb[[1]])$Taxa, 
                    IDP = V(net.w.memb[[1]])$IDP, 
                    IDP2 = V(net.w.memb[[1]])$IDP2, 
                    Phylum = V(net.w.memb[[1]])$Phylum, 
                    IDT = V(net.w.memb[[1]])$IDT, 
                    degree = unname(zp.seqdeg), 
                    module = unname(zp.memb), 
                    Pi = unname(zp.P), 
                    Zi = unname(zp.Z)) %>% 
           mutate(role = case_when(
             Zi > 2.5 & Pi < 0.62 ~ 'Module hubs',
             Zi < 2.5 & Pi > 0.62 ~ 'Connectors',
             Zi > 2.5 & Pi > 0.62 ~ 'Network hubs',
             .default = 'Peripherals')))
  
}

net.zp.1 <- get.zipi(net.1.n, levels(tb.metad$Group_tribe)[[1]]) %>% mutate(Group = levels(tb.metad$Group_tribe)[[1]]); table(net.zp.1$role)
net.zp.2 <- get.zipi(net.2.n, levels(tb.metad$Group_tribe)[[2]]) %>% mutate(Group = levels(tb.metad$Group_tribe)[[2]]); table(net.zp.2$role)
net.zp.3 <- get.zipi(net.3.n, levels(tb.metad$Group_tribe)[[3]]) %>% mutate(Group = levels(tb.metad$Group_tribe)[[3]]); table(net.zp.3$role)
net.zp.4 <- get.zipi(net.4.n, levels(tb.metad$Group_tribe)[[4]]) %>% mutate(Group = levels(tb.metad$Group_tribe)[[4]]); table(net.zp.4$role)

bind_rows(net.zp.1, net.zp.2, net.zp.3, net.zp.4) %>% 
  mutate(my.alpha = ifelse(role != "Peripherals", .8, .2)) %>% 
  
  ggplot(., aes(y = Zi, x = Pi)) +
  geom_point(aes(fill = Group, shape = as.factor(IDP2), alpha = my.alpha), color = "white", shape = 21, size = 2.25) +
  #facet_wrap( ~ Group, scales = "fixed", nrow = 2, ncol = 2) +
  scale_y_continuous(limits = c(-4, 4)) +
  scale_x_continuous(limits = c(0, 1)) +
  annotate("richtext", x = Inf, y = -Inf, size = 3, label = paste0("Connectors"), color = "black", fill = NA, label.color = NA, hjust = 1, vjust = 0) +
  annotate("richtext", x = Inf, y = Inf, size = 3, label = paste0("Network hubs"), color = "black", fill = NA, label.color = NA, hjust = 1, vjust = 1) +
  annotate("richtext", x = -Inf, y = Inf, size = 3, label = paste0("Module hubs"), color = "black", fill = NA, label.color = NA, hjust = 0, vjust = 1) +
  annotate("richtext", x = -Inf, y = -Inf, size = 3, label = paste0("Peripherals"), color = "black", fill = NA, label.color = NA, hjust = 0, vjust = 0) +
  geom_hline(yintercept = 2.5, linewidth = 0.25, linetype = "dotted") +
  geom_vline(xintercept = 0.62, linewidth = 0.25, linetype = "dotted") +
  scale_shape_manual(values = c(21, 22), name = "Domain") +
  scale_alpha_identity() +
  ylab('Within-module connectivity (Z<sub>i</sub>)<br>') + xlab("<br>Among-module connectivity (P<sub>i</sub>)") + 
  scale_fill_manual(name = "", values = colors.gt) +
  my.theme.2 +
  theme(legend.position = "none") -> gg.zipi; gg.zipi

{
  png(filename = paste0(path.fg.dir, "/network_zipi.png"), width = 5000 * .9, height = 5000 * .9, units = "px", res = 1200, type = "cairo")
  
  print(gg.zipi)
  
  dev.off()
}

ls.tables <- 
  
  list(
    
    "Net (Summary)" = 
      net.attr.table %>% 
      mutate(Attributes = str_to_title(Attributes) %>% str_replace(., "Of", "of")) %>% 
      mutate(across(everything(), ~as.character(.) %>% str_replace("NA", NA_character_))) %>% 
      data.frame(check.names = F),
    
    "Net (Measures)" = 
      net.measure.table %>% 
      select(Net = Group, Phylum, Taxa, degree:hub_klein, keystone = sig) %>%
      mutate(across(where(is.factor), ~as.character(.))),
    
    "Net Measures (Kruskal)" = 
      net.measure.kruskal %>%
      select(-c(p.full)) %>% 
      dplyr::rename(Measure = var) %>% 
      mutate(across(where(is.factor), ~as.character(.))) %>% 
      data.frame(check.names = F),
    
    "Net Measures (Summary)" =
      net.measure.posthoc %>% 
      mutate(across(where(is.factor), ~as.character(.))),
    
    "Net (Robustness)" = 
      rob.net %>% 
      select(Group, everything()) %>% 
      pivot_wider(., names_from = "attack", values_from = "loss") %>% 
      arrange(Group, node_frac) %>% 
      data.frame(check.names = F),
    
    "Net (ZiPi)" = 
      bind_rows(net.zp.1, net.zp.2, net.zp.3, net.zp.4) %>% 
      select(-c(name, IDP, IDP2, IDT)) %>% 
      data.frame(check.names = F)
    
  )

openxlsx::write.xlsx(x = ls.tables, file = paste0(path.tb.dir, "/network.xlsx"), rowNames = F)
