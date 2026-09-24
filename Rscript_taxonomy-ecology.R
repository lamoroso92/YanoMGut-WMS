
# Taxonomy/Ecology analysis ----------------------------------------------------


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
library("Maaslin2")
library("tidyverse")

getwd()
setwd("~/YanomamiMicrobiome2/")
getwd()

list.dirs()

path.wk.dir <- file.path(getwd(), "task260722_taxonomy-ecology/")
path.dt.dir <- file.path(getwd(), "tables")

path.fg.dir <- file.path(path.wk.dir, "figures")
path.tb.dir <- file.path(path.wk.dir, "tables")

for (i in c(path.fg.dir, path.tb.dir)) {
  
  if (!dir.exists(i)) { dir.create(i, recursive = T) }
  
}; rm(i)

load(paste0(path.wk.dir, "taxonomy-ecology_260807.RData"))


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


## Data loading ----------------------------------------------------------------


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

# Annotation + Counts

ls.master <- list()

for (i in unique(tb.metad$Group)) {
  
  tmp.1 <-
    openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_counts.xlsx"), sheet = 1) %>%
    select(contig_id, any_of(tb.metad %>% filter(Group == i) %>% pull(sample_id)))
  
  tmp.2 <- 
    openxlsx::read.xlsx(xlsxFile = str_glue("{path.dt.dir}/{i}/{i}_taxonomy.xlsx"), sheet = 1)
  
  ls.master[[i]] <-
    merge(tmp.2, tmp.1, all.y = T, by = c("contig_id")) %>%
    group_by(across(tax_id:Species)) %>%
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE))) %>% 
    data.frame(check.names = F) %>%  
    mutate(across(any_of(tb.metad$sample_id), ~replace_na(., 0)))
  
}; rm(i, tmp.1, tmp.2)


# PS prep -----------------------------------------------------------------


for (i in seq_along(names(ls.master))) {
  
  if (i == 1) {
    
    tb.taxa.counts <- ls.master[[i]]
    
  } else {
    
    tb.taxa.counts <- 
      base::merge(
        tb.taxa.counts, 
        ls.master[[i]], 
        by = c("tax_id", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
        all = T, 
        sort = F)
    
  }
  
}; rm(i)

tb.taxa.counts %>%
  select(tax_id, any_of(tb.metad$sample_id)) %>%
  group_by(tax_id) %>%
  summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate("prev" = rowSums(.[tb.metad %>% pull(sample_id) %>% sort()] >= 1)) %>%
  filter(prev >= (tb.metad %>% pull(sample_id) %>% length())*.1) %>%
  select(-prev) %>%
  pull(tax_id) -> tmp.filt.id

tb.taxa.counts <- 
  tb.taxa.counts %>% 
  filter(tax_id %in% tmp.filt.id) %>% 
  mutate(across(where(is.numeric), ~replace_na(., 0)))

tmp.taxa.counts <- tb.taxa.counts

tmp.tb.metad <- tb.metad %>% rename(ID = sample_id)

tmp.tb.count <- tmp.taxa.counts %>% select(ID = tax_id, tmp.tb.metad$ID)

tmp.tb.taxon <- tmp.taxa.counts %>% select(ID = tax_id, Kingdom:Species)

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
ps.table <- subset_taxa(ps.table, Kingdom != "d: Unassigned")
ps.table <- subset_taxa(ps.table, Phylum != "p: Chordata")
ps.table <- subset_taxa(ps.table, Phylum != "p: Streptophyta")

sample_data(ps.table)

ps.table.tss <- phyloseq_standardize_otu_abundance(physeq = ps.table, method = 'total')

rm(list = ls(pattern = "^tmp."))


# Graph setup -------------------------------------------------------------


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

gg.leg.shape.gt <- ggpubr::as_ggplot(ggpubr::get_legend(gg.leg.shape.gt))

gg.leg.all <- 
  gg.leg.gt + 
  gg.leg.et + 
  gg.leg.sx + 
  gg.leg.ag + 
  gg.leg.ft + 
  gg.leg.tax1 + 
  gg.leg.tax2 + 
  gg.leg.shape.gt + 
  plot_layout(ncol = 1, heights = c(lapply(list(colors.gt, 
                                                colors.et, 
                                                colors.sx, 
                                                colors.ag, 
                                                colors.ft, 
                                                colors.tax1, 
                                                colors.tax2,
                                                shapes.gt), length)))

gg.leg.all

{
  png(filename = paste0(path.fg.dir, "/legends.png"), width = 5000 * .65, height = 5000 * 1.75, units = "px", res = 1200, type = "cairo")
  
  print(gg.leg.all)
  
  dev.off()
}


# Analysis ---------------------------------------------------------------------


## Taxa profile ----------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/profiles"))) { dir.create(str_glue("{path.fg.dir}/profiles"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/profiles"))) { dir.create(str_glue("{path.tb.dir}/profiles"), recursive = T) }


ls.glom.ps <- list(
  
  "Kingdom" = tax_glom(ps.table, taxrank="Kingdom"),
  "Phylum" = tax_glom(ps.table, taxrank="Phylum"),
  "Class" = tax_glom(ps.table, taxrank="Class"),
  "Order" = tax_glom(ps.table, taxrank="Order"),
  "Family" = tax_glom(ps.table, taxrank="Family"),
  "Genus" = tax_glom(ps.table, taxrank="Genus"),
  "Species" = tax_glom(ps.table, taxrank="Species")
  
)

ls.glom.tb <- list(
  
  "Kingdom" = merge(tax_table(ls.glom.ps[["Kingdom"]]), otu_table(ls.glom.ps[["Kingdom"]]), by = "row.names", all = T)[-1],
  "Phylum" = merge(tax_table(ls.glom.ps[["Phylum"]]), otu_table(ls.glom.ps[["Phylum"]]), by = "row.names", all = T)[-1],
  "Class" = merge(tax_table(ls.glom.ps[["Class"]]), otu_table(ls.glom.ps[["Class"]]), by = "row.names", all = T)[-1],
  "Order" = merge(tax_table(ls.glom.ps[["Order"]]), otu_table(ls.glom.ps[["Order"]]), by = "row.names", all = T)[-1],
  "Family" = merge(tax_table(ls.glom.ps[["Family"]]), otu_table(ls.glom.ps[["Family"]]), by = "row.names", all = T)[-1],
  "Genus" = merge(tax_table(ls.glom.ps[["Genus"]]), otu_table(ls.glom.ps[["Genus"]]), by = "row.names", all = T)[-1],
  "Species" = merge(tax_table(ls.glom.ps[["Species"]]), otu_table(ls.glom.ps[["Species"]]), by = "row.names", all = T)[-1]
  
)

fun.get.filt.tax.glom <- function(my.glom.ps, min.prev = 0.1, min.max.abs = 0) {
  
  tmp.ps <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(my.glom.ps, minabund = min.max.abs, relabund = T), prev.trh = min.prev)
  
  return(merge(tax_table(tmp.ps), otu_table(tmp.ps), by = "row.names", all = T)[-1])
  
}

ls.glom.tb.filt <- list(
  
  "Phylum" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001) %>% 
    select(1:2, 8:ncol(.)) %>% group_by(across(c(1:2))) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    data.frame(check.names = F),
  
  "Class" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001) %>% 
    select(1:3, 8:ncol(.)) %>% group_by(across(c(1:3))) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    data.frame(check.names = F),
  
  "Order" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001) %>% 
    select(1:4, 8:ncol(.)) %>% group_by(across(c(1:4))) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    data.frame(check.names = F),
  
  "Family" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001) %>% 
    select(1:5, 8:ncol(.)) %>% group_by(across(c(1:5))) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>% 
    data.frame(check.names = F),
  
  "Genus" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001) %>% 
    select(1:6, 8:ncol(.)),
  
  "Species" = fun.get.filt.tax.glom(my.glom.ps = subset_taxa(ls.glom.ps[["Species"]]), min.prev = 0.1, min.max.abs = 0.0001) %>% 
    select(1:7, 8:ncol(.))
  
)

fun.get.filt.tax.glom.ps <- function(my.glom.ps, min.prev = 0.1, min.max.abs = 0) {
  
  tmp.ps <- phyloseq_filter_prevalence(phyloseq_filter_sample_wise_abund_trim(my.glom.ps, minabund = min.max.abs, relabund = T), prev.trh = min.prev)
  
  return(tmp.ps)
  
}

ls.glom.ps.filt <- list(
  
  "Phylum" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001), !str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>% tax_glom(., "Phylum"),
  "Class" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001), !str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>% tax_glom(., "Class"),
  "Order" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001), !str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>% tax_glom(., "Order"),
  "Family" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001), !str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>% tax_glom(., "Family"),
  "Genus" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Genus"]]), min.prev = 0.1, min.max.abs = 0.001), !str_detect(Phylum, "p: Unassigned| Un.\\)$")),
  "Species" = subset_taxa(fun.get.filt.tax.glom.ps(my.glom.ps = subset_taxa(ls.glom.ps[["Species"]]), min.prev = 0.1, min.max.abs = 0.0001), !str_detect(Phylum, "p: Unassigned| Un.\\)$"))
  
)

ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

top.phylum <- c("Bacillota", "Bacteroidota", "Actinomycetota", "Pseudomonadota", "Verrucomicrobiota")


### CompM: Kingdom -------------------------------------------------------------


tb.glom.k.longer <- 
  ls.glom.tb[["Kingdom"]] %>% 
  select(Kingdom, any_of(tb.metad$sample_id)) %>% 
  mutate(across(where(is.numeric), ~./sum(.))) %>% 
  pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "value") %>% 
  merge(., tb.metad) %>% 
  mutate(var = str_remove(Kingdom, "d: ") %>% factor(., levels = c("Archaea", "Bacteria", "Eukaryota", "Viruses", "Unassigned"))); head(tb.glom.k.longer)

tb.glom.k.summary <-
  fun.get.summary(tb = tb.glom.k.longer, 
                  gp_comp = "Group_tribe",
                  gp_facet = "var",
                  value_var = "value"); tb.glom.k.summary

tb.glom.k.kruskal <- fun.get.kruskal(tb = tb.glom.k.longer,
                                     gp_comp = "Group",
                                     gp_facet = "var", 
                                     value_var = "value"); tb.glom.k.kruskal

tb.glom.k.wilcox <- fun.get.wilcox(tb = tb.glom.k.longer, 
                                   gp_comp = "Group", 
                                   gp_facet = "var", 
                                   value_var = "value",
                                   p_adjust_method = "fdr", 
                                   conf_level = 0.95, 
                                   tb.stat = tb.glom.k.kruskal, 
                                   alpha.global = 0.05); tb.glom.k.wilcox

gg.bp.glom.k <- 
  fun.get.boxp.compm.group(tb = tb.glom.k.longer,
                           tb.compm = tb.glom.k.wilcox,
                           tb.kruskal = tb.glom.k.kruskal,
                           gp_facet = "var", 
                           gp_comp = "Group",
                           gp_fill = "Group_tribe",
                           value_var = "value",
                           only.sig = T,
                           alpha = 0.1, 
                           label.type = "star", 
                           color.set = colors.gt) +
  ylab("Relative abundance (%)<br>") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)), labels = scales::percent_format(suffix = "")) +
  theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); gg.bp.glom.k

# Saving graphs
{
  png(filename = paste0(path.fg.dir, "/profiles/bp-tax-kingdom-compm.png"), width = 5000 * 1.65, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(gg.bp.glom.k)
  
  dev.off()
}

ls.glom.k <- list(
  
  "Measures" = 
    ls.glom.tb[["Kingdom"]] %>% 
    select(Kingdom, any_of(tb.metad$sample_id)) %>% 
    mutate(across(where(is.numeric), ~./sum(.))),
  
  "Summary" = tb.glom.k.summary,
  
  "Kruskal" = tb.glom.k.kruskal,
  
  "post-hoc" = tb.glom.k.wilcox
  
)

openxlsx::write.xlsx(x = ls.glom.k, file = paste0(path.tb.dir, "/profiles/taxa-kingdom-compm.xlsx"), rowNames = F)

rm(list = ls(pattern = "glom.k"))


### Class/Unclass: Samples -----------------------------------------------------


gg.bp.plots <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  
  tmp.tb.glom <- ls.glom.tb[[i+1]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 2:(i+1), sep = "; ") %>% 
    select(taxa, any_of(tb.metad$sample_id)) %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  tmp.tb.glom %>% filter(str_detect(taxa, paste0(str_to_lower(str_sub(tmp.rank, 1, 1)), ": "))) -> tmp.tb.glom.c
  tmp.tb.glom %>% filter(!str_detect(taxa, paste0(str_to_lower(str_sub(tmp.rank, 1, 1)), ": "))) -> tmp.tb.glom.u
  
  tmp.tb.glom.top <- 
    rbind(c(taxa = "Assigned", colSums(tmp.tb.glom.c[1:nrow(tmp.tb.glom.c), 2:c(ncol(tmp.tb.glom.c)-1)])),
          c(taxa = "Unassigned", colSums(tmp.tb.glom.u[2:c(ncol(tmp.tb.glom.u)-1)]))) %>% 
    as.data.frame() %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = reshape2::melt(.), y = tb.metad, by.x = "variable", by.y = "sample_id") %>% 
    arrange(., taxa, desc(value)) %>% 
    mutate(ID = factor(variable, levels = unique(variable)))
  
  tmp.colors <- list()
  tmp.colors["Assigned"] <- "#D0D0D0FF"
  tmp.colors["Unassigned"] <- "#1A1A1AFF"
  
  gg.bp.leg <-
    ggplot(tmp.tb.glom.top %>% group_by(taxa) %>% slice_head(n = 1), aes(x = 1, y = taxa, fill = taxa)) + 
    geom_point(shape = 22, size = 3) + 
    scale_fill_manual(values = tmp.colors) +  
    my.theme.1 + 
    theme(legend.position = "right",
          legend.title = element_blank(),
          legend.text = element_text(size = 7, colour = 'black', margin = margin(0, 0, 0, 2)),
          legend.key.size = unit(.5, 'lines'),
          legend.justification = c(0, .5))
  
  gg.bp.leg <- ggpubr::as_ggplot(ggpubr::get_legend(gg.bp.leg)); gg.bp.leg
  
  
  gg.bp <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = ID, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
    scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
    scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)<br>") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    my.theme.2 + 
    theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 6)); gg.bp
  
  gg.bp.plots[[i]] <- gg.bp + gg.bp.leg + plot_layout(ncol = 2, widths = c(.5, .5))
  
}; rm(i, tmp.rank)

gg.bp.p <- gg.bp.plots[[1]]; gg.bp.p
gg.bp.c <- gg.bp.plots[[2]]; gg.bp.c
gg.bp.o <- gg.bp.plots[[3]]; gg.bp.o
gg.bp.f <- gg.bp.plots[[4]]; gg.bp.f
gg.bp.g <- gg.bp.plots[[5]]; gg.bp.g
gg.bp.s <- gg.bp.plots[[6]]; gg.bp.s

ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_1p.png"), plot = gg.bp.p, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_2c.png"), plot = gg.bp.c, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_3o.png"), plot = gg.bp.o, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_4f.png"), plot = gg.bp.f, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_5g.png"), plot = gg.bp.g, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-sample_6s.png"), plot = gg.bp.s, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")

rm(list = ls(pattern = "^tmp."))
rm(list = ls(pattern = "^gg.bp[.]?"))


### Class/Unclass: Group -------------------------------------------------------


gg.bp.plots <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  
  tmp.tb.glom <- ls.glom.tb[[i+1]]
  
  tmp.tb.glom <- tmp.tb.glom %>% 
    unite("taxa", 2:(i+1), sep = "; ") %>% 
    select(taxa, any_of(tb.metad$sample_id)) %>% 
    mutate("countSum" = rowSums(.[2:ncol(.)]),
           "taxa" = make.unique(taxa),
           "taxa" = str_replace_all(taxa, pattern = "__", replacement = ": "),
           "taxa" = str_replace_all(taxa, pattern = "_", replacement = " ")) %>% 
    arrange(., desc(countSum))
  
  tmp.tb.glom %>% filter(str_detect(taxa, paste0(str_to_lower(str_sub(tmp.rank, 1, 1)), ": "))) -> tmp.tb.glom.c
  tmp.tb.glom %>% filter(!str_detect(taxa, paste0(str_to_lower(str_sub(tmp.rank, 1, 1)), ": "))) -> tmp.tb.glom.u
  
  tmp.tb.glom.top <- 
    rbind(c(taxa = "Assigned", colSums(tmp.tb.glom.c[1:nrow(tmp.tb.glom.c), 2:c(ncol(tmp.tb.glom.c)-1)])),
          c(taxa = "Unassigned", colSums(tmp.tb.glom.u[2:c(ncol(tmp.tb.glom.u)-1)]))) %>% 
    as.data.frame() %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    filter(complete.cases(.)) %>% 
    mutate("taxa" = factor(taxa, levels = taxa)) %>% 
    mutate_at(2:ncol(.), as.numeric) %>% 
    merge(x = reshape2::melt(.), y = tb.metad, by.x = "variable", by.y = "sample_id") %>% 
    arrange(., taxa, desc(value)) %>% 
    mutate(ID = factor(variable, levels = unique(variable)))
  
  tmp.colors <- list()
  tmp.colors["Assigned"] <- "#D0D0D0FF"
  tmp.colors["Unassigned"] <- "#1A1A1AFF"
  
  gg.bp.leg <-
    ggplot(tmp.tb.glom.top %>% group_by(taxa) %>% slice_head(n = 1), aes(x = 1, y = taxa, fill = taxa)) + 
    geom_point(shape = 22, size = 3) + 
    scale_fill_manual(values = tmp.colors) +  
    my.theme.1 + 
    theme(legend.position = "right",
          legend.title = element_blank(),
          legend.text = element_text(size = 7, colour = 'black', margin = margin(0, 0, 0, 2)),
          legend.key.size = unit(.5, 'lines'),
          legend.justification = c(0, .5))
  
  gg.bp.leg <- ggpubr::as_ggplot(ggpubr::get_legend(gg.bp.leg)); gg.bp.leg
  
  gg.bp <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa, x = Group, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
    facet_grid(. ~ Group, space = "free_x", scales = "free_x") +
    scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
    scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)<br>") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    my.theme.2 + 
    theme(strip.text = element_blank(),
          strip.background = element_blank(),
          
          axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); gg.bp
  
  gg.bp.plots[[i]] <- gg.bp + gg.bp.leg + plot_layout(ncol = 2, widths = c(.1, .9))
  
}; rm(i, tmp.rank)

gg.bp.p <- gg.bp.plots[[1]]; gg.bp.p
gg.bp.c <- gg.bp.plots[[2]]; gg.bp.c
gg.bp.o <- gg.bp.plots[[3]]; gg.bp.o
gg.bp.f <- gg.bp.plots[[4]]; gg.bp.f
gg.bp.g <- gg.bp.plots[[5]]; gg.bp.g
gg.bp.s <- gg.bp.plots[[6]]; gg.bp.s

ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_1p.png"), plot = gg.bp.p, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_2c.png"), plot = gg.bp.c, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_3o.png"), plot = gg.bp.o, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_4f.png"), plot = gg.bp.f, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_5g.png"), plot = gg.bp.g, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-class-group_6s.png"), plot = gg.bp.s, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")

rm(list = ls(pattern = "^tmp."))
rm(list = ls(pattern = "^gg.bp[.]?"))


### Profile: Samples -----------------------------------------------------------


gg.bp.plots <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  
  tmp.tb.glom <- ls.glom.tb.filt[[i]]
  tmp.tb.glom <- 
    tmp.tb.glom %>% 
    filter(str_detect(Phylum, "^p: ")) %>% 
    mutate(Phylum = str_remove(Phylum, "p: ")) %>% 
    mutate(taxa = .[[tmp.rank]]) %>% 
    select(Kingdom, Phylum, taxa, any_of(tb.metad$sample_id)) %>% 
    mutate(Phylum2 = ifelse(Phylum %in% top.phylum, Phylum, "Others")) %>% 
    mutate(Phylum2 = factor(Phylum2, levels = c(top.phylum, "Others"))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    rowwise() %>%
    mutate(mean_of_cols = mean(c_across(any_of(tb.metad$sample_id)), na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(taxa = make.unique(taxa) %>% 
             str_replace_all(., pattern = "__", replacement = ": ") %>% 
             str_replace_all(., pattern = "_", replacement = " ")) %>% 
    select(Kingdom, starts_with("Phylum"), taxa, any_of(tb.metad$sample_id), mean_of_cols) %>% 
    arrange(., Phylum2, -mean_of_cols); tmp.tb.glom
  
  tmp.tb.top.ind <- tmp.tb.glom %>% select(Phylum2, taxa, mean_of_cols)  %>% filter(!str_detect(taxa, "Un.\\)")) %>% arrange(-mean_of_cols) %>% pull(taxa) %>% .[1]
  
  tmp.tb.top.taxa <- 
    bind_rows(
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[1]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(15),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[2]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(5),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[3]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[4]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[5]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3)
      
    ); tmp.tb.top.taxa
  
  tmp.tb.top.taxa <- 
    bind_rows(
      tmp.tb.top.taxa, 
      tmp.tb.top.taxa %>% 
        select(Phylum2) %>% 
        distinct() %>% 
        mutate(taxa = str_glue("Other: {Phylum2}")) %>%
        add_row(Phylum2 = "Others", taxa = "Other: Bacteria") %>% 
        add_row(Phylum2 = "Others", taxa = "Other: Domains")) %>% 
    mutate(Phylum2 = factor(factor(Phylum2, levels = c(top.phylum, "Others")))) %>% 
    arrange(Phylum2) %>% 
    mutate(taxa = factor(taxa, levels = unique(taxa)))
  
  tmp.tb.top.taxa <- 
    merge(
      tmp.tb.top.taxa, 
      data.frame(
        
        taxa  = 
          c(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == "Others") %>% pull(taxa) %>% as.character),
        
        my.colors  = c(
          
          c("#B06888FF", "#884060FF", "#D0A0A8FF", 
            "#A090C8FF", "#684870FF", "#C8C0F8FF",
            "#C24841FF", "#A40000FF", "#FF0000FF",
            "#8810B0FF", "#381858FF", "#F0D8E8FF",
            "#ED444AFF", "#C8133BFF", "#F88080FF",
            "#F8B8C0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]]))],
          
          c("#5080C8FF", "#80D8F8FF", "#182848FF", 
            "#48A8B8FF", "#507070FF",
            "#B8D8E0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]]))],
          
          c("#18C898FF", "#90E880FF", "#508858FF", 
            "#E0F898FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]]))],
          
          c("#F88048FF", "#A13601FF", "#FF3200FF",
            "#F8B880FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]]))],
          
          c("#E8B800FF", "#A89E5EFF", "#735231FF",
            "#FAE9A0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]]))],
          
          c("#C8C8C8FF", "#303028FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == "Others")) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == "Others"))]
        )
      )
    ) %>% arrange(taxa) %>% 
    mutate(my.colors = case_when(
      taxa == "Other: Bacillota" ~ "#F8B8C0FF",
      taxa == "Other: Bacteroidota" ~ "#B8D8E0FF",
      taxa == "Other: Actinomycetota" ~ "#E0F898FF",
      taxa == "Other: Pseudomonadota" ~ "#F8B880FF",
      taxa == "Other: Verrucomicrobiota" ~ "#FAE9A0FF",
      .default = my.colors))
  
  
  tmp.tb.glom %>% 
    mutate(taxa2 = case_when(
      Phylum2 == "Others" & str_detect(Phylum, "Unassigned") ~ "Unassigned",
      Phylum2 == "Others" & !str_detect(Kingdom, "d: Bacteria") ~ "Other: Domains",
      Phylum2 == "Others" & str_detect(Kingdom, "d: Bacteria") ~ "Other: Bacteria",
      Phylum2 != "Others" & taxa %in% paste(levels(tmp.tb.top.taxa$taxa)) ~ taxa,
      Phylum2 != "Others" & !taxa %in% paste(levels(tmp.tb.top.taxa$taxa)) ~ str_glue("Other: {Phylum2}")
    )) %>%
    mutate(Phylum2 = factor(Phylum2, levels(tmp.tb.top.taxa$Phylum2))) %>% 
    mutate(taxa2 = factor(taxa2, levels(tmp.tb.top.taxa$taxa))) %>% 
    select(Kingdom, starts_with("Phylum"), starts_with("taxa"), taxa, any_of(tb.metad$sample_id), mean_of_cols) %>% 
    group_by(Phylum2, taxa2) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") -> tmp.tb.glom.c
  
  tmp.tb.glom.c %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    filter(complete.cases(.)) %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    merge(x = reshape2::melt(.), y = tb.metad, by.x = "variable", by.y = "sample_id") %>% 
    arrange(., taxa2, -value) -> tmp.tb.glom.top
  
  tmp.tb.top.id <- tmp.tb.glom.top %>% filter(taxa2 == tmp.tb.top.ind) %>% select(ID = variable, value) %>% pull("ID") %>% as.character()
  
  tmp.tb.glom.top <- tmp.tb.glom.top %>% mutate(ID = factor(variable, levels = tmp.tb.top.id))
  
  tmp.tb.top.taxa <- tmp.tb.top.taxa %>% filter(taxa %in% tmp.tb.glom.top$taxa2)
  
  tmp.colors <- tmp.tb.top.taxa$my.colors
  names(tmp.colors) <- tmp.tb.top.taxa$taxa
  
  if (i > 1) {
    
    tmp.ls.gg.leg.taxa <- list()
    
    for (p in levels(tmp.tb.top.taxa$Phylum2)) {
      
      tmp.tb.gg.leg.taxa <- tmp.tb.top.taxa %>% filter(Phylum2 == p)
      
      tmp.ls.gg.leg.taxa[[p]] <- ggpubr::as_ggplot(ggpubr::get_legend(
        
        ggplot(tmp.tb.gg.leg.taxa, aes(x = 1, y = taxa, fill = taxa)) + 
          geom_point(shape = 22, size = 3) + 
          scale_fill_manual(name = p, values = tmp.tb.gg.leg.taxa$my.colors) +  
          guides(shape = guide_legend(override.aes = list(size = 2)),
                 color = guide_legend(override.aes = list(size = 2)),
                 fill = guide_legend(ncol = 1, override.aes = list(size = 2))) +
          my.theme.1 + 
          theme(legend.position = "right",
                legend.title = element_text(size = 8, colour = 'black', face = "bold"),
                legend.text = element_text(size = 6, colour = 'black', margin = margin(0, 0, 0, 2)),
                legend.key.size = unit(6, 'pt'),
                legend.justification = c(0, 1))
      ))
      
    }; rm(p)
    
    gg.bp.leg <- (wrap_plots(tmp.ls.gg.leg.taxa) + plot_layout(nrow = 1))
    
  } else {
    
    gg.bp.leg <-
      ggplot(tmp.tb.top.taxa %>% group_by(taxa) %>% slice_head(n = 1), aes(x = 1, y = taxa, fill = taxa)) + 
      geom_point(shape = 22, size = 3) + 
      scale_fill_manual(name = "Phylum", values = tmp.tb.top.taxa %>% group_by(taxa) %>% slice_head(n = 1) %>% pull(my.colors)) +  
      my.theme.1 + 
      theme(legend.position = "right",
            legend.title = element_text(size = 8, colour = 'black', face = "bold"),
            legend.text = element_text(size = 7, colour = 'black', margin = margin(0, 0, 0, 2)),
            legend.key.size = unit(.5, 'lines'),
            legend.justification = c(0, .5))
    
    gg.bp.leg <- ggpubr::as_ggplot(ggpubr::get_legend(gg.bp.leg)); gg.bp.leg
    
  }
  
  gg.bp <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa2, x = ID, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .95) +
    facet_grid(. ~ Group_tribe, space = "free_x", scales = "free_x") +
    scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
    scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)<br>") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    my.theme.2 + 
    theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 6)); gg.bp
  
  gg.bp.plots[[i]] <- gg.bp + gg.bp.leg + plot_layout(ncol = 2, widths = c(.5, .5))
  
}; rm(i, tmp.rank)

gg.bp.p <- gg.bp.plots[[1]]; gg.bp.p
gg.bp.c <- gg.bp.plots[[2]]; gg.bp.c
gg.bp.o <- gg.bp.plots[[3]]; gg.bp.o
gg.bp.f <- gg.bp.plots[[4]]; gg.bp.f
gg.bp.g <- gg.bp.plots[[5]]; gg.bp.g

ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-sample_1p.png"), plot = gg.bp.p, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-sample_2c.png"), plot = gg.bp.c, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-sample_3o.png"), plot = gg.bp.o, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-sample_4f.png"), plot = gg.bp.f, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-sample_5g.png"), plot = gg.bp.g, dpi = 600, width = 2500 * 4.5, height = 2500 * .8, units = "px")

rm(list = ls(pattern = "^tmp."))
rm(list = ls(pattern = "^gg.bp[.]?"))


### Profile: Group -------------------------------------------------------------


gg.bp.plots <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]]
  
  tmp.tb.glom <- ls.glom.tb.filt[[i]]
  tmp.tb.glom <- 
    tmp.tb.glom %>% 
    filter(str_detect(Phylum, "^p: ")) %>% 
    mutate(Phylum = str_remove(Phylum, "p: ")) %>% 
    mutate(taxa = .[[tmp.rank]]) %>% 
    select(Kingdom, Phylum, taxa, any_of(tb.metad$sample_id)) %>% 
    mutate(Phylum2 = ifelse(Phylum %in% top.phylum, Phylum, "Others")) %>% 
    mutate(Phylum2 = factor(Phylum2, levels = c(top.phylum, "Others"))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    rowwise() %>%
    mutate(mean_of_cols = mean(c_across(any_of(tb.metad$sample_id)), na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(taxa = make.unique(taxa) %>% 
             str_replace_all(., pattern = "__", replacement = ": ") %>% 
             str_replace_all(., pattern = "_", replacement = " ")) %>% 
    select(Kingdom, starts_with("Phylum"), taxa, any_of(tb.metad$sample_id), mean_of_cols) %>% 
    arrange(., Phylum2, -mean_of_cols); tmp.tb.glom
  
  tmp.tb.top.ind <- tmp.tb.glom %>% select(Phylum2, taxa, mean_of_cols)  %>% filter(!str_detect(taxa, "Un.\\)")) %>% arrange(-mean_of_cols) %>% pull(taxa) %>% .[1]
  
  tmp.tb.top.taxa <- 
    bind_rows(
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[1]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(15),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[2]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(5),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[3]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[4]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3),
      
      tmp.tb.glom %>% select(Phylum2, taxa) %>% filter(Phylum2 == top.phylum[[5]]) %>% filter(!str_detect(taxa, "Un.\\)")) %>% head(3)
      
    ); tmp.tb.top.taxa
  
  tmp.tb.top.taxa <- 
    bind_rows(
      tmp.tb.top.taxa, 
      tmp.tb.top.taxa %>% 
        select(Phylum2) %>% 
        distinct() %>% 
        mutate(taxa = str_glue("Other: {Phylum2}")) %>%
        add_row(Phylum2 = "Others", taxa = "Other: Bacteria") %>% 
        add_row(Phylum2 = "Others", taxa = "Other: Domains")) %>% 
    mutate(Phylum2 = factor(factor(Phylum2, levels = c(top.phylum, "Others")))) %>% 
    arrange(Phylum2) %>% 
    mutate(taxa = factor(taxa, levels = unique(taxa)))
  
  tmp.tb.top.taxa <- 
    merge(
      tmp.tb.top.taxa, 
      data.frame(
        
        taxa  = 
          c(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]]) %>% pull(taxa) %>% as.character,
            tmp.tb.top.taxa %>% filter(Phylum2 == "Others") %>% pull(taxa) %>% as.character),
        
        my.colors  = c(
          
          c("#B06888FF", "#884060FF", "#D0A0A8FF", 
            "#A090C8FF", "#684870FF", "#C8C0F8FF",
            "#C24841FF", "#A40000FF", "#FF0000FF",
            "#8810B0FF", "#381858FF", "#F0D8E8FF",
            "#ED444AFF", "#C8133BFF", "#F88080FF",
            "#F8B8C0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[1]]))],
          
          c("#5080C8FF", "#80D8F8FF", "#182848FF", 
            "#48A8B8FF", "#507070FF",
            "#B8D8E0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[2]]))],
          
          c("#18C898FF", "#90E880FF", "#508858FF", 
            "#E0F898FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[3]]))],
          
          c("#F88048FF", "#A13601FF", "#FF3200FF",
            "#F8B880FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[4]]))],
          
          c("#E8B800FF", "#A89E5EFF", "#735231FF",
            "#FAE9A0FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]])) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == top.phylum[[5]]))],
          
          c("#C8C8C8FF", "#303028FF")[if(nrow(tmp.tb.top.taxa %>% filter(Phylum2 == "Others")) == 0) 0 else 1:nrow(tmp.tb.top.taxa %>% filter(Phylum2 == "Others"))]
        )
      )
    ) %>% arrange(taxa) %>% 
    mutate(my.colors = case_when(
      taxa == "Other: Bacillota" ~ "#F8B8C0FF",
      taxa == "Other: Bacteroidota" ~ "#B8D8E0FF",
      taxa == "Other: Actinomycetota" ~ "#E0F898FF",
      taxa == "Other: Pseudomonadota" ~ "#F8B880FF",
      taxa == "Other: Verrucomicrobiota" ~ "#FAE9A0FF",
      .default = my.colors))
  
  
  tmp.tb.glom %>% 
    mutate(taxa2 = case_when(
      Phylum2 == "Others" & str_detect(Phylum, "Unassigned") ~ "Unassigned",
      Phylum2 == "Others" & !str_detect(Kingdom, "d: Bacteria") ~ "Other: Domains",
      Phylum2 == "Others" & str_detect(Kingdom, "d: Bacteria") ~ "Other: Bacteria",
      Phylum2 != "Others" & taxa %in% paste(levels(tmp.tb.top.taxa$taxa)) ~ taxa,
      Phylum2 != "Others" & !taxa %in% paste(levels(tmp.tb.top.taxa$taxa)) ~ str_glue("Other: {Phylum2}")
    )) %>%
    mutate(Phylum2 = factor(Phylum2, levels(tmp.tb.top.taxa$Phylum2))) %>% 
    mutate(taxa2 = factor(taxa2, levels(tmp.tb.top.taxa$taxa))) %>% 
    select(Kingdom, starts_with("Phylum"), starts_with("taxa"), taxa, any_of(tb.metad$sample_id), mean_of_cols) %>% 
    group_by(Phylum2, taxa2) %>% 
    summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") -> tmp.tb.glom.c
  
  tmp.tb.glom.c %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    filter(complete.cases(.)) %>% 
    mutate(across(tb.metad$sample_id, ~as.numeric(.))) %>% 
    merge(x = reshape2::melt(.), y = tb.metad, by.x = "variable", by.y = "sample_id") %>% 
    arrange(., taxa2, -value) -> tmp.tb.glom.top
  
  tmp.tb.top.id <- tmp.tb.glom.top %>% filter(taxa2 == tmp.tb.top.ind) %>% select(ID = variable, value) %>% pull("ID") %>% as.character()
  
  tmp.tb.glom.top <- tmp.tb.glom.top %>% mutate(ID = factor(variable, levels = tmp.tb.top.id))
  
  tmp.tb.top.taxa <- tmp.tb.top.taxa %>% filter(taxa %in% tmp.tb.glom.top$taxa2)
  
  tmp.colors <- tmp.tb.top.taxa$my.colors
  names(tmp.colors) <- tmp.tb.top.taxa$taxa
  
  if (i > 1) {
    
    tmp.ls.gg.leg.taxa <- list()
    
    for (p in levels(tmp.tb.top.taxa$Phylum2)) {
      
      tmp.tb.gg.leg.taxa <- tmp.tb.top.taxa %>% filter(Phylum2 == p)
      
      tmp.ls.gg.leg.taxa[[p]] <- ggpubr::as_ggplot(ggpubr::get_legend(
        
        ggplot(tmp.tb.gg.leg.taxa, aes(x = 1, y = taxa, fill = taxa)) + 
          geom_point(shape = 22, size = 3) + 
          scale_fill_manual(name = p, values = tmp.tb.gg.leg.taxa$my.colors) +  
          guides(shape = guide_legend(override.aes = list(size = 2)),
                 color = guide_legend(override.aes = list(size = 2)),
                 fill = guide_legend(ncol = 1, override.aes = list(size = 2))) +
          my.theme.1 + 
          theme(legend.position = "right",
                legend.title = element_text(size = 8, colour = 'black', face = "bold"),
                legend.text = element_text(size = 6, colour = 'black', margin = margin(0, 0, 0, 2)),
                legend.key.size = unit(6, 'pt'),
                legend.justification = c(0, 1))
      ))
      
    }; rm(p)
    
    gg.bp.leg <- (wrap_plots(tmp.ls.gg.leg.taxa) + plot_layout(nrow = 1))
    
  } else {
    
    gg.bp.leg <-
      ggplot(tmp.tb.top.taxa %>% group_by(taxa) %>% slice_head(n = 1), aes(x = 1, y = taxa, fill = taxa)) + 
      geom_point(shape = 22, size = 3) + 
      scale_fill_manual(name = "Phylum", values = tmp.tb.top.taxa %>% group_by(taxa) %>% slice_head(n = 1) %>% pull(my.colors)) +  
      my.theme.1 + 
      theme(legend.position = "right",
            legend.title = element_text(size = 8, colour = 'black', face = "bold"),
            legend.text = element_text(size = 7, colour = 'black', margin = margin(0, 0, 0, 2)),
            legend.key.size = unit(.5, 'lines'),
            legend.justification = c(0, .5))
    
    gg.bp.leg <- ggpubr::as_ggplot(ggpubr::get_legend(gg.bp.leg)); gg.bp.leg
    
  }
  
  gg.bp <- 
    ggplot(tmp.tb.glom.top, aes(fill = taxa2, x = Group, y = value)) + 
    geom_bar(position = position_stack(reverse = F), stat = 'summary', fun = 'mean', width = .9) +
    facet_grid(. ~ Group, space = "free_x", scales = "free_x") +
    scale_y_continuous(expand = expansion(mult = 0.0025, add = 0), labels = scales::percent_format(accuracy = 1, suffix = "")) +
    scale_x_discrete(expand = expansion(mult = 0, add = 0)) +
    scale_fill_manual(values = tmp.colors) +  
    labs(fill = tmp.rank) + xlab("") + ylab("Relative abundance (%)<br>") +
    guides(fill=guide_legend(ncol = ifelse(length(unique(tmp.tb.glom.top$taxa)) > 10, 1, 1))) +
    my.theme.2 + 
    theme(strip.text = element_blank(),
          strip.background = element_blank(),
          
          axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); gg.bp
  
  gg.bp.plots[[i]] <- gg.bp + gg.bp.leg + plot_layout(ncol = 2, widths = c(.1, .9))
  
}; rm(i, tmp.rank)

gg.bp.p <- gg.bp.plots[[1]]; gg.bp.p
gg.bp.c <- gg.bp.plots[[2]]; gg.bp.c
gg.bp.o <- gg.bp.plots[[3]]; gg.bp.o
gg.bp.f <- gg.bp.plots[[4]]; gg.bp.f
gg.bp.g <- gg.bp.plots[[5]]; gg.bp.g

ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-group_1p.png"), plot = gg.bp.p, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-group_2c.png"), plot = gg.bp.c, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-group_3o.png"), plot = gg.bp.o, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-group_4f.png"), plot = gg.bp.f, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")
ggsave(filename = paste0(path.fg.dir, "/profiles/bp-tax-top-group_5g.png"), plot = gg.bp.g, dpi = 600, width = 2500 * 3, height = 2500 * .7, units = "px")

rm(list = ls(pattern = "^tmp."))
rm(list = ls(pattern = "^gg.bp[.]?"))


### Profile: Bacillota/Bacteroidota --------------------------------------------


tb.fb.ratio <- 
  ls.glom.tb.filt[[1]] %>% 
  filter(str_detect(Phylum, "^p: ")) %>% 
  mutate(taxa = str_remove_all(Phylum, ".*p: ")) %>% 
  mutate(across(where(is.numeric), ~(./sum(.))*100)) %>% 
  filter(taxa %in% c("Bacillota", "Bacteroidota")) %>% 
  select(taxa, tb.metad$sample_id) %>% 
  pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "value") %>% 
  merge(., tb.metad) %>% 
  pivot_wider(names_from = taxa, values_from = value) %>% 
  mutate(`B:B ratio` = Bacillota/Bacteroidota) %>% 
  pivot_longer(cols = c(Bacillota, Bacteroidota, `B:B ratio`), names_to = "var", values_to = "value") %>% 
  mutate(var = factor(var, levels =c("Bacillota", "Bacteroidota", "B:B ratio")))

tb.fb.ratio.summary <-
  fun.get.summary(tb = tb.fb.ratio, 
                  gp_comp = "Group_tribe",
                  gp_facet = "var",
                  value_var = "value"); tb.fb.ratio.summary

tb.fb.ratio.kruskal <- fun.get.kruskal(tb = tb.fb.ratio,
                                       gp_comp = "Group",
                                       gp_facet = "var", 
                                       value_var = "value"); tb.fb.ratio.kruskal

tb.fb.ratio.wilcox <- fun.get.wilcox(tb = tb.fb.ratio, 
                                     gp_comp = "Group", 
                                     gp_facet = "var", 
                                     value_var = "value",
                                     p_adjust_method = "fdr", 
                                     conf_level = 0.95, 
                                     tb.stat = tb.fb.ratio.kruskal, 
                                     alpha.global = 0.05); tb.fb.ratio.wilcox

gg.bp.fb.ratio <- 
  fun.get.boxp.compm.group(tb = tb.fb.ratio,
                           tb.compm = tb.fb.ratio.wilcox,
                           tb.kruskal = tb.fb.ratio.kruskal,
                           gp_facet = "var", 
                           gp_comp = "Group",
                           gp_fill = "Group_tribe",
                           value_var = "value",
                           only.sig = T,
                           alpha = 0.1, 
                           label.type = "star", 
                           color.set = colors.gt) +
  theme(axis.text.x = element_markdown(colour = 'black', angle = 75, hjust = 1, vjust = 1, size = 8)); gg.bp.fb.ratio

# Saving graphs
{
  png(filename = paste0(path.fg.dir, "/profiles/bp-tax-bbratio-compm.png"), width = 5000 * 1.25, height = 5000 * 0.7, units = "px", res = 1200, type = "cairo")
  
  print(gg.bp.fb.ratio)
  
  dev.off()
}

ls.fb.ratio <- list(
  
  "Measures" = tb.fb.ratio,
  
  "Summary" = tb.fb.ratio.summary,
  
  "Kruskal" = tb.fb.ratio.kruskal,
  
  "post-hoc" = tb.fb.ratio.wilcox
  
)

openxlsx::write.xlsx(x = ls.fb.ratio, file = paste0(path.tb.dir, "/profiles/taxa-bbratio-compm.xlsx"), rowNames = F)

rm(list = ls(pattern = "fb.ratio"))


### Summaries ------------------------------------------------------------------


ls.glom.tb
ls.glom.tb.filt

openxlsx::write.xlsx(x = ls.glom.tb, file = paste0(path.tb.dir, "/profiles/taxa-glom-table.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = ls.glom.tb.filt, file = paste0(path.tb.dir, "/profiles/taxa-glom-filt-table.xlsx"), rowNames = F)

# Perc Class/Unclass (unfilt)

ls.glom.unclass <- list()

for (i in seq_along(ls.glom.tb)) {
  
  tmp.rank = names(ls.glom.tb[[i]])[[i]]
  
  if (i > 1) {
    
    ls.glom.unclass[[tmp.rank]] <- 
      ls.glom.tb[[i]] %>% 
      select(tmp_rank = i, any_of(tb.metad$sample_id)) %>% 
      mutate(tmp_rank = ifelse(str_detect(tmp_rank, paste0(str_to_lower(str_sub(names(ls.glom.tb[[i]])[[i]], 1, 1)), ": ")), "Classified", "Unclassified")) %>% 
      group_by(tmp_rank) %>% 
      summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
      mutate(across(where(is.numeric), ~./sum(.))) %>% 
      data.frame(check.names = F) %>% 
      rename(!!tmp.rank := tmp_rank)
    
  } else {
    
    ls.glom.unclass[[tmp.rank]] <- 
      ls.glom.tb[[i]] %>% 
      select(tmp_rank = i, any_of(tb.metad$sample_id)) %>% 
      mutate(tmp_rank = ifelse(!str_detect(tmp_rank, "d: Unassigned"), "Classified", "Unclassified")) %>% 
      group_by(tmp_rank) %>% 
      summarise(across(.cols = any_of(tb.metad$sample_id), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
      mutate(across(where(is.numeric), ~./sum(.))) %>% 
      data.frame(check.names = F) %>% 
      rename(!!tmp.rank := tmp_rank)
    
  }
  
}; rm(i)

ls.glom.unclass

# Perc Class/Unclass (groups) 

ls.glom.unclass.group <- list()

for (i in seq_along(ls.glom.unclass)) {
  
  tmp.rank = names(ls.glom.unclass[[i]])[[i]]
  
  ls.glom.unclass.group[[tmp.rank]] <- 
    ls.glom.unclass[[i]] %>% 
    pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "perc") %>% 
    rename("status" = 1) %>% 
    mutate(rank = names(ls.glom.unclass)[[i]])
  
  
}; rm(i)

bind_rows(ls.glom.unclass.group) %>% 
  merge(tb.metad, ., by = "sample_id") %>% 
  mutate(rank = factor(rank, levels = unique(rank))) -> tb.glom.unclass.group

fun.get.summary(tb = tb.glom.unclass.group, gp_comp = "Group_tribe", gp_facet = c("status", "rank"), value_var = "perc") %>% 
  arrange(rank, Group_tribe, status) %>% 
  mutate(full_mean = str_glue("{round(mean, 4)*100} (±{round(sd, 4)*100})")) -> tb.glom.unclass.group

tb.glom.unclass.group

bind_rows(ls.glom.unclass.group) %>% 
  merge(tb.metad, ., by = "sample_id") %>% 
  mutate(rank = factor(rank, levels = unique(rank))) -> tb.glom.unclass.ethnicity

fun.get.summary(tb = tb.glom.unclass.ethnicity, gp_comp = "Ethnicity", gp_facet = c("status", "rank"), value_var = "perc") %>% 
  arrange(rank, Ethnicity, status) %>% 
  mutate(full_mean = str_glue("{round(mean, 4)*100} (±{round(sd, 4)*100})")) -> tb.glom.unclass.ethnicity

tb.glom.unclass.ethnicity

# Perc table for filt tables

ls.glom.tb.filt.perc <- list()

for (i in seq_along(ls.glom.tb.filt)) {
  
  tmp.rank = names(ls.glom.tb.filt[[i]])[[i+1]]
  
  ls.glom.tb.filt.perc[[tmp.rank]] <- 
    ls.glom.tb.filt[[i]] %>% 
    filter(str_detect(Phylum, "^p: ")) %>% 
    mutate(across(where(is.numeric), ~./sum(.))) %>% 
    data.frame(check.names = F) %>% 
    mutate(mean_of_cols = rowMeans(select(., where(is.numeric)))) %>% 
    arrange(-mean_of_cols) %>% 
    select(-mean_of_cols)
  
}

lapply(ls.glom.tb.filt.perc, head)

# Perc table for filt tables (groups)

ls.glom.tb.filt.perc.group <- list()

for (i in seq_along(ls.glom.tb.filt.perc)) {
  
  tmp.rank = names(ls.glom.tb.filt.perc)[[i]]
  
  ls.glom.tb.filt.perc.group[[tmp.rank]] <- 
    ls.glom.tb.filt.perc[[i]] %>% 
    rowwise() %>%
    mutate(mean_of_cols = mean(c_across(any_of(tb.metad$sample_id)), na.rm = TRUE)) %>%
    ungroup() %>% 
    arrange(-mean_of_cols) %>% 
    select(-mean_of_cols) %>% 
    mutate(across(where(is.character), .fns = ~factor(., unique(.)))) %>% 
    pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "perc") %>% 
    merge(., tb.metad, by = "sample_id") %>% 
    group_by(Group_tribe, across(2:(2+i))) %>% 
    summarise(mean = mean(perc), sd = sd(perc), .groups = "drop") %>% 
    mutate(full_mean = str_glue("{round(mean, 4)*100} (±{round(sd, 4)*100})")) %>% 
    select(-c(mean,sd)) %>% 
    pivot_wider(names_from = Group_tribe, values_from = full_mean) %>% 
    select(1:(1+i), starts_with(levels(tb.metad$Group_tribe))) %>% 
    arrange(across(all_of(tmp.rank)))
  
}; rm(i)

ls.glom.tb.filt.perc.ethnicity <- list()

for (i in seq_along(ls.glom.tb.filt.perc)) {
  
  tmp.rank = names(ls.glom.tb.filt.perc)[[i]]
  
  ls.glom.tb.filt.perc.ethnicity[[tmp.rank]] <- 
    ls.glom.tb.filt.perc[[i]] %>% 
    rowwise() %>%
    mutate(mean_of_cols = mean(c_across(any_of(tb.metad$sample_id)), na.rm = TRUE)) %>%
    ungroup() %>% 
    arrange(-mean_of_cols) %>% 
    select(-mean_of_cols) %>% 
    mutate(across(where(is.character), .fns = ~factor(., unique(.)))) %>% 
    pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "perc") %>% 
    merge(., tb.metad, by = "sample_id") %>% 
    group_by(Ethnicity, across(2:(2+i))) %>% 
    summarise(mean = mean(perc), sd = sd(perc), .groups = "drop") %>% 
    mutate(full_mean = str_glue("{round(mean, 4)*100} (±{round(sd, 4)*100})")) %>% 
    select(-c(mean,sd)) %>% 
    pivot_wider(names_from = Ethnicity, values_from = full_mean) %>% 
    select(1:(1+i), starts_with(levels(tb.metad$Ethnicity))) %>% 
    arrange(across(all_of(tmp.rank)))
  
}; rm(i)

# Saving Tables

ls.glom.unclass
tb.glom.unclass.group
tb.glom.unclass.ethnicity

ls.glom.tb.filt.perc
ls.glom.tb.filt.perc.group
ls.glom.tb.filt.perc.ethnicity

openxlsx::write.xlsx(x = ls.glom.unclass, file = paste0(path.tb.dir, "/profiles/taxa-unclass-sample.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = tb.glom.unclass.group, file = paste0(path.tb.dir, "/profiles/taxa-unclass-group.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = tb.glom.unclass.ethnicity, file = paste0(path.tb.dir, "/profiles/taxa-unclass-ethnicity.xlsx"), rowNames = F)

openxlsx::write.xlsx(x = ls.glom.tb.filt.perc, file = paste0(path.tb.dir, "/profiles/taxa-glom-perc-sample.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = ls.glom.tb.filt.perc.group, file = paste0(path.tb.dir, "/profiles/taxa-glom-perc-group.xlsx"), rowNames = F)
openxlsx::write.xlsx(x = ls.glom.tb.filt.perc.ethnicity, file = paste0(path.tb.dir, "/profiles/taxa-glom-perc-ethnicity.xlsx"), rowNames = F)

rm(ls.glom.unclass, ls.glom.unclass.group, tb.glom.unclass.group, tb.glom.unclass.ethnicity)
rm(ls.glom.tb.filt.perc, ls.glom.tb.filt.perc.group, ls.glom.tb.filt.perc.ethnicity)


## Venn Diagram ----------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/shared"))) { dir.create(str_glue("{path.fg.dir}/shared"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/shared"))) { dir.create(str_glue("{path.tb.dir}/shared"), recursive = T) }

fun.get.venn <- function(my.tb.glom, my.column) {
  
  tb.venn <-
    my.tb.glom %>%
    filter(!str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>%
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
    filter(!str_detect(Phylum, "p: Unassigned| Un.\\)$")) %>%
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

gg.venn.p <- fun.get.venn(ls.glom.tb.filt[[1]], "Phylum")
gg.venn.c <- fun.get.venn(ls.glom.tb.filt[[2]], "Class")
gg.venn.o <- fun.get.venn(ls.glom.tb.filt[[3]], "Order")
gg.venn.f <- fun.get.venn(ls.glom.tb.filt[[4]], "Family")
gg.venn.g <- fun.get.venn(ls.glom.tb.filt[[5]], "Genus")
gg.venn.s <- fun.get.venn(ls.glom.tb.filt[[6]], "Species")

gg.venn <- 
  gg.venn.p[[1]] +
  gg.venn.c[[1]] + 
  gg.venn.o[[1]] + 
  gg.venn.f[[1]] + 
  gg.venn.g[[1]] + 
  gg.venn.s[[1]] + plot_layout(nrow = 1); gg.venn

{
  png(filename = paste0(path.fg.dir, "/shared/venn-any.png"), width = 5000 * 5, height = 5000 * .75, units = "px", res = 1200, type = "cairo")
  
  print(gg.venn)
  
  dev.off()
}

my.prev <- .5

gg.venn.p <- fun.get.venn.prev(ls.glom.tb.filt[[1]], "Phylum", my.prev)
gg.venn.c <- fun.get.venn.prev(ls.glom.tb.filt[[2]], "Class", my.prev)
gg.venn.o <- fun.get.venn.prev(ls.glom.tb.filt[[3]], "Order", my.prev)
gg.venn.f <- fun.get.venn.prev(ls.glom.tb.filt[[4]], "Family", my.prev)
gg.venn.g <- fun.get.venn.prev(ls.glom.tb.filt[[5]], "Genus", my.prev)
gg.venn.s <- fun.get.venn.prev(ls.glom.tb.filt[[6]], "Species", my.prev)

gg.venn <- 
  gg.venn.p[[1]] +
  gg.venn.c[[1]] + 
  gg.venn.o[[1]] + 
  gg.venn.f[[1]] + 
  gg.venn.g[[1]] + 
  gg.venn.s[[1]] + plot_layout(nrow = 1); gg.venn

{
  png(filename = paste0(path.fg.dir, str_glue("/shared/venn-prev{my.prev*100}.png")), width = 5000 * 5, height = 5000 * .75, units = "px", res = 1200, type = "cairo")
  
  print(gg.venn)
  
  dev.off()
}

my.prev <- .9

gg.venn.p <- fun.get.venn.prev(ls.glom.tb.filt[[1]], "Phylum", my.prev)
gg.venn.c <- fun.get.venn.prev(ls.glom.tb.filt[[2]], "Class", my.prev)
gg.venn.o <- fun.get.venn.prev(ls.glom.tb.filt[[3]], "Order", my.prev)
gg.venn.f <- fun.get.venn.prev(ls.glom.tb.filt[[4]], "Family", my.prev)
gg.venn.g <- fun.get.venn.prev(ls.glom.tb.filt[[5]], "Genus", my.prev)
gg.venn.s <- fun.get.venn.prev(ls.glom.tb.filt[[6]], "Species", my.prev)

gg.venn <- 
  gg.venn.p[[1]] +
  gg.venn.c[[1]] + 
  gg.venn.o[[1]] + 
  gg.venn.f[[1]] + 
  gg.venn.g[[1]] + 
  gg.venn.s[[1]] + plot_layout(nrow = 1); gg.venn

{
  png(filename = paste0(path.fg.dir, str_glue("/shared/venn-prev{my.prev*100}.png")), width = 5000 * 5, height = 5000 * .75, units = "px", res = 1200, type = "cairo")
  
  print(gg.venn)
  
  dev.off()
}

rm(list = ls(pattern = "[.]?venn[.]?"))
rm(my.prev)


## Alpha diversity -------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/diversity"))) { dir.create(str_glue("{path.fg.dir}/diversity"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/diversity"))) { dir.create(str_glue("{path.tb.dir}/diversity"), recursive = T) }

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

tb.adiv <- fun.get.alpha.div.ps(ls.glom.ps.filt)


### Group ----------------------------------------------------------------------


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
  png(filename = paste0(path.fg.dir, "/diversity/alpha-group.png"), width = 5000 * 1.35, height = 5000 * 4.65, units = "px", res = 1200, type = "cairo")
  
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


### Ethnicity ------------------------------------------------------------------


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
  png(filename = paste0(path.fg.dir, "/diversity/alpha-ethnicity.png"), width = 5000 * 1.35, height = 5000 * 4.55, units = "px", res = 1200, type = "cairo")
  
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


## MaAsLin2 --------------------------------------------------------------------


if (!dir.exists(str_glue("{path.fg.dir}/diff_abund"))) { dir.create(str_glue("{path.fg.dir}/diff_abund"), recursive = T) }
if (!dir.exists(str_glue("{path.tb.dir}/diff_abund"))) { dir.create(str_glue("{path.tb.dir}/diff_abund"), recursive = T) }

ls.msl <- list()

# Ethnicity

comps <- c("Belgian (n=39)|Yanomami (n=78)")

for (j in seq_along(comps)) {
  
  for (i in seq_along(ranks)) {
    
    tmp.comp.factor <- "Ethnicity" 
    tmp.comp <- comps[[j]]
    tmp.meta <- tb.metad %>% filter(!!as.symbol(tmp.comp.factor) %in% unlist(str_split(tmp.comp, "\\|"))) %>% column_to_rownames("sample_id")
    tmp.tax.table <- ls.glom.tb.filt[[i]] %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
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
    
    ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)
rm(list = ls(pattern = "[.]?tmp[.]?"))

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
    tmp.tax.table <- ls.glom.tb.filt[[i]] %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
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
    
    ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)
rm(list = ls(pattern = "[.]?tmp[.]?"))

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
    tmp.tax.table <- ls.glom.tb.filt[[i]] %>% filter(!str_detect(!!as.symbol(ranks[[i]]), "Un.\\)$")) %>% mutate(tmpID = paste0("tmpID.", 1:n()))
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
    
    ls.msl[[ranks[[i]]]][[comps[[j]]]] <- 
      merge(tmp.rel.tax.id, tmp.msl.comp$results, by.x = "tmpID", by.y = "feature") %>% 
      mutate(enrich_group = ifelse(coef < 0, str_remove({tmp.comp}, '\\|.*'), str_remove({tmp.comp}, '.*\\|'))) %>% 
      mutate(comp = tmp.comp, 
             rank = ranks[[i]]) %>% 
      select(rank, feature = ranks[[i]], enrich_group, coef, stderr, pval, qval, N, N.not.zero, comp)
    
    
  }
  
}

rm(i, j)
rm(comps)
rm(list = ls(pattern = "[.]?tmp[.]?"))

# Filtering

ls.tax.ann <- list()

for (i in seq_along(ranks)) {
  
  tmp.rank <- ranks[[i]] 
  
  ls.tax.ann[[i]] <- 
    tax_table(ps.table) %>% 
    data.frame(check.names = F) %>% 
    remove_rownames() %>% 
    mutate(feature = .[[tmp.rank]]) %>% 
    select(Kingdom, Phylum, feature) %>% 
    distinct()
  
}; rm(i)

tb.tax.ann <- 
  bind_rows(ls.tax.ann) %>% 
  mutate(Phylum2 = case_when(
    ! Phylum %in% names(colors.tax2) & str_detect(Phylum, "Unassigned") ~ "Unassigned",
    ! Phylum %in% names(colors.tax2) & !str_detect(Kingdom, "d: Bacteria") ~ "Other: Domains",
    ! Phylum %in% names(colors.tax2) & str_detect(Kingdom, "d: Bacteria") ~ "Other: Bacteria",
    Phylum %in% names(colors.tax2) ~ Phylum)) %>%
  filter(Phylum2 != "Unassigned") %>% 
  mutate(Phylum2 = factor(Phylum2, names(colors.tax2)))

df.msl.raw <- 
  lapply(ls.msl, bind_rows) %>% bind_rows(.) %>% 
  mutate(comp = factor(comp, levels = unique(comp))) %>% 
  mutate(enrich_group = factor(enrich_group, levels = unique(c(levels(tb.metad$Ethnicity), levels(tb.metad$Group_tribe), "Others")))) %>% 
  mutate(rank = factor(rank, levels = ranks)) %>% 
  merge(., tb.tax.ann, "feature", all.x = T) %>% 
  select(rank, Kingdom:Phylum2, feature, comp, enrich_group, coef:N.not.zero) %>% 
  arrange(rank, comp, enrich_group, -abs(coef))

df.msl.filt <-
  df.msl.raw %>% 
  filter(qval < 0.05 & abs(coef) > 1) %>% 
  filter(enrich_group != "Others") %>% 
  filter(!str_detect(feature, " Un.\\)$"))

df.msl <- list("Raw" = df.msl.raw, "Filtered" = df.msl.filt)

openxlsx::write.xlsx(x = df.msl, file = paste0(path.tb.dir, "/diff_abund/maaslin.xlsx"), rowNames = F)


### Graph: Belgium vs. Yanomami pop --------------------------------------------


tmp.comps <- c("Belgium (n=39)|Bicho-Açu (n=31)", 
               "Belgium (n=39)|Curuá (n=20)", 
               "Belgium (n=39)|Xamakorona (n=27)")

tmp.rank <- "Genus"

tmp.msl.features <-
  df.msl.filt %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(rank == tmp.rank) %>% 
  pull(feature) %>% 
  unique()

tmp.msl.features <- 
  df.msl.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(rank == tmp.rank) %>% 
  filter(feature %in% tmp.msl.features) %>% 
  group_by(across(rank:feature)) %>% 
  summarize(coef = mean(coef), .groups = "drop") %>% 
  arrange(-abs(coef)) %>% 
  slice_head(n = 50) %>% 
  arrange(coef) %>% 
  pull(feature)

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

tmp.tb.msl.gg <- 
  df.msl.raw %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(rank == tmp.rank) %>% 
  filter(feature %in% tmp.msl.features) %>% 
  mutate(enrich_group2 = ifelse(qval < .05, 
                                paste0(str_remove(comp, "^.*\\|"),"; q-value < 0.05"), 
                                paste0(str_remove(comp, "^.*\\|"),"; q-value ≥ 0.05"))) %>% 
  mutate(feature = str_remove(feature, "^.*: ")) %>% 
  mutate(feature = factor(feature, levels = str_remove(tmp.msl.features, "^.*: "))) %>% 
  arrange(feature)

# annotation bar
tmp.gg.msl.1 <- 
  ggplot(tmp.tb.msl.gg, aes(x = 1, y = feature, fill = Phylum2)) +
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.tax2) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8, face = "italic"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.msl.1

# heatmap
tmp.ps.tss <- 
  ls.glom.ps.filt[[tmp.rank]] %>% 
  phyloseq_standardize_otu_abundance(physeq = ., method = 'total')

tmp.dt.mean <-
  merge(tax_table(tmp.ps.tss), otu_table(tmp.ps.tss), by = "row.names", all = T) %>% 
  select(feature = any_of(tmp.rank), any_of(tb.metad$sample_id)) %>%
  column_to_rownames("feature") %>% 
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
  filter(feature %in% tmp.msl.features) %>% 
  mutate(feature = factor(str_remove(feature, "^.*: "), levels = levels(tmp.tb.msl.gg$feature)))

tmp.gg.msl.2 <- 
  ggplot(data = tmp.tb.clr, mapping = aes(x = Group_tribe, y = feature, fill = round(groupwise_zscore, 3))) +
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
        plot.margin = unit(c(0, .25, 0, .25), 'cm')); tmp.gg.msl.2

# main plot
tmp.gg.msl.3 <-
  ggplot(tmp.tb.msl.gg, aes(x = coef, y = feature, color = enrich_group2, fill = enrich_group2)) + 
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_errorbar(aes(xmin = coef - stderr, xmax = coef + stderr), 
                color = "black", width = .25, linewidth = .25, position = position_dodge(.9)) + 
  geom_bar(position = position_dodge(), stat = "identity", width = .75, color = "black", linewidth = .15) +
  geom_vline(xintercept = 0, color = "gray10", linetype = "solid", linewidth = .25) +
  scale_x_continuous(expand = expansion(mult = c(0.025, 0.025)), 
                     limits = ~ c(-1, 1) * max(abs(tmp.tb.msl.gg$coef)+abs(tmp.tb.msl.gg$stderr), na.rm = T)) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  scale_fill_manual(values = c(tmp.colors)) +  
  scale_color_manual(values = c(tmp.colors)) +  
  xlab("<br>MaAsLin (β) coefficient") + 
  my.theme.2 +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.msl.3

# prevalence
tmp.tb.msl.prev <- 
  ls.glom.tb.filt[[tmp.rank]] %>% 
  select(feature = tmp.rank, any_of(tb.metad$sample_id)) %>% 
  filter(feature %in% tmp.msl.features) %>% 
  mutate(across(where(is.numeric), ~ifelse(. > 0, 1, 0))) %>% 
  pivot_longer(cols = tb.metad$sample_id, names_to = "sample_id", values_to = "value") %>% 
  merge(tb.metad, .) %>% 
  group_by(Group, Group_tribe, feature) %>% 
  summarize(value = sum(value, na.rm = T), n = n(), .groups = "drop") %>% 
  mutate(perc = value/n) %>% 
  mutate(feature = factor(str_remove(feature, "^.*: "), levels = levels(tmp.tb.msl.gg$feature))) 

tmp.gg.msl.4 <- 
  ggplot(tmp.tb.msl.prev, aes(x = feature, y = perc, color = Group, group = Group)) + 
  facet_grid(. ~ Group) +
  ggstats::geom_stripped_cols(color = NA) +
  geom_tile(aes(width = 0.9, height = 0), color = "#00000000", fill = "#00000000", size = .35) +
  geom_bar(aes(fill = Group), position = position_dodge(), stat = "identity", width = .75, color = "black", linewidth = .15) +
  geom_hline(yintercept = .5, color = "gray10", linetype = "dashed", linewidth = .25) +
  #geom_line() + 
  #geom_point(aes(fill = Group), color = "white", shape = 21, size = 2.25, alpha = 1) +
  coord_flip() + 
  scale_fill_manual(name = "", values = unname(colors.gt)) +  
  scale_color_manual(name = "", values = unname(colors.gt)) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1)), 
                     breaks = c(0, .5, 1),
                     labels = scales::percent_format(suffix = "")) + 
  scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) +
  ylab("<br>Prevalence (%)") + 
  my.theme.2 +
  theme(panel.spacing = unit(.25, "lines")) + 
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = unit(c(0, .25, 0, .25), 'cm')); tmp.gg.msl.4

tmp.gg.msl.1 +
  tmp.gg.msl.2 + 
  tmp.gg.msl.3 + 
  tmp.gg.msl.4 + 
  plot_layout(nrow = 1, widths = c(1.5, 13.5, 27.5, 57.5))


{
  png(filename = paste0(path.fg.dir, "/diff_abund/maaslin-panel-a.png"), width = 5000 * 1.75, height = 5000 * 2.25, units = "px", res = 1200, type = "cairo")
  
  print(tmp.gg.msl.1 +
          tmp.gg.msl.2 + 
          tmp.gg.msl.3 + 
          tmp.gg.msl.4 + 
          plot_layout(nrow = 1, widths = c(1.5, 12, 28.25, 58.25)))
  
  dev.off()
  }

tmp.tb.msl.prev %>% 
  select(feature, Group_tribe, perc) %>% 
  pivot_wider(names_from = "Group_tribe", values_from = "perc") -> tmp.tb.msl.prev2; tmp.tb.msl.prev2

openxlsx::write.xlsx(x = tmp.tb.msl.prev2, file = paste0(path.tb.dir, "/diff_abund/maaslin-prev.xlsx"), rowNames = F)


rm(list = ls(pattern = "[.]?tmp[.]?"))


### Graph: Yanomami vs. Yanomami -----------------------------------------------


tmp.comps <- c("Bicho-Açu (n=31)|Curuá (n=20)", 
               "Bicho-Açu (n=31)|Xamakorona (n=27)", 
               "Curuá (n=20)|Xamakorona (n=27)")

tmp.rank <- "Genus"

tmp.df.msl.filt.mult <- 
  df.msl.filt %>% 
  filter(comp %in% tmp.comps) %>% 
  filter(rank == tmp.rank) %>% 
  arrange(comp, coef) %>% 
  mutate(feature = make.unique(feature, "#") %>% str_remove(., "^.*: ")) %>% 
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
  mutate(comp2 = factor(comp2, unique(comp2))); tmp.df.msl.filt.mult


# annotation bar
tmp.gg.msl.1 <- 
  ggplot(tmp.df.msl.filt.mult, aes(x = 1, y = feature, fill = Phylum2)) +  
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1, axes = "all") +
  
  geom_tile(aes(width = 0.9, height = 0.9), color = "white", size = .35) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01)), labels = function(x) str_remove(x, "#.*$")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(name = "", values = colors.tax2) +  
  my.theme.2 + 
  theme(panel.border = element_rect(colour = "#00000000", fill = NA),
        
        strip.text = element_markdown(color = "#00000000"),
        strip.background = element_rect(fill = "#00000000", color = "#00000000"),
        
        axis.line.y = element_line(color = "#00000000"),
        axis.line.x = element_line(color = "#00000000"),
        
        axis.text.y = element_markdown(size = 8, face = "italic"),
        axis.text.x = element_markdown(color = "#00000000"),
        axis.ticks.x = element_line(color = "#00000000"),
        
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0.1, 0, 0), 'cm')); tmp.gg.msl.1


tmp.gg.msl.2 <- 
  ggplot(tmp.df.msl.filt.mult, aes(x = coef, y = feature, color = enrich_group, fill = enrich_group)) + 
  facet_wrap(comp2 ~ .,  scales = "free_y", space = "free_y", ncol = 1, axes = "all") +
  ggstats::geom_stripped_rows(color = NA) +
  geom_tile(aes(width = 0, height = 0.9), color = "#00000000", fill = "#00000000", size = .35) +
  geom_errorbar(aes(xmin = coef - stderr, xmax = coef + stderr), 
                color = "black", width = .25, linewidth = .25, position = position_dodge(.9)) + 
  geom_bar(position = position_dodge(), stat = "identity", width = .75, color = "black", linewidth = .15) +
  geom_vline(xintercept = 0, color = "gray10", linetype = "solid", linewidth = .25) +
  scale_x_continuous(expand = expansion(mult = c(0.025, 0.025)), 
                     limits = ~ c(-1, 1) * max(abs(tmp.df.msl.filt.mult$coef)+abs(tmp.df.msl.filt.mult$stderr), na.rm = T)) +
  scale_y_discrete(expand = expansion(mult = c(0.01, 0.01)), labels = function(x) str_remove(x, "#.*$")) +
  scale_fill_manual(values = c(colors.gt)) +  
  scale_color_manual(values = c(colors.gt)) +  
  xlab("<br>MaAsLin (β) coefficient") + 
  my.theme.2 +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        
        panel.spacing.y = unit(.5, "lines"),
        
        plot.margin = unit(c(0, 0, 0, 0), 'cm')); tmp.gg.msl.2

tmp.gg.msl.1 + tmp.gg.msl.2 + plot_layout(nrow = 1, widths = c(5, 95))

{
  png(filename = paste0(path.fg.dir, "/diff_abund/maaslin-panel-b.png"), width = 5000 * .7, height = 5000 * 1.2, units = "px", res = 1200, type = "cairo")
  
  print(tmp.gg.msl.1 + tmp.gg.msl.2 + plot_layout(nrow = 1, widths = c(5, 95)))
  
  dev.off()
}

rm(list = ls(pattern = "[.]?tmp[.]?"))

save.image(paste0(path.wk.dir, "taxonomy-ecology_260807.RData"))


# End --------------------------------------------------------------------------

