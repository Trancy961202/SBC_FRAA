# 加载必要的包
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(patchwork)
library(readxl)
load("result0926.RData")
metal <- read_excel("merged_metal_metabolism_dataset_no_outlier.xlsx")
metal <- metal[, c(1, 28:31, 35, 32:34, 36)]
metal$ID <- paste("31-", metal$ID, sep = "")
mydata_best1 <- cbind(mydata_best, metal[match(rownames(mydata_best), metal$ID), -1])
food <- read_excel("yzazt_lqy.xlsx")
food <- food[, c(43, 2:3)]
colnames(food)[-1] <- c("milk", "egg")
mydata_best1 <- cbind(mydata_best1, food[match(rownames(mydata_best), food$ID), -1])

age<-read_excel("data/yqyzdc_zqlN.xlsx")
age<-age[,1:4]
age$yqyzdc_visdat <- sub("^(\\S+).*", "\\1", age$yqyzdc_visdat)
age$yqyzdc_visdat <- as.Date(age$yqyzdc_visdat)
age$yqyzdc_brthdat <- as.Date(age$yqyzdc_brthdat)
library(lubridate)
# 计算两个日期之间的间隔年数并向下取整
age$age_mon <- floor(interval(age$yqyzdc_brthdat , age$yqyzdc_visdat) / years(1))
mydata_best1<-cbind(mydata_best1,age[match(rownames(mydata_best1),age$ID),5])

fit<-lm(m24_bayley6~ folate_MOP0 * antibody_group + chsex_new + deltatime+type_new,data = mydata_best1)
summary(fit)
fit<-lm(m24_bayley4~ folate_MOP0 * antibody_group + chsex_new + deltatime+type_new,data = mydata_best1)
summary(fit)

# 定义函数：计算叶酸×抗体交互作用在不同分组中的效应
# 添加covariates参数以允许不同的协变量设置
calculate_interaction_effects <- function(data, group_var, outcome_var = "m24_bayley6", include_batch = TRUE) {
  
  group_levels <- unique(data[[group_var]])
  group_levels <- group_levels[!is.na(group_levels)]
  
  results <- map_dfr(group_levels, function(level) {
    # 筛选特定组的数据
    group_data <- data %>% filter(.data[[group_var]] == level)
    
    if (nrow(group_data) < 20) {  # 样本量太小时跳过
      return(data.frame(
        group = level,
        estimate = NA,
        std.error = NA,
        conf.low = NA,
        conf.high = NA,
        p.value = NA,
        n = nrow(group_data),
        outcome_var = outcome_var
      ))
    }
    
    # 根据是否包含batch构建不同的模型公式
    if (include_batch) {
      # 重金属模型：包含batch
      mod <- lm(as.formula(paste(outcome_var, "~ folate_MOP0 * antibody_group + chsex_new + deltatime + batch")), 
                data = group_data)
    } else {
      # 牛奶模型：不包含batch
      mod <- lm(as.formula(paste(outcome_var, "~ folate_MOP0 * antibody_group + chsex_new + deltatime")), 
                data = group_data)
    }
    
    # 提取交互项系数
    tidy_mod <- tidy(mod) %>% filter(term == "folate_MOP0:antibody_groupHigh")
    conf_int <- confint(mod) %>% as.data.frame() %>% filter(rownames(.) == "folate_MOP0:antibody_groupHigh")
    
    data.frame(
      group = level,
      estimate = tidy_mod$estimate,
      std.error = tidy_mod$std.error,
      conf.low = conf_int[1, 1],
      conf.high = conf_int[1, 2],
      p.value = tidy_mod$p.value,
      n = nrow(group_data),
      outcome_var = outcome_var
    )
  })
  
  return(results)
}

# 为重金属创建分组（使用40%/60%分位数）
create_metal_groups <- function(data, metal_var) {
  q40 <- quantile(data[[metal_var]], 0.4, na.rm = TRUE)
  q60 <- quantile(data[[metal_var]], 0.6, na.rm = TRUE)
  
  data[[paste0(metal_var, "_group")]] <- case_when(
    data[[metal_var]] <= q40 ~ paste0(metal_var, " Low"),
    data[[metal_var]] >= q60 ~ paste0(metal_var, " High"),
    TRUE ~ NA_character_
  )
  
  return(data)
}

# 为重金属数据创建分组
metals <- c("Cd", "Pb", "As", "Hg")
metal_data <- mydata_best1

for (metal in metals) {
  metal_data <- create_metal_groups(metal_data, metal)
}

# 为牛奶创建分组（使用固定标准）
metal_data$milk_group <- ifelse(metal_data$milk <= 2, "Milk Low", "Milk High")

# 计算所有分组的交互作用效应
all_interaction_results <- list()

# 重金属分组 - 使用 m24_bayley6，包含batch
for (metal in metals) {
  group_var <- paste0(metal, "_group")
  results <- calculate_interaction_effects(metal_data, group_var, "m24_bayley6", include_batch = TRUE)
  results$exposure_type <- "Heavy Metal"
  results$exposure <- metal
  all_interaction_results[[length(all_interaction_results) + 1]] <- results
}

# 牛奶分组 - 使用 m24_bayley4，不包含batch
milk_results <- calculate_interaction_effects(metal_data, "milk_group", "m24_bayley4", include_batch = FALSE)
milk_results$exposure_type <- "Diet"
milk_results$exposure <- "Milk"
all_interaction_results[[length(all_interaction_results) + 1]] <- milk_results

# 合并所有结果
interaction_df <- bind_rows(all_interaction_results) %>%
  filter(!is.na(estimate)) %>%
  mutate(
    # 创建排序变量，确保同一重金属的两组放在一起
    sort_order = case_when(
      group == "Cd Low" ~ 1,
      group == "Cd High" ~ 2,
      group == "Pb Low" ~ 3,
      group == "Pb High" ~ 4,
      group == "As Low" ~ 5,
      group == "As High" ~ 6,
      group == "Hg Low" ~ 7,
      group == "Hg High" ~ 8,
      group == "Milk Low" ~ 9,
      group == "Milk High" ~ 10,
      TRUE ~ 11
    ),
    group = factor(group, levels = c("Cd Low", "Cd High", "Pb Low", "Pb High", 
                                     "As Low", "As High", "Hg Low", "Hg High",
                                     "Milk Low", "Milk High")),
    exposure_type = factor(exposure_type),
    outcome_type = ifelse(outcome_var == "m24_bayley6", "Bayley-6", "Bayley-4"),
    significance = ifelse(p.value < 0.05, "p < 0.05", "p ≥ 0.05"),
    effect_direction = ifelse(estimate < 0, "Negative", "Positive"),
    # 标注模型类型
    model_type = ifelse(exposure_type == "Heavy Metal", "With batch", "Without batch")
  ) %>%
  arrange(sort_order)

# 创建森林图 - 展示交互作用效应
interaction_forest <- ggplot(interaction_df, aes(x = estimate, y = group)) +
  # 添加零点线
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  # 添加置信区间
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high, color = effect_direction),
    height = 0.2, alpha = 0.7, size = 1
  ) +
  # 添加点估计
  geom_point(
    aes(color = effect_direction, shape = significance, size = significance),
    alpha = 0.8
  ) +
  # 分面显示暴露类型和模型类型
  facet_grid(exposure_type + model_type ~ ., scales = "free_y", space = "free_y") +
  # 颜色和图形设置
  scale_color_manual(
    name = "Effect Direction",
    values = c("Negative" = "#DC143C", "Positive" = "#2E8B57"),
    labels = c("Negative" = "Negative Interaction", "Positive" = "Positive Interaction")
  ) +
  scale_shape_manual(
    name = "Significance",
    values = c("p < 0.05" = 16, "p ≥ 0.05" = 1)
  ) +
  scale_size_manual(
    name = "Significance",
    values = c("p < 0.05" = 4, "p ≥ 0.05" = 3)
  ) +
  # 标签和主题
  labs(
    title = "Forest Plot: Folate × Antibody Interaction Effects on Cognition",
    subtitle = "Negative values indicate antibodies attenuate folate benefits\nHeavy metals: Bayley-6 (with batch) | Milk: Bayley-4 (without batch)",
    x = "Folate × Antibody Interaction Effect (β)",
    y = "Exposure Groups",
    caption = "Error bars represent 95% confidence intervals. Groups sorted by metal type and exposure level."
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11),
    strip.text = element_text(face = "bold"),
    panel.spacing = unit(1, "lines"),
    axis.text.y = element_text(face = "bold")
  ) +
  # 在图中添加样本量标注
  geom_text(
    aes(x = max(interaction_df$conf.high, na.rm = TRUE) * 0.9, 
        label = paste0("n=", n)),
    size = 3, color = "black", hjust = 0
  ) +
  # 添加p值标注
  geom_text(
    aes(x = max(interaction_df$conf.high, na.rm = TRUE) * 0.7, 
        label = ifelse(p.value < 0.001, "p < 0.001", 
                       ifelse(p.value < 0.01, sprintf("p = %.3f", p.value),
                              sprintf("p = %.2f", p.value)))),
    size = 3, color = "darkblue", hjust = 0
  )

print(interaction_forest)

# 保存图形
ggsave("forest_plot_interaction_effects_updated.png", interaction_forest, width = 14, height = 10, dpi = 300)

# 创建更简洁的版本（按重金属和牛奶分开）
# 重金属交互作用
metal_interaction <- interaction_df %>% filter(exposure_type == "Heavy Metal")

p_metal_int <- ggplot(metal_interaction, aes(x = estimate, y = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high, color = effect_direction),
    height = 0.2, size = 1
  ) +
  geom_point(
    aes(color = effect_direction, shape = significance),
    size = 4
  ) +
  scale_color_manual(
    name = "Effect Direction",
    values = c("Negative" = "#DC143C", "Positive" = "#2E8B57")
  ) +
  scale_shape_manual(
    name = "Significance",
    values = c("p < 0.05" = 16, "p ≥ 0.05" = 1)
  ) +
  labs(
    title = "Heavy Metal Groups: Folate × Antibody Interaction (Bayley-6, with batch)",
    x = "Interaction Effect (β)",
    y = "Metal Exposure Groups"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold")
  ) +
  geom_text(
    aes(x = max(metal_interaction$conf.high, na.rm = TRUE) * 0.9, 
        label = paste0("n=", n)),
    size = 3, color = "black", hjust = 0
  )

# 牛奶交互作用
milk_interaction <- interaction_df %>% filter(exposure_type == "Diet")

p_milk_int <- ggplot(milk_interaction, aes(x = estimate, y = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high, color = effect_direction),
    height = 0.2, size = 1
  ) +
  geom_point(
    aes(color = effect_direction, shape = significance),
    size = 4
  ) +
  scale_color_manual(
    name = "Effect Direction",
    values = c("Negative" = "#DC143C", "Positive" = "#2E8B57")
  ) +
  scale_shape_manual(
    name = "Significance",
    values = c("p < 0.05" = 16, "p ≥ 0.05" = 1)
  ) +
  labs(
    title = "Milk Intake Groups: Folate × Antibody Interaction (Bayley-4, without batch)",
    x = "Interaction Effect (β)",
    y = "Milk Intake Groups"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold")
  ) +
  geom_text(
    aes(x = max(milk_interaction$conf.high, na.rm = TRUE) * 0.9, 
        label = paste0("n=", n)),
    size = 3, color = "black", hjust = 0
  )

# 组合图形
combined_interaction <- p_metal_int + p_milk_int +
  plot_annotation(
    title = "Folate × Antibody Interaction Effects on Cognitive Development",
    subtitle = "Negative interaction indicates antibodies reduce folate benefits",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold"),
      plot.subtitle = element_text(size = 12)
    )
  )

print(combined_interaction)
ggsave("combined_interaction_forest_updated.png", combined_interaction, width = 16, height = 8, dpi = 300)

# 输出统计摘要
cat("=== 交互作用效应统计摘要 ===\n")
interaction_summary <- interaction_df %>%
  group_by(exposure_type, model_type) %>%
  summarise(
    n_groups = n(),
    mean_interaction = mean(estimate, na.rm = TRUE),
    median_interaction = median(estimate, na.rm = TRUE),
    min_interaction = min(estimate, na.rm = TRUE),
    max_interaction = max(estimate, na.rm = TRUE),
    n_negative = sum(estimate < 0, na.rm = TRUE),
    n_positive = sum(estimate > 0, na.rm = TRUE),
    n_significant = sum(p.value < 0.05, na.rm = TRUE),
    .groups = 'drop'
  )

print(interaction_summary)

# 检查Cd特异性模式
cat("\n=== Cd特异性交互作用分析 ===\n")
cd_effects <- interaction_df %>%
  filter(grepl("Cd", group)) %>%
  select(group, estimate, p.value, n, significance)

print(cd_effects)

# 比较重金属间的交互作用强度
metal_comparison <- interaction_df %>%
  filter(exposure_type == "Heavy Metal") %>%
  group_by(exposure) %>%
  summarise(
    mean_effect = mean(estimate, na.rm = TRUE),
    min_effect = min(estimate, na.rm = TRUE),
    max_effect = max(estimate, na.rm = TRUE),
    n_significant = sum(p.value < 0.05, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(mean_effect)

print(metal_comparison)

# 创建模型信息表格
cat("\n=== 模型设置信息 ===\n")
model_info <- interaction_df %>%
  select(group, exposure_type, outcome_type, model_type, n) %>%
  distinct() %>%
  arrange(group)

print(model_info)

# 最终总结
cat("\n=== 分析总结 ===\n")
cat("1. 展示了叶酸 × 抗体交互作用对认知发展的影响\n")
cat("2. 负值表示抗体减弱了叶酸的益处\n")
cat("3. 重金属分析: Bayley-6 认知评分，包含 batch 协变量\n")
cat("4. 牛奶分析: Bayley-4 认知评分，不包含 batch 协变量\n")
cat("5. 分组按照重金属类型和暴露水平排序，确保同一金属的两组相邻\n")
cat("6. 模型设置已根据分析类型进行了适当调整\n")


















# 加载必要的包
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(patchwork)

# 为鸡蛋创建分组（使用固定标准）
metal_data$egg_group <- ifelse(metal_data$egg <= 2, "Egg Low", "Egg High")

# 计算鸡蛋组的交互作用效应 - 使用 m24_bayley4，不包含batch
egg_results <- calculate_interaction_effects(metal_data, "egg_group", "m24_bayley4", include_batch = FALSE)
egg_results$exposure_type <- "Diet"
egg_results$exposure <- "Egg"

# 准备鸡蛋数据用于绘图
egg_df <- egg_results %>%
  filter(!is.na(estimate)) %>%
  mutate(
    group = factor(group, levels = c("Egg Low", "Egg High")),
    significance = ifelse(p.value < 0.05, "p < 0.05", "p ≥ 0.05"),
    effect_direction = ifelse(estimate < 0, "Negative", "Positive"),
    model_type = "Without batch"
  )

# 创建鸡蛋专用森林图
egg_forest <- ggplot(egg_df, aes(x = estimate, y = group)) +
  # 0 参考线
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  
  # 置信区间（线变细）
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high, color = effect_direction),
                 height = 0.15, alpha = 0.7, size = 1) +
  
  # 点估计（点变小）
  geom_point(aes(color = effect_direction, shape = significance),
             size = 4, alpha = 0.8) +
  
  # 颜色与形状
  scale_color_manual(name = "Effect Direction",
                     values = c("Negative" = "#DC143C", "Positive" = "#2E8B57"),
                     labels = c("Negative" = "Negative Interaction",
                                "Positive" = "Positive Interaction")) +
  scale_shape_manual(name = "Significance",
                     values = c("p < 0.05" = 16, "p ≥ 0.05" = 1)) +
  
  # 标签（标题、轴标签字号缩小）
  labs(title = "Egg Intake: Folate × Antibody Interaction Effects on Cognitive Development",
       subtitle = "Negative values indicate antibodies attenuate folate benefits\nCognitive scores: Bayley-4 | Model: without batch adjustment",
       x = "Folate × Antibody Interaction Effect (β)",
       y = "Egg Intake Groups",
       caption = "Error bars represent 95% CI. Low intake: 0–2; High intake: 3–4") +
  
  theme_minimal(base_size = 12) +  # 基础字号由 14→12
  theme(
    legend.position = "top",
    legend.box = "vertical",
    legend.margin = margin(t = 0, r = 0, b = 6, l = 0),  # 图例间距缩小
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),  # 标题 16→14
    plot.subtitle = element_text(size = 10, hjust = 0.5),              # 副标题 12→10
    axis.text.y = element_text(face = "bold", size = 10),              # y 轴 12→10
    axis.text.x = element_text(size = 10),                             # x 轴 12→10
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  ) +
  
  # 标注字号统一缩小
  geom_text(aes(x = max(egg_df$conf.high, na.rm = TRUE) * 0.9, label = paste0("n = ", n)),
            size = 3, color = "black", hjust = 0, fontface = "bold") +  # 5→3
  
  geom_text(aes(x = max(egg_df$conf.high, na.rm = TRUE) * 0.7,
                label = ifelse(p.value < 0.001, "p < 0.001",
                               ifelse(p.value < 0.01, sprintf("p = %.3f", p.value),
                                      sprintf("p = %.3f", p.value)))),
            size = 3, color = "darkblue", hjust = 0, fontface = "bold") +  # 5→3
  
  geom_text(aes(x = max(egg_df$conf.high, na.rm = TRUE) * 0.5,
                label = sprintf("β = %.4f", estimate)),
            size = 3, color = "darkred", hjust = 0, fontface = "bold") +  # 5→3
  
  # 扩展空间适度减小
  expand_limits(x = max(egg_df$conf.high, na.rm = TRUE) * 1.15)  # 1.2→1.15
print(egg_forest)

# 保存鸡蛋专用图形
ggsave("egg_interaction_forest.png", egg_forest, width = 12, height = 8, dpi = 300)

# 创建鸡蛋效应的详细解释图
egg_detailed <- egg_df %>%
  mutate(
    folate_effect_low_ab = 0.01,  # 简化表示，实际应从模型中提取
    folate_effect_high_ab = folate_effect_low_ab + estimate
  )

# 创建箭头图显示抗体干扰效应
egg_arrow_plot <- ggplot(egg_detailed, aes(x = group)) +
  geom_col(aes(y = folate_effect_low_ab, fill = "Low Antibody"), alpha = 0.7, width = 0.4, 
           position = position_nudge(x = -0.2)) +
  geom_col(aes(y = folate_effect_high_ab, fill = "High Antibody"), alpha = 0.7, width = 0.4,
           position = position_nudge(x = 0.2)) +
  geom_segment(aes(x = as.numeric(factor(group)) - 0.2, 
                   xend = as.numeric(factor(group)) + 0.2,
                   y = folate_effect_low_ab, yend = folate_effect_high_ab),
               arrow = arrow(length = unit(0.2, "cm"), ends = "both", type = "closed"),
               color = "darkred", size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title = "Egg Intake Modulates Antibody Interference with Folate Benefits",
    subtitle = "Arrow direction and length show antibody interference effect\nLonger arrows = stronger interference",
    x = "Egg Intake Group",
    y = "Folate Effect on Cognitive Scores (示意)",
    fill = "Antibody Group"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.text.y = element_text(face = "bold")
  ) +
  scale_fill_manual(values = c("Low Antibody" = "#2E8B57", "High Antibody" = "#DC143C")) +
  # 添加统计显著性标注
  geom_text(data = egg_detailed, 
            aes(x = group, y = pmax(folate_effect_low_ab, folate_effect_high_ab) + 0.002,
                label = ifelse(significance == "p < 0.05", "*", "")),
            size = 12, color = "darkred", fontface = "bold") +
  # 添加交互作用系数标注
  geom_text(data = egg_detailed,
            aes(x = group, y = pmin(folate_effect_low_ab, folate_effect_high_ab) - 0.003,
                label = sprintf("Interaction: β = %.4f", estimate)),
            size = 5, color = "black")

print(egg_arrow_plot)
ggsave("egg_arrow_plot.png", egg_arrow_plot, width = 10, height = 8, dpi = 300)

# 创建鸡蛋与牛奶的对比图
# 首先获取牛奶结果用于对比
milk_comparison <- milk_results %>%
  filter(!is.na(estimate)) %>%
  mutate(
    group = factor(group, levels = c("Milk Low", "Milk High")),
    significance = ifelse(p.value < 0.05, "p < 0.05", "p ≥ 0.05"),
    effect_direction = ifelse(estimate < 0, "Negative", "Positive"),
    food_type = "Milk"
  )

egg_comparison <- egg_df %>%
  mutate(food_type = "Egg")

diet_comparison <- bind_rows(milk_comparison, egg_comparison) %>%
  mutate(
    food_type = factor(food_type, levels = c("Milk", "Egg")),
    group = factor(group)
  )

# 创建饮食对比图
diet_comparison_plot <- ggplot(diet_comparison, aes(x = estimate, y = group, color = effect_direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high),
    height = 0.2, size = 1
  ) +
  geom_point(aes(shape = significance), size = 4) +
  facet_grid(food_type ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(
    name = "Effect Direction",
    values = c("Negative" = "#DC143C", "Positive" = "#2E8B57")
  ) +
  scale_shape_manual(
    name = "Significance",
    values = c("p < 0.05" = 16, "p ≥ 0.05" = 1)
  ) +
  labs(
    title = "Comparison of Folate × Antibody Interaction Effects by Dietary Intake",
    subtitle = "Milk and Egg intake groups (Bayley-4 cognitive scores, without batch)",
    x = "Folate × Antibody Interaction Effect (β)",
    y = "Diet Intake Groups"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14),
    strip.text = element_text(face = "bold")
  ) +
  geom_text(
    aes(x = max(diet_comparison$conf.high, na.rm = TRUE) * 0.9, 
        label = paste0("n=", n)),
    size = 3, color = "black", hjust = 0
  )

print(diet_comparison_plot)
ggsave("diet_comparison_plot.png", diet_comparison_plot, width = 10, height = 8, dpi = 300)

# 输出鸡蛋分析的统计摘要
cat("=== 鸡蛋交互作用效应统计摘要 ===\n")
egg_summary <- egg_df %>%
  select(group, estimate, std.error, conf.low, conf.high, p.value, n, significance) %>%
  mutate(
    effect_size = abs(estimate),
    interpretation = case_when(
      estimate < 0 & significance == "p < 0.05" ~ "Significant negative interaction",
      estimate < 0 ~ "Negative interaction (non-significant)",
      estimate > 0 & significance == "p < 0.05" ~ "Significant positive interaction",
      estimate > 0 ~ "Positive interaction (non-significant)",
      TRUE ~ "No interaction"
    )
  )

print(egg_summary)

# 鸡蛋特异性结论
cat("\n=== 鸡蛋特异性分析结论 ===\n")

egg_low <- egg_df %>% filter(group == "Egg Low")
egg_high <- egg_df %>% filter(group == "Egg High")

cat(sprintf("鸡蛋低摄入组交互作用: β = %.4f, p = %.4f, 显著 = %s\n",
            egg_low$estimate, egg_low$p.value, egg_low$significance == "p < 0.05"))
cat(sprintf("鸡蛋高摄入组交互作用: β = %.4f, p = %.4f, 显著 = %s\n",
            egg_high$estimate, egg_high$p.value, egg_high$significance == "p < 0.05"))

if (egg_high$significance == "p < 0.05" && !egg_low$significance == "p < 0.05") {
  cat("→ 特异性调节: 抗体干扰效应仅在鸡蛋高摄入组显著\n")
} else if (egg_high$significance == "p < 0.05" && egg_low$significance == "p < 0.05") {
  cat("→ 普遍干扰: 抗体干扰在鸡蛋高低摄入组均显著\n")
} else if (!egg_high$significance == "p < 0.05" && egg_low$significance == "p < 0.05") {
  cat("→ 反向调节: 抗体干扰仅在鸡蛋低摄入组显著\n")
} else {
  cat("→ 无显著调节: 在鸡蛋摄入组中未发现显著的抗体干扰\n")
}

# 检查交互作用的方向和强度
if (egg_high$estimate < 0 && egg_high$significance == "p < 0.05") {
  cat("→ 高鸡蛋摄入增强抗体干扰: 抗体更显著地减弱叶酸益处\n")
} else if (egg_high$estimate > 0 && egg_high$significance == "p < 0.05") {
  cat("→ 高鸡蛋摄入减弱抗体干扰: 抗体对叶酸益处的干扰减小\n")
}

# 创建最终报告
cat("\n=== 鸡蛋分析最终报告 ===\n")
cat("分析设置:\n")
cat("- 认知变量: m24_bayley4 (Bayley-4)\n")
cat("- 分组标准: 0-2分 = 低摄入, 3-4分 = 高摄入\n")
cat("- 模型协变量: folate_MOP0 * antibody_group + chsex_new + deltatime\n")
cat("- 样本量: 低摄入组 n =", egg_low$n, ", 高摄入组 n =", egg_high$n, "\n")
cat("主要发现:\n")
cat("- 交互作用效应大小范围:", sprintf("%.4f 到 %.4f", min(egg_df$estimate), max(egg_df$estimate)), "\n")
cat("- 显著组数量:", sum(egg_df$significance == "p < 0.05"), "/", nrow(egg_df), "\n")
cat("- 负向交互作用组数量:", sum(egg_df$effect_direction == "Negative"), "/", nrow(egg_df), "\n")