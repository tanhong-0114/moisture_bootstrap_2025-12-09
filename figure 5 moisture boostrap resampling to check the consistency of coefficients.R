# ==============================================================================
# A. 資料載入與前處理 (保留您的原始碼)
# ==============================================================================

# 載入必要的套件
library(tidyverse)
library(readxl)
library(boot)
library(ggplot2)
library(dplyr)
library(rstatix)
library(car)
library(emmeans)
library(cowplot)
library(rlang) # 確保載入 rlang 以便在函式中使用 !!sym()

# Load needed raw data
aphid_soil_microclimate_data_clean_for_model <- read_excel("C:/Users/hp/Desktop/aphid soil paper/pest_microclimate_data_2024_spring_and_fall.xlsx")

enemy <- read_excel("C:/Users/hp/Desktop/enemy_df.xlsx", sheet = "final")

enemy_reduced <- enemy%>%
  select(Date, `growing season`, block, plot, enemy_abundance)


df_new <- aphid_soil_microclimate_data_clean_for_model %>%
  left_join(enemy_reduced, by = c("Date", "growing season", "block", "plot"))

# Residuals - soybean growing stage
df_new$new_soybean_stage <- factor(df_new$new_soybean_stage, ordered = FALSE)
df_new$week <- factor(df_new$week, ordered = FALSE)
df_new$MAP <- factor(df_new$MAP, ordered = FALSE)


# 載入資料 (請確保這段程式碼在您的執行環境中是有效的)
# ... [您的資料載入與 df_new 建立程式碼] ...
# 假設您已經定義了 spring_2024 和 fall_2024
# spring_2024 <- "2024 spring"
# fall_2024 <- "2024 fall"

# 關鍵步驟：將控制變數轉換為 Factor (分類變數)
df_new$new_soybean_stage <- factor(df_new$new_soybean_stage, ordered = FALSE)
df_new$week <- factor(df_new$week, ordered = FALSE) # WAP
df_new$MAP <- factor(df_new$MAP, ordered = FALSE)    # MAP

# 準備分析用的資料框 (移除所有 NA 值，以確保 cor() 和 lm() 正常運作)
df_analysis <- df_new %>%
  select(aphid_abundance_log, week, MAP, `growing season`,
         daily_mean_soil_moisture, soil_moisture_lag, three_day_mean_soil_moisture, 
         five_day_mean_soil_moisture, seven_day_mean_soil_moisture) %>%
  drop_na() # 移除含有 NA 的列

df_analysis_spring <- df_analysis %>%
  filter (`growing season` == "2024 spring")

df_analysis_fall <- df_analysis %>%
  filter (`growing season` == "2024 fall")

# ==============================================================================
# B. 修正後的 Bootstrap 穩健性分析 (核心修正區塊)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. 修正後的計算相關係數函數 (統一為穩健版本，適用於 Combined 和 Seasons)
# ------------------------------------------------------------------------------

boot_cor_stats_mois_FIXED <- function(data, indices) {
  
  d_raw <- data[indices, ]
  
  mois_vars <- c("daily_mean_soil_moisture", 
                 "soil_moisture_lag", 
                 "three_day_mean_soil_moisture", 
                 "five_day_mean_soil_moisture", 
                 "seven_day_mean_soil_moisture")
  
  results <- numeric(15)
  
  # 關鍵修正：確保控制變數被視為因子，並只保留樣本中使用的水平
  d_raw$week_f <- droplevels(factor(d_raw$week)) 
  d_raw$MAP_f <- droplevels(factor(d_raw$MAP))
  
  # 迴圈計算 15 個統計量
  for (i in 1:length(mois_vars)) {
    var_name <- mois_vars[i]
    index_start <- (i - 1) * 3 + 1
    
    # 1. RAW Correlation (Index: 1, 4, 7, 10, 13)
    results[index_start] <- cor(d_raw$aphid_abundance_log, d_raw[[var_name]], use = "complete.obs")
    
    # 2. WAP Residual Correlation (t_wap, Index: 2, 5, 8, 11, 14)
    # 修正 1: 殘差和相關性都在同一個無 NA/Factor 子集上進行
    d_wap <- d_raw %>% 
      select(aphid_abundance_log, week_f, !!sym(var_name)) %>% 
      filter(complete.cases(.)) 
    
    if (nrow(d_wap) > 1) { 
      resid_aphid_wap <- residuals(lm(aphid_abundance_log ~ week_f, data = d_wap))
      resid_mois_wap <- residuals(lm(d_wap[[var_name]] ~ d_wap$week_f))
      results[index_start + 1] <- cor(resid_aphid_wap, resid_mois_wap) 
    } else { results[index_start + 1] <- NA }
    
    # 3. MAP Residual Correlation (t_map, Index: 3, 6, 9, 12, 15)
    # 修正 1: 殘差和相關性都在同一個無 NA/Factor 子集上進行
    d_map <- d_raw %>% 
      select(aphid_abundance_log, MAP_f, !!sym(var_name)) %>%
      filter(complete.cases(.)) 
    
    if (nrow(d_map) > 1) {
      resid_aphid_map <- residuals(lm(aphid_abundance_log ~ MAP_f, data = d_map))
      resid_mois_map <- residuals(lm(d_map[[var_name]] ~ d_map$MAP_f))
      results[index_start + 2] <- cor(resid_aphid_map, resid_mois_map) 
    } else { results[index_start + 2] <- NA }
  }
  
  return(results)
}

# ------------------------------------------------------------------------------
# 2. 執行 Combined Data 的 Bootstrap
# ------------------------------------------------------------------------------

R_times <- 2000 
set.seed(42) 

boot_results_combined_moisture <- boot(
  data = df_analysis,             
  statistic = boot_cor_stats_mois_FIXED,
  R = R_times                   
)
ci_combined <- boot.ci(boot_results_combined_moisture, type = "bca") # 取得 CI

# ------------------------------------------------------------------------------
# 3. 提取 Bootstrap 結果到資料框 moisture_all_boot_df
# ------------------------------------------------------------------------------

extract_boot_ci_stats <- function(boot_obj, index, method, env_var) {
  original_t <- boot_obj$t0[index]
  ci_result <- boot.ci(boot_obj, type = "bca", index = index)
  ci_lower <- ci_result$bca[4]
  ci_upper <- ci_result$bca[5]
  data.frame(
    Analysis_Type = method,
    Environmental_Variable = env_var, 
    Correlation = original_t,
    CI_Lower = ci_lower,
    CI_Upper = ci_upper
  )
}

moisture_all_boot_df <- bind_rows(
  # Daily Soil Moisture (t1, t2, t3)
  extract_boot_ci_stats(boot_results_combined_moisture, 1, "log₁₀(Aphids +1)/m²", "Daily Mois."),
  extract_boot_ci_stats(boot_results_combined_moisture, 2, "log₁₀(Aphids +1)/m² ~ WAP", "Daily Mois.~ WAP"),
  extract_boot_ci_stats(boot_results_combined_moisture, 3, "log₁₀(Aphids +1)/m² ~ MAP", "Daily Mois.~ MAP" ),
  # ... [省略其他 4 個變數的 extract_boot_ci_stats 呼叫，結構與您提供的程式碼一致] ...
  
  # 變數 2: Prev. 1-day Soil Moisture (t4, t5, t6)
  extract_boot_ci_stats(boot_results_combined_moisture, 4, "log₁₀(Aphids +1)/m²", "Prev. 1-D Mois."),
  extract_boot_ci_stats(boot_results_combined_moisture, 5, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 1-D Mois.~ WAP"),
  extract_boot_ci_stats(boot_results_combined_moisture, 6, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 1-D Mois.~ MAP" ),
  
  # 變數 3: Prev. 3-day Soil Moisture (t7, t8, t9)
  extract_boot_ci_stats(boot_results_combined_moisture, 7, "log₁₀(Aphids +1)/m²", "Prev. 3-D Mois."),
  extract_boot_ci_stats(boot_results_combined_moisture, 8, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 3-D Mois.~ WAP"),
  extract_boot_ci_stats(boot_results_combined_moisture, 9, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 3-D Mois.~ MAP" ),
  
  # 變數 4: Prev. 5-day Soil Moisture (t10, t11, t12)
  extract_boot_ci_stats(boot_results_combined_moisture, 10, "log₁₀(Aphids +1)/m²", "Prev. 5-D Mois."),
  extract_boot_ci_stats(boot_results_combined_moisture, 11, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 5-D Mois.~ WAP"),
  extract_boot_ci_stats(boot_results_combined_moisture, 12, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 5-D Mois.~ MAP" ),
  
  # 變數 5: Prev. 7-day Soil Moisture (t13, t14, t15)
  extract_boot_ci_stats(boot_results_combined_moisture, 13, "log₁₀(Aphids +1)/m²", "Prev. 7-D Mois."),
  extract_boot_ci_stats(boot_results_combined_moisture, 14, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 7-D Mois.~ WAP"),
  extract_boot_ci_stats(boot_results_combined_moisture, 15, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 7-D Mois.~ MAP" )
)

# ------------------------------------------------------------------------------
# 4. 視覺化 Combined Forest Plot (圖例簡潔化)
# ------------------------------------------------------------------------------

# 定義 15 個水準的順序
# 定義 15 個水準的順序
desired_y_order_15 <- c(
  "Daily Mois.", "Daily Mois.~ WAP", "Daily Mois.~ MAP",
  "Prev. 1-D Mois.", "Prev. 1-D Mois.~ WAP", "Prev. 1-D Mois.~ MAP",
  "Prev. 3-D Mois.", "Prev. 3-D Mois.~ WAP", "Prev. 3-D Mois.~ MAP",
  "Prev. 5-D Mois.", "Prev. 5-D Mois.~ WAP", "Prev. 5-D Mois.~ MAP",
  "Prev. 7-D Mois.", "Prev. 7-D Mois.~ WAP", "Prev. 7-D Mois.~ MAP"
)

# 修正 3: 定義更簡潔/帶有換行的標籤
label_raw_comb <- expression(log[10](Aphids~+1)/m^2)
label_wap_comb <- expression(paste(log[10](Aphids~+1)/m^2, " ~ WAP")) 
label_map_comb <- expression(paste(log[10](Aphids~+1)/m^2, " ~ MAP")) 

# 設置 dodge_width
dodge_width <- 0.6 

moisture_all_boot_df$Analysis_Type <- factor(
  moisture_all_boot_df$Analysis_Type, 
  levels = c("log₁₀(Aphids +1)/m²", "log₁₀(Aphids +1)/m² ~ WAP","log₁₀(Aphids +1)/m² ~ MAP") 
)

# 關鍵修正: 移除 rev()，確保 X 軸順序與 desired_y_order_15 一致 (Daily 開始)
moisture_all_boot_df$Environmental_Variable <- factor(
  moisture_all_boot_df$Environmental_Variable,
  levels = desired_y_order_15 
)

forest_plot_moisture_CORRECTED <- ggplot(moisture_all_boot_df, 
                                         aes(x = Environmental_Variable, y = Correlation, 
                                             color = Analysis_Type)) +
  
  # 垂直誤差棒：使用 geom_errorbar, ymin, ymax
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), 
                width = 0.15, 
                position = position_dodge(width = dodge_width)) + 
  
  geom_point(position = position_dodge(width = dodge_width), size = 3) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  
  scale_color_manual(
    name = "", 
    values = c("log₁₀(Aphids +1)/m²" = "darkgreen", 
               "log₁₀(Aphids +1)/m² ~ WAP" = "darkblue", 
               "log₁₀(Aphids +1)/m² ~ MAP" = "darkred"),
    labels = c(label_raw_comb, label_wap_comb, label_map_comb) # 使用標籤
  ) +
  
  guides(
    color = guide_legend(keyheight = 1.0) # 增加高度以容納兩行文字
  ) +
  
  labs(
    title = "",
    x =  NULL,
    y = "Correlation Coefficient ± 95% BCa CI" 
  ) +
  theme_bw() + 
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8), 
    legend.text = element_text(face = "plain", size = 10),
    legend.title = element_blank(),
    legend.spacing.y = unit(0.2, 'cm'),
    legend.box.spacing = unit(0, 'cm'),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0)
  )

forest_plot_moisture_CORRECTED

# 儲存圖表
ggsave("Bootstrap_Correlation_Forest_Plot_Moisture_2025_10_28_FIXED.png", 
       plot = forest_plot_moisture_CORRECTED, 
       width = 18, height = 21, units = "cm", dpi = 300)

write.csv(moisture_all_boot_df, "moisture_all_boot_df.csv", row.names = FALSE)

# ==============================================================================
# C. Seasons 數據的 Bootstrap 與繪圖 (修正圖例垂直堆疊和換行)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. 執行 Seasons Data 的 Bootstrap (使用相同的修正後函數)
# ------------------------------------------------------------------------------

set.seed(42) # 保持一致

boot_results_spring_moisture <- boot(data = df_analysis_spring, 
                                     statistic = boot_cor_stats_mois_FIXED, 
                                     R = R_times)
boot_results_fall_moisture <- boot(data = df_analysis_fall, 
                                   statistic = boot_cor_stats_mois_FIXED, 
                                   R = R_times)

# ------------------------------------------------------------------------------
# 2. 重新建立包含季節的合併資料框 (moisture_all_boot_season_df)
# ------------------------------------------------------------------------------

extract_boot_ci_stats_season <- function(boot_obj, index, method, env_var, season) {
  original_t <- boot_obj$t0[index]
  ci_result <- boot.ci(boot_obj, type = "bca", index = index)
  ci_lower <- ci_result$bca[4]
  ci_upper <- ci_result$bca[5]
  data.frame(
    Analysis_Type = method,
    Environmental_Variable = env_var,
    Correlation = original_t,
    CI_Lower = ci_lower,
    CI_Upper = ci_upper,
    Season = season
  )
}

# 提取春季和秋季結果 (結構與您提供的程式碼一致)
# [使用您提供的 spring_df 和 fall_df 綁定邏輯]

spring_df <- bind_rows(
  # Daily
  extract_boot_ci_stats_season(boot_results_spring_moisture, 1, "log₁₀(Aphids +1)/m²", "Daily Mois.", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 2, "log₁₀(Aphids +1)/m² ~ WAP", "Daily Mois.~ WAP", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 3, "log₁₀(Aphids +1)/m² ~ MAP", "Daily Mois.~ MAP", "Spring"),
  # 1-D
  extract_boot_ci_stats_season(boot_results_spring_moisture, 4, "log₁₀(Aphids +1)/m²", "Prev. 1-D Mois.", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 5, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 1-D Mois.~ WAP", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 6, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 1-D Mois.~ MAP", "Spring"),
  # 3-D
  extract_boot_ci_stats_season(boot_results_spring_moisture, 7, "log₁₀(Aphids +1)/m²", "Prev. 3-D Mois.", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 8, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 3-D Mois.~ WAP", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 9, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 3-D Mois.~ MAP", "Spring"),
  # 5-D
  extract_boot_ci_stats_season(boot_results_spring_moisture, 10, "log₁₀(Aphids +1)/m²", "Prev. 5-D Mois.", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 11, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 5-D Mois.~ WAP", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 12, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 5-D Mois.~ MAP", "Spring"),
  # 7-D
  extract_boot_ci_stats_season(boot_results_spring_moisture, 13, "log₁₀(Aphids +1)/m²", "Prev. 7-D Mois.", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 14, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 7-D Mois.~ WAP", "Spring"),
  extract_boot_ci_stats_season(boot_results_spring_moisture, 15, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 7-D Mois.~ MAP", "Spring")
)

fall_df <- bind_rows(
  # Daily
  extract_boot_ci_stats_season(boot_results_fall_moisture, 1, "log₁₀(Aphids +1)/m²", "Daily Mois.", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 2, "log₁₀(Aphids +1)/m² ~ WAP", "Daily Mois.~ WAP", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 3, "log₁₀(Aphids +1)/m² ~ MAP", "Daily Mois.~ MAP", "Fall"),
  # 1-D
  extract_boot_ci_stats_season(boot_results_fall_moisture, 4, "log₁₀(Aphids +1)/m²", "Prev. 1-D Mois.", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 5, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 1-D Mois.~ WAP", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 6, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 1-D Mois.~ MAP", "Fall"),
  
  extract_boot_ci_stats_season(boot_results_fall_moisture, 7, "log₁₀(Aphids +1)/m²", "Prev. 3-D Mois.", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 8, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 3-D Mois.~ WAP", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 9, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 3-D Mois.~ MAP", "Fall"),
  
  extract_boot_ci_stats_season(boot_results_fall_moisture, 10, "log₁₀(Aphids +1)/m²", "Prev. 5-D Mois.", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 11, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 5-D Mois.~ WAP", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 12, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 5-D Mois.~ MAP", "Fall"),
  
  extract_boot_ci_stats_season(boot_results_fall_moisture, 13, "log₁₀(Aphids +1)/m²", "Prev. 7-D Mois.", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 14, "log₁₀(Aphids +1)/m² ~ WAP", "Prev. 7-D Mois.~ WAP", "Fall"),
  extract_boot_ci_stats_season(boot_results_fall_moisture, 15, "log₁₀(Aphids +1)/m² ~ MAP", "Prev. 7-D Mois.~ MAP", "Fall")
)

# 合併兩季數據
moisture_all_boot_season_df <- bind_rows(spring_df, fall_df)

write.csv(moisture_all_boot_season_df, "moisture_all_boot_season_df.csv", row.names = FALSE)
# ------------------------------------------------------------------------------
# 3. 繪製 Seasons Forest Plot (修正垂直堆疊和換行)
# ------------------------------------------------------------------------------

# 定義 15 個水準的順序
desired_y_order_15 <- c(
  "Daily Mois.", "Daily Mois.~ WAP", "Daily Mois.~ MAP",
  "Prev. 1-D Mois.", "Prev. 1-D Mois.~ WAP", "Prev. 1-D Mois.~ MAP",
  "Prev. 3-D Mois.", "Prev. 3-D Mois.~ WAP", "Prev. 3-D Mois.~ MAP",
  "Prev. 5-D Mois.", "Prev. 5-D Mois.~ WAP", "Prev. 5-D Mois.~ MAP",
  "Prev. 7-D Mois.", "Prev. 7-D Mois.~ WAP", "Prev. 7-D Mois.~ MAP"
)

# 1. Factors 和 X 軸排序 (關鍵修正：不反轉順序)
moisture_all_boot_season_df$Analysis_Type <- factor(
  moisture_all_boot_season_df$Analysis_Type, 
  levels = c("log₁₀(Aphids +1)/m²", "log₁₀(Aphids +1)/m² ~ WAP", "log₁₀(Aphids +1)/m² ~ MAP")
)
moisture_all_boot_season_df$Environmental_Variable <- factor(
  moisture_all_boot_season_df$Environmental_Variable,
  levels = desired_y_order_15 # 修正：移除 rev()，確保從 Daily 開始
)

# 修正 4: 定義帶有換行符號的圖例標籤 (確保數學符號正確)
label_raw_season_new <- expression(log[10](Aphids~+1)/m^2)
label_wap_season_new <- expression(paste(log[10](Aphids~+1)/m^2, " ~ WAP")) 
label_map_season_new <- expression(paste(log[10](Aphids~+1)/m^2, " ~ MAP")) 

dodge_width <- 0.6

# 修正數據框中的 Season 因子順序
moisture_all_boot_season_df <- moisture_all_boot_season_df %>%
  mutate(Season = factor(Season, levels = c("Spring", "Fall")))

moisture_forest_plot_season_CORRECTED <- ggplot(moisture_all_boot_season_df, 
                                                aes(x = Environmental_Variable, y = Correlation, 
                                                    color = Analysis_Type, 
                                                    shape = Season)) +
  
  # 垂直誤差棒：使用 geom_errorbar, ymin, ymax
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), 
                width = 0.15, 
                position = position_dodge(width = dodge_width)) + 
  
  geom_point(position = position_dodge(width = dodge_width), size = 3) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  
  # 設置形狀
  scale_shape_manual(values = c("Spring" = 19, "Fall" = 17), 
                     labels = c("Spring", "Fall")) +
  
  # 設置顏色
  scale_color_manual( 
    values = c("log₁₀(Aphids +1)/m²" = "darkgreen", 
               "log₁₀(Aphids +1)/m² ~ WAP" = "darkblue", 
               "log₁₀(Aphids +1)/m² ~ MAP" = "darkred"),
    labels = c(label_raw_season_new, label_wap_season_new, label_map_season_new)
  ) +
  
  guides(
    color = guide_legend(order = 1, keywidth = 0.5, keyheight = 1.0, title.position = "top"),
    shape = guide_legend(order = 2, keywidth = 0.5, keyheight = 1.0, title.position = "top")
  ) +
  
  labs(
    title = "",
    x = NULL,
    y = "Correlation Coefficient ± 95% BCa CI"
  ) +
  theme_bw() + 
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8), 
    legend.text = element_text(face = "plain", size = 10),
    legend.title = element_blank(),
    legend.spacing.y = unit(0.2, 'cm'),
    legend.box.spacing = unit(0, 'cm'),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0)
  )

moisture_forest_plot_season_CORRECTED

plot_moisture_bootstrap_forest_plot <- 
  plot_grid(
    forest_plot_moisture_CORRECTED,
    moisture_forest_plot_season_CORRECTED,
    ncol = 1,
    nrow = 2,
    widths = c(1, 1),
    heights = c(1, 1),
    labels =c("A","B")
  )

ggsave("plot_moisture_bootstrap_forest_plot_20251208.png", plot = plot_moisture_bootstrap_forest_plot, width = 18, height = 24, units = "cm", dpi = 300)+
  theme(plot.margin = margin(1, 1, 1, 1, "cm"))

# 儲存圖表
ggsave("Bootstrap_Correlation_Forest_Plot_Moisture_seasons_2025_10_29_FIXED.png", 
       plot = moisture_forest_plot_season_CORRECTED, 
       width = 18, height = 21, units = "cm", dpi = 300)


library(dplyr)
library(rlang) # for !!sym()

# 假設 df_analysis_spring 是您傳給 boot 函數的數據
data_set <- df_analysis_spring 

# 1. 確保 MAP 和 week 被視為因子
data_set$week_f <- droplevels(factor(data_set$week))
data_set$MAP_f <- droplevels(factor(data_set$MAP))

# 2. 選擇 Prev. 5-D Mois. (以它為例)
var_name <- "five_day_mean_soil_moisture"

# 3. 創建無 NA 的子集 d_map (雖然 df_analysis 應無 NA，但這是為了穩健)
d_map <- data_set %>% 
  select(aphid_abundance_log, MAP_f, !!sym(var_name)) %>% # 這裡需要 !!sym() 來處理變數名
  filter(complete.cases(.)) 

# 4. 在一致的子集上計算殘差
resid_aphid_map <- residuals(lm(aphid_abundance_log ~ MAP_f, data = d_map))
resid_mois_map <- residuals(lm(d_map[[var_name]] ~ d_map$MAP_f))

# 5. 計算正確的 Partial Correlation 係數
Correct_r_5D_Spring <- cor(resid_aphid_map, resid_mois_map)

print(Correct_r_5D_Spring)
# 這個值應該等於 boot_results_spring_moisture$t0[9] (0.26338)