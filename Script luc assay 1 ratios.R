setwd("C:/Users/Gebruiker/Documents/PPH SLA")

split_luc_data <- read.table(
  file="split_luc_LBD16.txt",
  header = FALSE,
  sep = "\t"
)

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

colnames(split_luc_data)[1] <- "Row"


colnames(split_luc_data)[2:13] <- as.character(1:12)

split_luc_data <- split_luc_data[, colSums(!is.na(split_luc_data)) > 0]

split_luc_data <- subset(split_luc_data, select = -V14)


data_long <- split_luc_data %>%
  pivot_longer(cols = -Row, names_to = "Column", values_to = "Value") %>%
  mutate(Well = paste0(Row, Column))

data_long <- data_long %>%
  filter(!Row %in% c("G", "H")) %>%
  mutate(Value = suppressWarnings(as.numeric(Value))) %>%  
  filter(!is.na(Value))  

data_long_log <- data_long %>%
  mutate(Value_log = log10(Value))

data_long_log <- data_long_log %>%
  mutate(Column = as.character(Column))


pos_ctrl_cols <- c("1", "5", "9")

pos_median <- data_long_log %>%
  filter(Column %in% pos_ctrl_cols) %>%
  summarise(median_pos = median(Value_log, na.rm = TRUE)) %>%
  pull(median_pos)



data_norm <- data_long_log %>% mutate(Norm_value = Value_log - pos_median)

summary_stats <- data_norm %>%
  group_by(Row) %>%
  summarise(
    mean_norm = mean(Norm_value, na.rm = TRUE),
    sd_norm   = sd(Norm_value, na.rm = TRUE),
    n         = n()
  )

print(summary_stats)

group_map <- data.frame(
  Column = as.character(1:12),
  Group = c(
    "nLUC_LBD16-cLUC_LBD16",   
    "nLUC_LBD16-cLUC_ZAT6",   
    "nLUC_LBD16-cLUC_LBD14",     
    "nLUC_LBD14-cLUC_LBD16",     
    "nLUC_LBD16-cLUC_LBD16",   
    "nLUC_LBD16-cLUC_ZAT6",   
    "nLUC_LBD16-cLUC_ARF7",    
    "nLUC_ARF7-cLUC_LBD16",    
    "nLUC_LBD16-cLUC_LBD16",   
    "nLUC_LBD16-cLUC_ZAT6",   
    "nLUC_LBD16-cLUC_ARF8",     
    "nLUC_SWI3B-cLUC_LBD16"      
  )
)

data_grouped <- data_norm %>%
  mutate(Column = as.character(Column)) %>%
  left_join(group_map, by = "Column")


data_grouped <- data_grouped %>%  
  mutate(
    Column = as.integer(Column),
    row_index   = match(Row, LETTERS) - 1,           
    leaf_in_row = ceiling(Column / 4),              
    leaf_number = row_index * 3 + leaf_in_row,       
    leaf_id     = paste0("Leaf ", leaf_number)
  ) %>%
  select(-row_index, -leaf_in_row, -leaf_number)


lighter_wells <- c("A1", "A2", "A3", "A4", "A9", "A10", "A11", "A12", "B9", "B10", "B11", "B12", "C5", "C6", "C7", "C8", "C9", "C10", "C11", "C12", "D9", "D10", "D11", "D12", "E6", "E9", "E10", "E11", "E12", "F5", "F9", "F10", "F11", "F12") 

data_grouped <- data_grouped %>%
  mutate(LeafColor = ifelse(Well %in% lighter_wells, "Light", "Dark"))


data_grouped <- data_grouped %>%
  mutate(
    Column = as.integer(Column),
    Value  = as.numeric(Value)
  )

pos_ref <- data_grouped %>%
  filter(Group == "nLUC_LBD16-cLUC_LBD16") %>%
  select(leaf_id, LeafColor, Group, pos_value = Value)

neg_ref <- data_grouped %>%
  filter(Group == "nLUC_LBD16-cLUC_ZAT6") %>%
  select(leaf_id, LeafColor, Group, neg_value = Value)


data_with_pos <- data_grouped %>%
  left_join(pos_ref %>% select(leaf_id, pos_value), by = "leaf_id")  

pos_per_leaf <- data_with_pos %>% 
  filter(Group == "nLUC_LBD16-cLUC_LBD16") %>%  
  select(leaf_id, pos_value = Value)

data_norm <- data_with_pos %>% left_join(pos_per_leaf, by = "leaf_id")

test_vs_pos_per_well <- data_norm %>% 
  filter(!Group %in% c("nLUC_LBD16-cLUC_LBD16", "nLUC_LBD16-cLUC_ZAT6")) %>% 
  mutate( ratio_test_vs_pos = Value / pos_value.y) %>% 
  select(leaf_id, LeafColor, Row, Column, Well, Group, Value, pos_value.y, ratio_test_vs_pos)


test_vs_pos_per_well <- test_vs_pos_per_well %>%
  mutate(leaf_id = factor(leaf_id, levels = leaf_levels))


test_vs_pos_per_well <- test_vs_pos_per_well %>%
  arrange(leaf_id, desc(ratio_test_vs_pos)) %>%
  mutate(
    Leaf_Group = factor(LeafColor, levels = unique(LeafColor))
  )


ggplot(test_vs_pos_per_well, aes(x = leaf_id, y = ratio_test_vs_pos, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(
    title = "Protein–Protein Interaction Ratios vs Positive Control (per leaf)",
    x = "Leaf number",
    y = "Ratio relative to Positive Control",
    fill = "Interaction Pair"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold")
  )

desired_group_order <- c(
  "nLUC_LBD16-cLUC_LBD14", 
  "nLUC_LBD14-cLUC_LBD16",
  "nLUC_LBD16-cLUC_ARF7",
  "nLUC_ARF7-cLUC_LBD16",
  "nLUC_LBD16-cLUC_ARF8",
  "nLUC_SWI3B-cLUC_LBD16" ) 

test_vs_pos_per_well <- test_vs_pos_per_well %>%
  mutate(Group = factor(Group, levels = desired_group_order))

test_vs_pos_per_well <- test_vs_pos_per_well %>%
  filter(!leaf_id %in% c("Leaf 17"))

leaf_partner_map <- tibble::tibble( 
  leaf_id = c("Leaf 1", "Leaf 2", "Leaf 3", "Leaf 4", "Leaf 5", "Leaf 6", "Leaf 7", "Leaf 8", "Leaf 9", "Leaf 10", "Leaf 11", "Leaf 12", "Leaf 13", "Leaf 14", "Leaf 15", "Leaf 16", "Leaf 18"), 
  partner = c("LBD14", "ARF7", "ARF8/SWI3B", "LBD14", "ARF7", "ARF8/SWI3B", "LBD14", "ARF7", "ARF8/SWI3B", "LBD14", "ARF7", "ARF8/SWI3B", "LBD14", "ARF7", "ARF8/SWI3B", "LBD14", "ARF8/SWI3B") )


test_vs_pos_per_well <- test_vs_pos_per_well %>% left_join(leaf_partner_map, by = "leaf_id")



ggplot(test_vs_pos_per_well, 
       aes(x = leaf_id, y = ratio_test_vs_pos, fill = Group)) + 
  geom_col(position = position_dodge(width = 0.8)) + 
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") + 
  scale_x_discrete( limits = leaf_partner_map$leaf_id, labels = leaf_partner_map$partner ) + 
  labs( title = "Protein–Protein Interaction Ratios vs Positive Control (per leaf)", 
        x = "Interaction Partner", 
        y = "Ratio relative to Positive Control", 
        fill = "Interaction Pair" ) + 
  theme_bw() + theme( axis.text.x = element_text(angle = 45, hjust = 1), 
                      plot.title = element_text(face = "bold") )









