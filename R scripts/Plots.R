
## Plots for bioenergetics model for foraging African penguins ##


pacman::p_load(dplyr, tidyr, #data manipulation
               ggplot2, ggdist) # data visualisation

conflicted::conflicts_prefer(dplyr::filter, stats::predict)

APD <- readRDS(file = paste0("~/PhD/Energetics model/APDmodelOutput.RDS")) %>%
  mutate(Model = "APD")
PES <- readRDS(file = paste0("~/PhD/Energetics model/PESmodelOutput.RDS"))%>%
  mutate(Model = "PES")
NDF <- readRDS(file = paste0("~/PhD/Energetics model/NDFmodelOutput.RDS"))%>%
  mutate(Model = "NDF")
base <- readRDS(file = paste0("~/PhD/Energetics model/basemodelOutput.RDS"))%>%
  mutate(Model = "Base") %>%
  mutate(Parameter = factor(Parameter, levels = c("NoChicks", "OneChick","TwoChicks"))) %>%
  group_by(Parameter, Model) %>%
  summarise(Median = median(value),
            Mean = mean(value),
            Min2.5 = hdi(value, credMass = 0.95)[1],
            Max97.5 = hdi(value, probs = 0.95)[2],
            Q25 = hdi(value, credMass = 0.5)[1],
            Q75 = hdi(value, credMass = 0.5)[2])

all <- readRDS(file = paste0("~/PhD/Energetics model/allmodelOutput.RDS"))%>%
  mutate(Model = "All")

df <- rbind(APD, PES, NDF, base, all) %>%
  mutate(Model = factor(Model, levels = c("All", "APD", "PES", "NDF", "Base")),
         Parameter = factor(Parameter, levels = c("NoChicks", "OneChick","TwoChicks")))

# Plot showing the distribution of net energy for the different models and for penguins producing no chicks, 1 chick, or two chicks
# thin lines represent 95% of data, thick lines = IQR, dots = median
pal <- c("#CB254B","#86C6B3", "#FFB37C") #
#fig <- 
ggplot() +
  geom_point(data = df, aes(x = Median, y = Model, col = Parameter), size = 4, position = position_dodge2(width = 1.5, reverse = TRUE)) +
  geom_linerange(data = df, aes(xmin = Q25, xmax = Q75, y = Model, col = Parameter), linewidth = 2, position = position_dodge2(width = 1.5, reverse = TRUE))+
  geom_linerange(data = df, aes(xmin = Min2.5, xmax = Max97.5, y = Model, col = Parameter), linewidth = 1, position = position_dodge2(width = 1.5, reverse = TRUE)) +
  #stat_halfeye(data = base, aes(x = value, y = Model, fill = Parameter, col = Parameter), alpha = 0.5, position = "dodgejust")+# .width = 0, point_colour = NA, 
  #facet_grid(~ Parameter) + 
  xlim(-10000,30000) +#)+
  geom_vline(xintercept = 0, col = "darkgrey", linetype = "dashed") +
  scale_fill_manual(values = pal) +
  scale_colour_manual(values = pal) +
  scale_y_discrete(labels = c('All', 'Sardine in diet','Forage dives','Encountering shoal', 'Base')) +
  xlab("Net energy (kJ)") +
  theme_classic() + 
  theme(text = element_text(size = 15),
        axis.ticks.y = element_blank()) +
  #scale_y_discrete(labels = c("")) + 
  ylab("") 
  

ggsave(fig, file = paste0("~/PhD/Conferences/PSG 2025/full.png"), width = 6, height = 6)
