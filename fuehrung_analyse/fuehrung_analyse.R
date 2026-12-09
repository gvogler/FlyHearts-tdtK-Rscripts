# Führungskompetenz-Analyse: Gesamtranking + Einzelanalyse (Dummy-Daten, Schulnoten 1-6)
library(tidyverse)

noten <- read_csv("fuehrung_analyse/fuehrung_dummy.csv", show_col_types = FALSE)
kriterien <- c("Kommunikation", "Entscheidungsfaehigkeit", "Teamfuehrung", "Konfliktloesung", "Mitwirkung")

# 1) Gesamtranking: Durchschnitt aufsteigend (1 = beste), Gleichstand -> kleinere schwächste Einzelnote
long <- noten |>
  pivot_longer(all_of(kriterien), names_to = "Kriterium", values_to = "Note") |>
  mutate(Kriterium = factor(Kriterium, levels = kriterien))

ranking <- long |>
  summarise(Durchschnitt = mean(Note), Schwaechste = max(Note), Beste = min(Note), .by = Person) |>
  arrange(Durchschnitt, Schwaechste, Person) |>
  mutate(Rang = row_number(),
         Leistungsgruppe = cut(Rang, breaks = c(0, 6, 12, 18, 24),
                               labels = c("Rang 1-6", "Rang 7-12", "Rang 13-18", "Rang 19-24"))) |>
  left_join(noten, by = "Person") |>
  dplyr::select(Rang, Person, Durchschnitt, all_of(kriterien), Beste, Schwaechste, Leistungsgruppe)

print(ranking, n = 24)

# 2) Einzelanalyse: Abweichung jeder Person vom Gruppenmittel je Kriterium
gruppenmittel <- long |> summarise(Gruppenmittel = mean(Note), .by = Kriterium)

einzel <- long |>
  left_join(gruppenmittel, by = "Kriterium") |>
  mutate(Abweichung = Note - Gruppenmittel,
         Bewertung = case_when(Abweichung <= -0.5 ~ "besser als Gruppe",
                               Abweichung >=  0.5 ~ "schwächer als Gruppe",
                               TRUE ~ "im Gruppenschnitt")) |>
  left_join(ranking |> dplyr::select(Person, Rang, Leistungsgruppe), by = "Person") |>
  arrange(Rang, Kriterium)

profil <- einzel |>
  summarise(Staerke = paste(Kriterium[Note == min(Note)], collapse = ", "),
            Entwicklungsfeld = paste(Kriterium[Note == max(Note)], collapse = ", "),
            .by = c(Rang, Person))
print(profil, n = 24)

# Plot A: Gesamtranking
ggplot(ranking, aes(x = reorder(Person, -Rang), y = 6 - Durchschnitt, fill = Leistungsgruppe)) +
  geom_col(alpha = 0.8, color = "grey30") +
  geom_text(aes(label = sprintf("%.2f", Durchschnitt)), hjust = -0.15, size = 3) +
  coord_flip(clip = "off") +
  theme_classic() +
  labs(x = NULL, y = "Leistung (6 - Ø Note; länger = besser)", fill = NULL,
       title = "Gesamtranking Führungskompetenz") +
  scale_fill_viridis_d(option = "plasma", end = 0.8)

# Plot B: Notenverteilung je Kriterium, getrennt nach Leistungsgruppe
ggplot(einzel, aes(x = Kriterium, y = Note, fill = Kriterium)) +
  # Main distribution
  geom_boxplot(outlier.shape = NA, alpha = 0.4, color = "grey30") +
  # Show individual persons
  geom_jitter(width = 0.15, height = 0.05, size = 2, shape = 21, alpha = 0.8) +
  # Trend line connecting the means of each criterion
  stat_summary(fun = mean, geom = "line", aes(group = 1), linewidth = 1, color = "darkred", linetype = "dashed") +
  facet_wrap(~Leistungsgruppe, scales = "free_y", ncol = 2) +
  scale_y_reverse(breaks = 1:6) +
  theme_classic() +
  labs(x = NULL, y = "Schulnote (1 = sehr gut)", title = "Führungskriterien nach Leistungsgruppe") +
  scale_fill_viridis_d(option = "plasma", end = 0.8) +
  theme(strip.text = element_text(face = "italic", size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
