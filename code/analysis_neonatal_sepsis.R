# =============================================================================
#  Intestinal carriage and neonatal sepsis due to ESBL- and carbapenemase-producing
#  Klebsiella pneumoniae and Escherichia coli in Douala, Cameroon
#  Analysis script: tables, figures and statistics reported in the article.
#
#  Input : data/neonatal_sepsis_douala_deidentified.xlsx  (de-identified study data)
#  Output: results/tableaux/ (tables, .csv/.docx) and results/figures/ (figures)
#
#  Usage : open R (or RStudio) in the ROOT FOLDER of this repository and run
#              source("code/analysis_neonatal_sepsis.R")
#          Written with R 4.3.3. Packages: readxl, dplyr, tidyr, stringr, purrr,
#          ggplot2, scales, patchwork, flextable, officer (installed automatically if missing).
#  Notes : comments and console messages are partly in French (working language of the team);
#          table and figure labels are in English. Odds ratios use Firth's penalised
#          logistic regression implemented in the function `firth()` below (no extra package).
# =============================================================================

FICHIER <- file.path("data", "neonatal_sepsis_douala_deidentified.xlsx")
SORTIE  <- "results"

pkgs <- c("readxl", "dplyr", "tidyr", "stringr", "purrr", "ggplot2", "scales", "patchwork", "flextable", "officer")
manq <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(manq)) install.packages(manq)
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(stringr)
  library(purrr); library(ggplot2); library(scales); library(patchwork)
})
dir.create(file.path(SORTIE, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(SORTIE, "tableaux"), recursive = TRUE, showWarnings = FALSE)

# ---- Outils ------------------------------------------------------------------
# Trouver une colonne par motif (évite les problèmes d'accents selon l'ordinateur)
col <- function(df, motif) {
  n <- names(df)[grepl(motif, names(df), ignore.case = TRUE)]
  if (length(n) == 0) stop("Colonne introuvable : ", motif)
  n[1]
}
# IC 95 % de Wilson pour une proportion k/n
wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  c0 <- (p + z^2 / (2 * n)) / d; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(est = p, low = pmax(0, c0 - h), high = pmin(1, c0 + h))
}
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
fisher2 <- function(k1, n1, k2, n2) fisher.test(matrix(c(k1, n1 - k1, k2, n2 - k2), 2))$p.value
prop_txt <- function(k, n) {
  w <- wilson(k, n)
  sprintf("%d/%d = %.1f%% (IC95 %.1f–%.1f)", k, n, 100 * w[1], 100 * w[2], 100 * w[3])
}
oui <- function(x) !is.na(x) & str_to_lower(str_trim(as.character(x))) == "oui"
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
date_excel <- function(x) {                       # numéros de série Excel ou texte
  x <- str_trim(as.character(x))
  x[x == "11/04/0206"] <- "11/04/2026"            # faute de frappe connue (K39s)
  out <- as.Date(num(x), origin = "1899-12-30")
  txt <- is.na(out) & grepl("/", x)
  out[txt] <- as.Date(x[txt], format = "%d/%m/%Y")
  iso8601 <- is.na(out) & grepl("^\\d{4}-\\d{2}-\\d{2}", x)
  out[iso8601] <- as.Date(substr(x[iso8601], 1, 10))
  out
}

# Palette (cohérente pour toutes les figures)
BLEU <- "#2a78d6"; ORANGE <- "#eb6834"; VERT <- "#1baf7a"; JAUNE <- "#eda100"
VIOLET <- "#4a3aa7"; ROUGE <- "#e34948"; GRIS <- "#a9a8a3"; ENCRE <- "#0b0b0b"; ENCRE2 <- "#52514e"
invisible(Sys.setlocale("LC_TIME", "C"))   # dates en anglais sur les figures
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
                  plot.caption = element_text(colour = ENCRE2, hjust = 0, size = 7.5),
                  plot.caption.position = "plot"))
sauver <- function(p, nom, w, h) ggsave(file.path(SORTIE, "figures", nom), p, width = w, height = h, dpi = 300, bg = "white")

# =============================================================================
# 1. READING THE DATA AND BUILDING THE TABLES
# =============================================================================
iso_raw <- read_excel(FICHIER, sheet = "Isolats")
names(iso_raw) <- str_trim(names(iso_raw))
genes_raw <- read_excel(FICHIER, sheet = "Genes")
quest_raw <- read_excel(FICHIER, sheet = "Questionnaire", col_types = "text", .name_repair = "unique_quiet")
eric_raw  <- read_excel(FICHIER, sheet = "ERIC", col_types = "text")

# ---- Isolates: one row per isolate (or per negative specimen) ----
genes <- genes_raw %>%
  select(ID_Isolat, NDM, VIM, KPC_gene = KPC, OXA48 = `OXA-48`, CTXM = `CTX-M`, TEM) %>%
  mutate(across(-ID_Isolat, num))

iso <- iso_raw %>%
  transmute(
    deces    = num(.data[[col(iso_raw, "^D.c.s")]]),
    ID_Patient = str_trim(ID_Patient),
    ID_Isolat, resultat = .data[[col(iso_raw, "^R.sultat")]],
    espece   = str_trim(Espece),
    sp       = case_when(str_detect(espece, "^Klebsiella pneumonia") ~ "Kp",
                         espece == "Escherichia coli" ~ "Ec",
                         is.na(espece) | espece == "" ~ NA_character_,
                         TRUE ~ "autre"),
    spec     = recode(str_trim(Prelevement), Sang = "sang", Selles = "selles"),
    age      = num(.data[[col(iso_raw, "^Age")]]),
    site     = str_trim(str_remove(Site_collecte, "Douala")),
    sexe     = Sexe, prise_atb = Prise_ATB,
    esbl     = oui(ESBL), kpcph = oui(KPC),
    across(c(AK, CN, CIP, SXT, CAZ, TOB, AMC, LEV, AMP, CTX, IMI, MRP, CFM), num)
  ) %>%
  left_join(genes, by = "ID_Isolat") %>%
  mutate(gene_teste = if_any(c(NDM, VIM, KPC_gene, OXA48), ~ !is.na(.x)),
         carba_gene = if_any(c(NDM, VIM, KPC_gene, OXA48), ~ .x %in% 1))
# Antibiogramme : 0 = sensible, 1 = résistant, 2 = sensible à forte posologie (SFP)

KE <- c("Kp", "Ec")

# ---- Patients : une ligne par nouveau-né prélevé ----
pat <- iso %>%
  group_by(ID_Patient) %>%
  summarise(
    site = first(site), age = suppressWarnings(max(age, na.rm = TRUE)), sexe = first(sexe),
    deces = max(deces, na.rm = TRUE),
    sang_fait   = any(spec == "sang"),
    sang_pos    = any(spec == "sang" & resultat == "Positif"),
    sang_autre  = any(spec == "sang" & sp %in% "autre"),
    sang_KE     = any(spec == "sang" & sp %in% KE),
    sang_Kp     = any(spec == "sang" & sp %in% "Kp"),
    sang_Ec     = any(spec == "sang" & sp %in% "Ec"),
    sang_esbl   = any(spec == "sang" & sp %in% KE & esbl),
    sang_kpc    = any(spec == "sang" & sp %in% KE & kpcph),
    sang_gene   = any(spec == "sang" & sp %in% KE & carba_gene),
    selles_fait = any(spec == "selles"),
    selles_KE   = any(spec == "selles" & sp %in% KE),
    selles_Kp   = any(spec == "selles" & sp %in% "Kp"),
    selles_Ec   = any(spec == "selles" & sp %in% "Ec"),
    selles_esbl = any(spec == "selles" & sp %in% KE & esbl),
    selles_kpc  = any(spec == "selles" & sp %in% KE & kpcph),
    selles_gene = any(spec == "selles" & sp %in% KE & carba_gene),
    .groups = "drop") %>%
  mutate(age = ifelse(is.finite(age), age, NA),
         debut = case_when(is.na(age) ~ "unknown", age <= 3 ~ "early-onset (≤3 d)", TRUE ~ "late-onset (>3 d)"),
         cat_sang = case_when(!sang_fait ~ "No blood culture",
                              sang_kpc   ~ "E. coli / K. pn., KPC+ (CHROMagar KPC)",
                              sang_KE    ~ "E. coli / K. pn., KPC−",
                              sang_autre ~ "Other organism (Pseudomonas, CoNS, Candida…)",
                              TRUE       ~ "Negative blood culture"))

# ---- Questionnaire ----
quest <- quest_raw %>% filter(if_any(everything(), ~ !is.na(.x)))
q <- quest %>%
  transmute(ID_Patient = str_trim(ID_Patient),
            deces_q  = num(.data[[col(quest, "^D.c.s$")]]),
            delai    = num(.data[[col(quest, "^Delai_admission")]]),   # days from admission to sampling (calendar dates are not shared)
            atb_emp  = .data[[col(quest, "antibiotiques pr.alablement")]],
            revenu   = .data[[col(quest, "^Revenu")]],
            quartier = .data[[col(quest, "^Quartier")]])
pat <- pat %>% left_join(q %>% group_by(ID_Patient) %>% slice_tail(n = 1) %>% ungroup(), by = "ID_Patient")

write.csv(pat, file.path(SORTIE, "tableaux", "table_patients.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# 2. DATA QUALITY CHECKS
# =============================================================================
qc <- list()
dup <- q %>% count(ID_Patient) %>% filter(n > 1)
if (nrow(dup)) qc$doublons <- paste("ID en double dans le questionnaire :", paste(dup$ID_Patient, collapse = ", "))
qc$sans_prelevement <- paste("Questionnaire sans prélèvement :", paste(setdiff(q$ID_Patient, pat$ID_Patient), collapse = ", "))
qc$sans_questionnaire <- paste("Prélèvement sans questionnaire :", paste(setdiff(pat$ID_Patient, q$ID_Patient), collapse = ", "))
if ("ID_Echantillon" %in% names(iso_raw)) {   # sample numbers are not part of the public workbook
  idswap <- iso_raw %>% filter(str_sub(ID_Echantillon, -5) != str_trim(ID_Patient))
  if (nrow(idswap)) qc$id_echantillon <- paste("ID_Echantillon ≠ ID_Patient :",
                                              paste(idswap$ID_Patient, "→", idswap$ID_Echantillon, collapse = "; "))
}
neg_avec_germe <- iso %>% filter(resultat == "Négatif" & !is.na(sp))
if (nrow(neg_avec_germe)) qc$negatif_avec_germe <- paste("Prélèvement « Négatif » avec un germe :", paste(neg_avec_germe$ID_Patient, collapse = ", "))
adm_apres <- pat %>% filter(!is.na(delai), delai < 0)
if (nrow(adm_apres)) qc$dates <- paste("Admission après le prélèvement :", paste(adm_apres$ID_Patient, collapse = ", "))
writeLines(unlist(qc), file.path(SORTIE, "tableaux", "controles_qualite.txt"))
cat("\n===== CONTRÔLES QUALITÉ =====\n"); cat(unlist(qc), sep = "\n")

# =============================================================================
# 3. MISSING DATA (Table S1)
# =============================================================================
tabS1 <- tibble(variable = names(quest),
                n_manquant = colSums(is.na(quest)),
                pct_manquant = round(100 * colSums(is.na(quest)) / nrow(quest), 1)) %>%
  filter(!str_detect(variable, "^\\.\\.\\.")) %>% arrange(desc(pct_manquant))
write.csv(tabS1, file.path(SORTIE, "tableaux", "Tableau_S1_donnees_manquantes.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\n===== DONNÉES MANQUANTES (questionnaire, n =", nrow(quest), ") =====\n")
print(tabS1 %>% filter(str_detect(variable, "Revenu|Quartier|infection|Âge_gest|poids|rupture")), n = 20)

# =============================================================================
# 4. PREVALENCES (neonate level)
# =============================================================================
S <- filter(pat, selles_fait); B <- filter(pat, sang_fait)
cat("\n===== POPULATION =====\n")
cat("Nouveau-nés prélevés :", nrow(pat), "| décès :", sum(pat$deces), "| hémoculture :", nrow(B),
    "| selles :", nrow(S), "| les deux :", sum(pat$sang_fait & pat$selles_fait), "\n")
print(table(pat$site))

cat("\n===== SANG =====\n")
cat("Hémoculture positive (tout germe) :", prop_txt(sum(B$sang_pos), nrow(B)), "\n")
cat("E. coli / K. pneumoniae           :", prop_txt(sum(B$sang_KE), nrow(B)), "\n")
cat("  dont BLSE (parmi Ec/Kp+)        :", prop_txt(sum(B$sang_esbl), sum(B$sang_KE)), "\n")
cat("  dont KPC+ (parmi BLSE)          :", prop_txt(sum(B$sang_kpc), sum(B$sang_esbl)), "\n")
print(iso %>% filter(spec == "sang", sp == "autre") %>% count(espece, sort = TRUE))

cat("\n===== SELLES =====\n")
cat("Colonisation Ec/Kp (parmi prélevés)  :", prop_txt(sum(S$selles_KE), nrow(S)), "\n")
cat("BLSE parmi prélevés                  :", prop_txt(sum(S$selles_esbl), nrow(S)), "\n")
cat("BLSE parmi colonisés Ec/Kp           :", prop_txt(sum(S$selles_esbl), sum(S$selles_KE)), "\n")
cat("KPC+ parmi prélevés                  :", prop_txt(sum(S$selles_kpc), nrow(S)), "\n")
cat("KPC+ parmi porteurs de BLSE          :", prop_txt(sum(S$selles_kpc), sum(S$selles_esbl)), "\n")
cat("Colonisés à J1 :", sum(S$selles_KE & S$age <= 1, na.rm = TRUE), "/", sum(S$age <= 1, na.rm = TRUE),
    " dont KPC+ :", sum(S$selles_kpc & S$age <= 1, na.rm = TRUE), "\n")

# Cascade conditionnelle (chaque étape rapportée à la précédente)
cascade <- function(spec_) {
  g <- iso %>% filter(spec == spec_, sp %in% KE) %>% group_by(ID_Patient) %>%
    summarise(esbl = any(esbl), kpc = any(kpcph), teste = any(gene_teste), gene = any(carba_gene), .groups = "drop")
  n0 <- if (spec_ == "sang") nrow(B) else nrow(S)
  kt <- filter(g, kpc, teste)
  tibble(prelevement = spec_,
         etape = c("E. coli / K. pn. positive", "ESBL", "KPC+ (CHROMagar)", "Carbapenemase gene (PCR)"),
         denominateur_txt = c("of sampled", "of Ec/Kp positive", "of ESBL\n(only ESBL screened)", "of KPC+ tested\nby PCR"),
         k = c(nrow(g), sum(g$esbl), sum(g$kpc), sum(kt$gene)),
         n = c(n0, nrow(g), sum(g$esbl), nrow(kt)))
}
casc <- bind_rows(cascade("selles"), cascade("sang")) %>%
  mutate(p = k / n, low = map2_dbl(k, n, ~ wilson(.x, .y)[2]), high = map2_dbl(k, n, ~ wilson(.x, .y)[3]))
write.csv(casc, file.path(SORTIE, "tableaux", "cascade_resistance.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# 5. MORTALITY
# =============================================================================
mort <- pat %>% group_by(cat_sang) %>% summarise(deces = sum(deces), n = n(), .groups = "drop") %>%
  mutate(p = deces / n, low = map2_dbl(deces, n, ~ wilson(.x, .y)[2]), high = map2_dbl(deces, n, ~ wilson(.x, .y)[3]))
cat("\n===== MORTALITÉ selon l'hémoculture =====\n"); print(mort)
m2 <- pat %>% filter(cat_sang %in% c("E. coli / K. pn., KPC+ (CHROMagar KPC)", "Negative blood culture"))
ft_mort <- fisher.test(table(m2$cat_sang == "Negative blood culture", m2$deces == 0))
cat("KPC+ vs hémoculture négative : OR =", round(ft_mort$estimate, 2), " IC95",
    paste(round(ft_mort$conf.int, 2), collapse = "–"), " p =", signif(ft_mort$p.value, 3), "\n")
ft_selles <- fisher.test(table(pat$deces, pat$selles_fait))
cat("Selles prélevées : décédés", sum(pat$selles_fait & pat$deces == 1), "/", sum(pat$deces == 1),
    " vs survivants", sum(pat$selles_fait & pat$deces == 0), "/", sum(pat$deces == 0), " p =", signif(ft_selles$p.value, 3), "\n")

# =============================================================================
# 6. EARLY- vs LATE-ONSET (by age at sampling)
# =============================================================================
eos <- pat %>% group_by(debut) %>%
  summarise(n = n(), deces = sum(deces), hemoc = sum(sang_fait), sang_KE = sum(sang_KE), sang_Kp = sum(sang_Kp),
            sang_Ec = sum(sang_Ec), sang_KPC = sum(sang_kpc), sang_autre = sum(sang_autre),
            selles = sum(selles_fait), selles_KE = sum(selles_KE), selles_BLSE = sum(selles_esbl),
            selles_KPC = sum(selles_kpc), .groups = "drop")
cat("\n===== PRÉCOCE vs TARDIF =====\n"); print(as.data.frame(eos))
write.csv(eos, file.path(SORTIE, "tableaux", "precoce_vs_tardif.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# 7. EMPIRICAL ANTIBIOTICS vs ANTIBIOGRAM (E. coli / K. pneumoniae bacteraemia)
# =============================================================================
correspondance <- c("c.fotaxime" = "CTX", "tobramycine|nebcine" = "TOB", "gentamicine" = "CN", "amikacine" = "AK",
                    "ampicilline" = "AMP", "ceftazidime|betazidime" = "CAZ", "m.rop.n.me" = "MRP",
                    "imip.n.me" = "IMI", "c.fixime" = "CFM")
bact <- pat %>% filter(sang_KE)
atb_actif <- map_dfr(seq_len(nrow(bact)), function(i) {
  id  <- bact$ID_Patient[i]
  mol <- unname(correspondance[str_detect(str_to_lower(coalesce(bact$atb_emp[i], "")), names(correspondance))])
  isl <- iso %>% filter(ID_Patient == id, spec == "sang", sp %in% KE)
  v <- map_chr(seq_len(nrow(isl)), function(j) {
    teste <- mol[!is.na(unlist(isl[j, mol]))]
    if (!length(teste)) return("non évaluable")
    actifs <- teste[unlist(isl[j, teste]) %in% c(0, 2)]
    if (length(actifs)) paste("actif :", paste(actifs, collapse = ",")) else "AUCUNE molécule active"
  })
  tibble(ID_Patient = id, age = bact$age[i], deces = bact$deces[i], kpc = bact$sang_kpc[i],
         atb_emp = bact$atb_emp[i], molecules = paste(mol, collapse = ","),
         verdict = paste(isl$sp, v, collapse = " ; "),
         evaluable = any(v != "non évaluable"), aucune_active = any(v == "AUCUNE molécule active"))
})
cat("\n===== ANTIBIOTHÉRAPIE EMPIRIQUE =====\n"); print(as.data.frame(atb_actif))
cat("Bactériémies évaluables (traitement + antibiogramme connus) :", sum(atb_actif$evaluable),
    " | aucune molécule active sur au moins une souche :", sum(atb_actif$aucune_active), "\n")
write.csv(atb_actif, file.path(SORTIE, "tableaux", "antibiotherapie_empirique.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# 8. PAIRED BLOOD + STOOL ISOLATES IN THE SAME NEONATE
# =============================================================================
decrire <- function(d) {
  d %>% rowwise() %>% mutate(
    sp_txt = ifelse(sp == "Kp", "K. pneumoniae", "E. coli"),
    genes = { gg <- c(NDM = NDM, VIM = VIM, KPC = KPC_gene, `OXA-48` = OXA48, `CTX-M` = CTXM, TEM = TEM)
              if (!gene_teste) "not tested" else if (any(gg %in% 1)) paste(names(gg)[gg %in% 1], collapse = ", ") else "none" },
    txt = paste0(sp_txt, " – ", ifelse(esbl, "ESBL", "non-ESBL"), ifelse(kpcph, ", KPC+", ""), "; genes: ", genes)) %>% ungroup()
}
paires_id <- pat %>% filter(sang_KE, selles_KE) %>% pull(ID_Patient)
paires <- map_dfr(paires_id, function(id) {
  b <- decrire(iso %>% filter(ID_Patient == id, spec == "sang", sp %in% KE))
  s <- decrire(iso %>% filter(ID_Patient == id, spec == "selles", sp %in% KE))
  commun <- intersect(b$sp, s$sp)
  meme_genes <- if (!length(commun)) "—" else {
    gb <- b %>% filter(sp %in% commun); gs <- s %>% filter(sp %in% commun)
    if (any(gb$genes == "not tested") || any(gs$genes == "not tested")) "cannot say (not tested)"
    else if (any(outer(gb$genes, gs$genes, "=="))) "yes" else "no" }
  tibble(ID_Patient = id, age = pat$age[pat$ID_Patient == id], issue = ifelse(pat$deces[pat$ID_Patient == id] == 1, "Died", "Alive"),
         sang = paste(b$txt, collapse = "\n"), selles = paste(s$txt, collapse = "\n"),
         meme_espece = ifelse(length(commun) > 0, "yes", "no"), memes_genes = meme_genes)
})
cat("\n===== PAIRES SANG + SELLES =====\n"); print(as.data.frame(paires[, c(1, 2, 3, 6, 7)]))
write.csv(paires, file.path(SORTIE, "tableaux", "paires_sang_selles.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# =============================================================================
# 9. FIGURES
# =============================================================================
cap_src <- ""   # pas de mention de source dans les images (titre et légende imprimés sous la figure par la revue)

# ---- Fig. A : cascade de résistance (dénominateurs conditionnels) ----
casc_plot <- casc %>% mutate(
  prelevement = factor(prelevement, c("selles", "sang"), c("Stool – intestinal carriage", "Blood – bloodstream infection")),
  etape_lab = paste0(etape, "\n", denominateur_txt),
  etape_lab = factor(etape_lab, unique(etape_lab)))
figA <- ggplot(casc_plot, aes(etape_lab, 100 * p, fill = prelevement)) +
  geom_col(width = 0.62) +
  geom_errorbar(aes(ymin = 100 * low, ymax = 100 * high), width = 0.15, colour = ENCRE) +
  geom_text(aes(y = 100 * high + 4, label = sprintf("%d/%d\n%.0f%%", k, n, 100 * p)), size = 3.2, fontface = "bold", vjust = 0) +
  facet_wrap(~prelevement, scales = "free_x") + scale_fill_manual(values = c(BLEU, ORANGE), guide = "none") +
  scale_y_continuous(limits = c(0, 125), breaks = seq(0, 100, 20)) +
  labs(x = NULL, y = "% of the previous step (95% CI)",
       title = "Each bar = proportion among the neonates of the bar on its left (denominator under the bar name)",
       caption = paste("Neonate level: counted once if ≥1 positive isolate. Genes: blaNDM, blaVIM, blaKPC, blaOXA-48.", cap_src)) +
  theme(strip.text = element_text(size = 11, hjust = 0, face = "bold"), plot.title = element_text(size = 9.5, colour = ENCRE2),
        panel.grid.major.x = element_blank())
sauver(figA, "Fig_cascade_resistance.png", 12, 5)

# ---- Fig. B : colonisation selon le jour de vie ----
set.seed(5)
Sc <- S %>% filter(!is.na(age)) %>% mutate(
  statut = factor(case_when(!selles_KE ~ "Not colonised", selles_kpc ~ "KPC+ (CHROMagar KPC)",
                            selles_esbl ~ "ESBL", TRUE ~ "Colonised, non-ESBL"),
                  c("Not colonised", "Colonised, non-ESBL", "ESBL", "KPC+ (CHROMagar KPC)")),
  x = age + runif(n(), -0.28, 0.28), y = as.numeric(statut) + runif(n(), -0.22, 0.22))
figB1 <- ggplot(Sc, aes(x, y)) +
  annotate("rect", xmin = -0.8, xmax = 3.5, ymin = -Inf, ymax = Inf, fill = "#f3f2ee") +
  geom_point(aes(colour = statut), size = 2.4) +
  geom_point(data = filter(Sc, selles_gene), shape = 21, size = 4.4, stroke = 0.7, colour = ENCRE, fill = NA) +
  geom_point(data = filter(Sc, deces == 1), shape = 4, size = 2.6, stroke = 1.1, colour = ENCRE) +
  scale_colour_manual(values = c(GRIS, VERT, VIOLET, ROUGE), guide = "none") +
  scale_y_continuous(breaks = 1:4, labels = levels(Sc$statut)) + scale_x_continuous(limits = c(-0.8, 28.8), breaks = seq(0, 28, 2)) +
  labs(x = NULL, y = NULL, title = sprintf("Each dot = one neonate with a stool sample (n = %d). Shaded area: ≤3 days", nrow(Sc)),
       subtitle = "Black circle = carbapenemase gene confirmed (PCR); × = died") +
  theme(plot.subtitle = element_text(colour = ENCRE2, size = 8.5))
figB2 <- Sc %>% count(age, colonise = selles_KE) %>%
  ggplot(aes(age, n, fill = colonise)) + geom_col(width = 0.7) +
  scale_fill_manual(values = c(`FALSE` = GRIS, `TRUE` = VIOLET), labels = c("not colonised", "colonised (E. coli / K. pn.)"), name = NULL) +
  scale_x_continuous(limits = c(-0.8, 28.8), breaks = seq(0, 28, 2)) +
  labs(x = "Day of life at stool sampling", y = "n sampled") + theme(legend.position = "top")
sauver(figB1 / figB2 + plot_layout(heights = c(2.3, 1)), "Fig_colonisation_by_day_of_life.png", 10, 6)

# ---- Fig. C : mortalité selon l'hémoculture ----
ordre <- c("Negative blood culture", "Other organism (Pseudomonas, CoNS, Candida…)",
           "E. coli / K. pn., KPC−", "E. coli / K. pn., KPC+ (CHROMagar KPC)")
figC <- mort %>% filter(cat_sang %in% ordre) %>% mutate(cat_sang = factor(cat_sang, rev(ordre))) %>%
  ggplot(aes(100 * p, cat_sang, fill = cat_sang)) + geom_col(width = 0.55) +
  geom_errorbar(aes(xmin = 100 * low, xmax = 100 * high), width = 0.15, colour = ENCRE, orientation = "y") +
  geom_text(aes(x = 100 * high + 2, label = sprintf("%d died / %d neonates (%.0f%%)", deces, n, 100 * p)), hjust = 0, size = 3.3) +
  scale_fill_manual(values = setNames(c(BLEU, VERT, JAUNE, ROUGE), ordre), guide = "none") +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "% of neonates in the group who died (95% CI)", y = NULL,
       title = sprintf("Mortality according to the blood culture result (%d neonates with a blood culture)", nrow(B)),
       caption = sprintf("KPC+ vs negative blood culture: OR = %.1f (95%% CI %.1f–%.1f), Fisher p = %.3f (exploratory). %d neonates without blood culture (%d %s) not shown.",
                         ft_mort$estimate, ft_mort$conf.int[1], ft_mort$conf.int[2], ft_mort$p.value,
                         sum(!pat$sang_fait), sum(pat$deces[!pat$sang_fait]), ifelse(sum(pat$deces[!pat$sang_fait]) == 1, "death", "deaths")))
sauver(figC, "Fig_mortality_by_resistance.png", 10, 4.2)

# ---- Fig. D : âge × hémoculture × issue ----
set.seed(11)
Dd <- pat %>% filter(cat_sang %in% ordre, !is.na(age)) %>%
  mutate(cat_sang = factor(cat_sang, ordre), x = age + runif(n(), -0.3, 0.3), y = as.numeric(cat_sang) + runif(n(), -0.25, 0.25),
         issue = ifelse(deces == 1, "Died", "Alive"))
zones <- tibble(zone = factor(c("Early-onset zone (sampled at ≤3 days of life)", "Late-onset zone (sampled at >3 days of life)"),
                              c("Early-onset zone (sampled at ≤3 days of life)", "Late-onset zone (sampled at >3 days of life)")),
                xmin = c(-0.8, 3.5), xmax = c(3.5, 28.5))
jours <- c(0, 3, 7, 10, 14, 20, 28)
gras <- jours %in% c(3, 10, 20)
figD <- ggplot(Dd, aes(x, y)) +
  geom_rect(data = zones, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = zone), inherit.aes = FALSE, alpha = 1) +
  geom_vline(xintercept = c(10, 20), colour = "#cfcdc6", linewidth = 0.35) +
  geom_vline(aes(xintercept = 3.5, linetype = "Early-/late-onset boundary (between day 3 and day 4)"), colour = ENCRE, linewidth = 0.6) +
  annotate("text", x = 1.35, y = 4.62, label = "EARLY-ONSET\n(≤3 days)", size = 3, fontface = "bold", colour = "#5b4fb0") +
  annotate("text", x = 16, y = 4.62, label = "LATE-ONSET (>3 days)", size = 3, fontface = "bold", colour = "#3d6f8f") +
  geom_point(data = filter(Dd, deces == 0), aes(colour = cat_sang), size = 2.2) +
  geom_point(data = filter(Dd, deces == 1), aes(shape = issue), size = 4, colour = ENCRE, stroke = 1.6) +
  scale_fill_manual(values = c("#e9e6f6", "#e6f0f6"), name = NULL) +
  scale_linetype_manual(values = "dashed", name = NULL) +
  scale_colour_manual(values = setNames(c(BLEU, VERT, JAUNE, ROUGE), ordre), guide = "none") +
  scale_shape_manual(values = c(Died = 4), name = NULL, labels = "Neonate who died (coloured dots: survived)") +
  scale_y_continuous(breaks = 1:4, labels = ordre, limits = c(0.5, 4.9)) +
  scale_x_continuous(limits = c(-0.8, 28.5), breaks = jours, labels = paste("Day", jours), expand = c(0, 0)) +
  guides(fill = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2), shape = guide_legend(order = 3)) +
  labs(x = "Day of life at blood culture sampling", y = NULL) +
  theme(legend.position = "top", legend.box = "horizontal",
        axis.text.x = element_text(size = ifelse(gras, 11, 8.5), face = ifelse(gras, "bold", "plain"), colour = ENCRE),
        axis.ticks.x = element_line(colour = ENCRE), axis.ticks.length.x = unit(1.6, "mm"))
sauver(figD, "Fig_age_bloodculture_death.png", 10.5, 4.8)

# ---- Fig. E : prélèvements réalisés selon l'issue ----
Ed <- pat %>% mutate(issue = ifelse(deces == 1, "Died", "Survived"),
                     type = case_when(sang_fait & selles_fait ~ "Blood + stool", sang_fait ~ "Blood only", TRUE ~ "Stool only")) %>%
  count(issue, type) %>% group_by(issue) %>% mutate(N = sum(n), p = n / N) %>% ungroup() %>%
  mutate(type = factor(type, c("Stool only", "Blood only", "Blood + stool")),
         issue_lab = sprintf("%s\n(n = %d)", issue, N))
Elab <- pat %>% mutate(issue = ifelse(deces == 1, "Died", "Survived")) %>% group_by(issue) %>%
  summarise(k = sum(selles_fait), N = n(), .groups = "drop") %>% mutate(issue_lab = sprintf("%s\n(n = %d)", issue, N))
figE <- ggplot(Ed, aes(100 * p, issue_lab, fill = type)) + geom_col(width = 0.55, colour = "white") +
  geom_text(aes(label = ifelse(p > 0.05, n, "")), position = position_stack(vjust = 0.5), colour = "white", fontface = "bold") +
  geom_text(data = Elab, aes(x = 102, y = issue_lab, label = sprintf("Stool available: %d/%d (%.0f%%)", k, N, 100 * k / N)),
            inherit.aes = FALSE, hjust = 0, size = 3.3) +
  scale_fill_manual(values = c(`Blood + stool` = BLEU, `Blood only` = ORANGE, `Stool only` = VERT), name = NULL, breaks = c("Blood + stool", "Blood only", "Stool only")) +
  scale_x_continuous(limits = c(0, 150), breaks = seq(0, 100, 25)) + coord_cartesian(clip = "off") +
  labs(x = "% of neonates", y = NULL, title = "Specimens collected according to outcome", caption = sprintf("Fisher's exact test, stool available vs outcome: p = %.3f. %s", ft_selles$p.value, cap_src)) +
  theme(legend.position = "top")
sauver(figE, "FigS_sampling_by_outcome.png", 9, 3.4)   # supplément (ou une phrase dans le texte)

# ---- Fig. F : paires sang + selles (tableau lisible) ----
Ft <- paires %>% mutate(ligne = row_number(), nn = rev(ligne)) %>%
  select(nn, ID_Patient, issue, age, sang, selles, meme_espece, memes_genes)
cols_x <- c(neonate = 0, age = 1.1, sang = 1.7, selles = 5.4, esp = 9.0, gen = 10.0)
coul <- function(v) ifelse(v == "yes", VERT, ifelse(v == "no", ROUGE, ENCRE2))
figF <- ggplot(Ft) +
  geom_rect(aes(xmin = -0.1, xmax = 11.6, ymin = nn - 0.5, ymax = nn + 0.5), fill = ifelse(Ft$nn %% 2 == 0, "#f6f5f2", "white")) +
  geom_text(aes(cols_x["neonate"], nn, label = paste0(ID_Patient, "\n(", issue, ")")), hjust = 0, size = 3) +
  geom_text(aes(cols_x["age"], nn, label = age), hjust = 0, size = 3) +
  geom_text(aes(cols_x["sang"], nn, label = sang), hjust = 0, size = 2.7) +
  geom_text(aes(cols_x["selles"], nn, label = selles), hjust = 0, size = 2.7) +
  geom_text(aes(cols_x["esp"], nn, label = meme_espece), hjust = 0, size = 3.2, fontface = "bold", colour = coul(Ft$meme_espece)) +
  geom_text(aes(cols_x["gen"], nn, label = memes_genes), hjust = 0, size = 3.2, fontface = "bold", colour = coul(Ft$memes_genes)) +
  annotate("text", x = cols_x, y = max(Ft$nn) + 0.85, hjust = 0, fontface = "bold", size = 3.2,
           label = c("Neonate", "Day\nof life", "BLOOD isolate(s)", "STOOL isolate(s)", "Same\nspecies?", "Same resistance\ngenes?")) +
  scale_x_continuous(limits = c(-0.1, 11.8)) + scale_y_continuous(limits = c(0.4, max(Ft$nn) + 1.3)) +
  labs(title = sprintf("Neonates positive for E. coli / K. pneumoniae in BOTH blood and stool (n = %d): is it the same bacterium?", nrow(Ft)),
       caption = paste("One colony characterised per species and specimen. Genes tested: blaNDM, blaVIM, blaKPC, blaOXA-48, blaCTX-M, blaTEM.", cap_src)) +
  theme_void(base_size = 10) + theme(plot.title = element_text(size = 11, margin = margin(b = 6)), plot.caption = element_text(colour = ENCRE2, size = 7.5, hjust = 0),
                                      plot.margin = margin(10, 10, 10, 10))
sauver(figF, "Fig_paired_blood_stool.png", 13, 0.95 * nrow(Ft) + 1.8)

# ---- Fig. G : chronologie des souches typées par ERIC-PCR ----
eric <- eric_raw %>% filter(!is.na(`code isolats`)) %>%
  transmute(code = str_trim(Code_Mol), ID_Patient = str_sub(str_trim(`code isolats`), -5),
            date = date_excel(.data[[col(eric_raw, "^Date")]]), sang = str_trim(Type_Echant) == "Sang",
            espece = ifelse(str_starts(code, "E"), "E. coli", "K. pneumoniae"),
            site = recode(str_sub(ID_Patient, 1, 1), `3` = "HLD", `4` = "HGD", `7` = "HGOPED")) %>%
  left_join(select(pat, ID_Patient, deces), by = "ID_Patient") %>%
  mutate(site = factor(site, c("HLD", "HGD", "HGOPED"))) %>%
  arrange(espece, site, date, ID_Patient) %>% group_by(espece) %>%
  mutate(y = row_number() + cumsum(site != lag(site, default = first(site)))) %>% ungroup() %>%
  mutate(lab = sprintf("%s  (%s, %s)", ID_Patient, code, ifelse(sang, "blood", "stool")))
# Paires de profils ERIC identiques entre 2 nouveau-nés différents (lues sur les dendrogrammes)
identiques <- tribble(~a, ~b, "E4", "E5", "K38s", "K39s", "K15s", "K27s")
seg_id <- identiques %>% left_join(select(eric, a = code, xa = date, ya = y, esp = espece), by = "a") %>%
  left_join(select(eric, b = code, xb = date, yb = y), by = "b") %>% rename(espece = esp)
seg_meme <- eric %>% group_by(espece, ID_Patient) %>% filter(any(sang), any(!sang)) %>%
  summarise(xa = date[sang][1], ya = y[sang][1], xb = date[!sang][1], yb = y[!sang][1], .groups = "drop")
bandes <- eric %>% group_by(espece, site) %>% summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop")
figG <- ggplot(eric) +
  geom_rect(data = bandes, aes(xmin = as.Date("2026-03-01"), xmax = as.Date("2026-05-31"), ymin = ymin, ymax = ymax, fill = site), alpha = 0.5, inherit.aes = FALSE) +
  geom_text(data = bandes, aes(x = as.Date("2026-03-08"), y = (ymin + ymax) / 2, label = site), fontface = "bold", hjust = 1, size = 3.4) +
  geom_curve(data = seg_meme, aes(x = xa, y = ya, xend = xb, yend = yb), linetype = "dashed", colour = ENCRE2, curvature = 0.25, linewidth = 0.4) +
  geom_curve(data = seg_id, aes(x = xa, y = ya, xend = xb, yend = yb), colour = ROUGE, curvature = 0.3, linewidth = 1) +
  geom_point(data = filter(eric, deces == 1), aes(date, y), shape = 21, size = 5, stroke = 0.8, colour = ENCRE, fill = NA) +
  geom_point(aes(date, y, colour = sang, shape = sang), size = 2.4) +
  geom_text(aes(date + 0.9, y, label = lab), hjust = 0, size = 2.4) +
  facet_grid(espece ~ ., scales = "free_y", space = "free_y") +
  scale_y_reverse(breaks = NULL) +
  scale_fill_manual(values = c(HLD = "#f1f0ec", HGD = "white", HGOPED = "#f1f0ec"), guide = "none") +
  scale_colour_manual(values = c(`FALSE` = BLEU, `TRUE` = ORANGE), labels = c("Stool", "Blood"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c("Stool", "Blood"), name = NULL) +
  scale_x_date(date_breaks = "1 week", date_labels = "%d %b", limits = as.Date(c("2026-03-01", "2026-05-31"))) +
  coord_cartesian(clip = "off") +
  labs(x = "Sampling date (2026)", y = NULL,
       title = "Isolates typed by ERIC-PCR: one line per isolate (label = neonate ID, ERIC code, specimen)",
       subtitle = "Red: identical ERIC profile in 2 different neonates; dashed: blood and stool of the same neonate; black circle: died",
       caption = NULL) +
  theme(legend.position = "top", strip.text = element_text(face = "italic", size = 11), panel.grid.major.y = element_blank(),
        plot.subtitle = element_text(colour = ENCRE2, size = 8.5), plot.margin = margin(10, 10, 10, 40))
sauver(figG, "Fig_timeline_ERIC.png", 12, 0.24 * nrow(eric) + 3)


# ---- Fig. H : antibiotiques empiriques reçus vs antibiogramme de la souche du sang ----
atb_cols <- c(CTX = "Cefotaxime", CAZ = "Ceftazidime", AMP = "Ampicillin", CN = "Gentamicin",
              TOB = "Tobramycin", AK = "Amikacin", IMI = "Imipenem", MRP = "Meropenem")
Hd <- map_dfr(seq_len(nrow(bact)), function(i) {
  id  <- bact$ID_Patient[i]
  mol <- unname(correspondance[str_detect(str_to_lower(coalesce(bact$atb_emp[i], "")), names(correspondance))])
  isl <- iso %>% filter(ID_Patient == id, spec == "sang", sp %in% KE)
  map_dfr(seq_len(nrow(isl)), function(j) tibble(
    ID_Patient = id, souche = ifelse(isl$sp[j] == "Kp", "K. pneumoniae", "E. coli"),
    ligne = sprintf("%s – %s%s", id, ifelse(isl$sp[j] == "Kp", "K. pn.", "E. coli"), ifelse(isl$kpcph[j], " (KPC+)", "")),
    deces = bact$deces[i], age = bact$age[i], info_ttt = !is.na(bact$atb_emp[i]) & bact$atb_emp[i] != "Aucun",
    atb = names(atb_cols), recu = names(atb_cols) %in% mol,
    sir = unlist(isl[j, names(atb_cols)])))
}) %>% mutate(
  etat = case_when(recu & sir %in% 1 ~ "Given – INACTIVE (isolate resistant)",
                   recu & sir %in% c(0, 2) ~ "Given – active (isolate susceptible)",
                   recu ~ "Given – not tested",
                   sir %in% 1 ~ "Not given – resistant",
                   sir %in% c(0, 2) ~ "Not given – susceptible",
                   TRUE ~ "Not given – not tested"),
  atb = factor(atb, names(atb_cols), atb_cols))
ordre_l <- Hd %>% distinct(ligne, info_ttt, deces) %>% arrange(!info_ttt, desc(deces), ligne) %>% pull(ligne)
Hd <- Hd %>% mutate(ligne = factor(ligne, rev(ordre_l)))
etiq <- Hd %>% distinct(ligne, deces, age, info_ttt) %>%
  mutate(txt = paste0(ifelse(deces == 1, "DIED", "alive"), ifelse(is.na(age), ", age unknown", paste0(", day ", age)), ifelse(info_ttt, "", " – treatment not recorded")))
figH <- ggplot(Hd, aes(atb, ligne)) +
  geom_tile(aes(fill = etat), colour = "white", linewidth = 1.2) +
  geom_text(data = etiq, aes(x = 8.7, y = ligne, label = txt, colour = deces == 1), hjust = 0, size = 3, inherit.aes = FALSE) +
  scale_colour_manual(values = c(`TRUE` = ROUGE, `FALSE` = ENCRE2), guide = "none") +
  scale_fill_manual(values = c("Given – INACTIVE (isolate resistant)" = ROUGE, "Given – active (isolate susceptible)" = VERT,
                               "Given – not tested" = "#7d7c78", "Not given – resistant" = "#f4c7c3",
                               "Not given – susceptible" = "#cdeedd", "Not given – not tested" = "#f1f0ec"), name = NULL) +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.5, 3.9))) +
  labs(x = NULL, y = NULL,
       title = "E. coli / K. pneumoniae bacteraemia: were the antibiotics given before the result active against the isolate?",
       subtitle = sprintf("Bright colours = antibiotic given; pale colours = not given (susceptibility only). %d of %d neonates assessable: %d received NO active antibiotic.",
                          sum(atb_actif$evaluable), nrow(atb_actif), sum(atb_actif$aucune_active)),
       caption = "\"Susceptible, increased exposure\" counted as active. Antibiotics at admission from the questionnaire.") +
  theme(panel.grid = element_blank(), legend.position = "bottom", axis.text.x = element_text(size = 9, face = "bold"),
        plot.subtitle = element_text(colour = ENCRE2, size = 8.5)) + guides(fill = guide_legend(nrow = 2))
sauver(figH, "Fig_empirical_antibiotics.png", 13, 0.32 * n_distinct(Hd$ligne) + 2.6)

# ---- Fig. I : sepsis précoce vs tardif ----
ind <- function(d, lab, num, den) tibble(indicateur = lab, k = sum(num), n = sum(den))
Id <- pat %>% filter(debut != "unknown") %>% group_by(debut) %>% group_modify(~ bind_rows(
  ind(.x, "Death (all)", .x$deces == 1, rep(TRUE, nrow(.x))),
  ind(.x, "Blood culture + K. pneumoniae", .x$sang_Kp, .x$sang_fait),
  ind(.x, "Blood culture + E. coli", .x$sang_Ec, .x$sang_fait),
  ind(.x, "Blood culture + Ec/Kp KPC+", .x$sang_kpc, .x$sang_fait),
  ind(.x, "Blood culture + other organism", .x$sang_autre, .x$sang_fait),
  ind(.x, "Stool: ESBL", .x$selles_esbl, .x$selles_fait),
  ind(.x, "Stool: KPC+", .x$selles_kpc, .x$selles_fait))) %>% ungroup() %>%
  mutate(p = k / n, low = map2_dbl(k, n, ~ wilson(.x, .y)[2]), high = map2_dbl(k, n, ~ wilson(.x, .y)[3]),
         indicateur = factor(indicateur, rev(unique(indicateur))))
figI <- ggplot(Id, aes(100 * p, indicateur, colour = debut)) +
  geom_errorbarh(aes(xmin = 100 * low, xmax = 100 * high), height = 0, linewidth = 0.8, position = position_dodge(width = 0.6), alpha = 0.6) +
  geom_point(size = 3, position = position_dodge(width = 0.6)) +
  geom_text(aes(x = 100 * high + 1.5, label = sprintf("%d/%d", k, n)), position = position_dodge(width = 0.6), hjust = 0, size = 2.9, show.legend = FALSE) +
  scale_colour_manual(values = c(`early-onset (≤3 d)` = VIOLET, `late-onset (>3 d)` = ORANGE), name = "Age at sampling") +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  labs(x = "% (95% CI) – denominator: neonates of the group who had the relevant specimen", y = NULL,
       title = "Early-onset (≤3 days) vs late-onset (>3 days) sepsis: organisms, resistance and death",
       caption = paste("Neonates with unknown age excluded. A neonate may have more than one organism.", cap_src)) +
  theme(legend.position = "top")
sauver(figI, "Fig_early_vs_late_onset.png", 10, 4.8)

# ---- Fig. J : diagramme de flux complet (issue → prélèvement → espèce → phénotype → gènes) ----
n_q   <- n_distinct(q$ID_Patient)
non_p <- setdiff(q$ID_Patient, pat$ID_Patient)
dc_np <- q %>% filter(ID_Patient %in% non_p) %>% group_by(ID_Patient) %>% summarise(d = max(deces_q, na.rm = TRUE)) %>% pull(d)
sans_q <- setdiff(pat$ID_Patient, q$ID_Patient)
isoD <- iso %>% left_join(select(pat, ID_Patient, deces_p = deces), by = "ID_Patient")
gene_txt <- function(d) {
  t <- d %>% filter(gene_teste)
  if (!nrow(t)) return("Genes: not tested")
  f <- function(v, lab) sprintf("%s %d/%d", lab, sum(v %in% 1), sum(!is.na(v)))
  paste0("Genes (pos./tested)\n", f(t$CTXM, "CTX-M"), "\n", f(t$TEM, "TEM"), "\n", f(t$NDM, "NDM"), "\n",
         f(t$VIM, "VIM"), "\n", f(t$KPC_gene, "KPC"), "\n", f(t$OXA48, "OXA-48"))
}
boxes <- list(); arrows <- list()
addb <- function(x, y, lab, fill = "white", size = 2.7, face = "plain") boxes[[length(boxes) + 1]] <<- tibble(x, y, lab, fill, size, face)
adda <- function(x, y, xend, yend) arrows[[length(arrows) + 1]] <<- tibble(x, y, xend, yend)
addb(7.5, 11.2, sprintf("Neonates with suspected sepsis and questionnaire: n = %d\n(+ %d sampled without questionnaire)", n_q, length(sans_q)), size = 3)
addb(12.6, 10.3, sprintf("Not sampled: n = %d\n(%d died before sampling)", length(non_p), sum(dc_np == 1)), size = 2.8)
addb(7.5, 9.5, sprintf("Neonates sampled: n = %d", nrow(pat)), size = 3.1, face = "bold")
adda(7.5, 10.85, 7.5, 9.8); adda(7.5, 10.3, 11.1, 10.3)
cols <- tibble(issue = c(1, 0), x0 = c(3.5, 11.5), lab = c("Died", "Survived"), fill = c("#fbe3e1", "#e2eefb"))
for (r in seq_len(nrow(cols))) {
  cc <- cols[r, ]; P <- filter(pat, deces == cc$issue)
  addb(cc$x0, 8.4, sprintf("%s: n = %d (%.0f%%)", cc$lab, nrow(P), 100 * nrow(P) / nrow(pat)), fill = cc$fill, size = 3, face = "bold")
  adda(7.5, 9.2, cc$x0, 8.7)
  for (sp_i in 1:2) {
    spec_ <- c("sang", "selles")[sp_i]; xs <- cc$x0 + c(-1.75, 1.75)[sp_i]
    D <- isoD %>% filter(deces_p == cc$issue, spec == spec_)
    nN <- n_distinct(D$ID_Patient); pos <- n_distinct(D$ID_Patient[D$resultat == "Positif"])
    nKE <- n_distinct(D$ID_Patient[D$sp %in% KE])
    addb(xs, 7.1, sprintf("%s\nn = %d neonates\nPositive (any organism): %d\nE. coli / K. pn.: %d neonates",
                          ifelse(spec_ == "sang", "BLOOD CULTURE", "STOOL"), nN, pos, nKE), fill = cc$fill, size = 2.6)
    adda(cc$x0, 8.1, xs, 7.75)
    for (k in 1:2) {
      spk <- c("Kp", "Ec")[k]; xk <- xs + c(-0.85, 0.85)[k]
      Dk <- D %>% filter(sp == spk)
      addb(xk, 5.55, sprintf("%s\n%d isolate(s)\nESBL: %d\nKPC+: %d", ifelse(spk == "Kp", "K. pneumoniae", "E. coli"),
                            nrow(Dk), sum(Dk$esbl), sum(Dk$kpcph)), size = 2.7)
      adda(xs, 6.5, xk, 6.05)
      addb(xk, 3.75, gene_txt(Dk), size = 2.55)
      adda(xk, 5.05, xk, 4.6)
    }
  }
}
B_ <- bind_rows(boxes); A_ <- bind_rows(arrows)
both_d <- sum(pat$sang_fait & pat$selles_fait & pat$deces == 1); both_s <- sum(pat$sang_fait & pat$selles_fait & pat$deces == 0)
figJ <- ggplot() +
  geom_segment(data = A_, aes(x, y, xend = xend, yend = yend), arrow = arrow(length = unit(1.6, "mm"), type = "closed"), colour = ENCRE2, linewidth = 0.4) +
  geom_label(data = B_, aes(x, y, label = lab, fill = I(fill), size = I(size), fontface = face), label.padding = unit(1.6, "mm"), label.r = unit(0.8, "mm"), lineheight = 0.95) +
  coord_cartesian(xlim = c(-0.2, 15.2), ylim = c(2.75, 11.6)) + theme_void() +
  theme(plot.margin = margin(4, 4, 4, 4))
sauver(figJ, "Fig_flow_diagram.png", 15, 8.2)

# ---- Fig. K : antibiogrammes – chaque antibiotique une seule fois, selles vs sang côte à côte ----
classes <- tribble(~atb, ~nom, ~classe,
  "AMP", "Ampicillin", "Penicillins", "AMC", "Amoxicillin-clavulanate", "Penicillins",
  "CFM", "Cefixime", "Cephalosporins", "CTX", "Cefotaxime", "Cephalosporins", "CAZ", "Ceftazidime", "Cephalosporins",
  "IMI", "Imipenem", "Carbapenems", "MRP", "Meropenem", "Carbapenems",
  "CN", "Gentamicin", "Aminoglycosides", "TOB", "Tobramycin", "Aminoglycosides", "AK", "Amikacin", "Aminoglycosides",
  "CIP", "Ciprofloxacin", "Fluoroquinolones", "LEV", "Levofloxacin", "Fluoroquinolones",
  "SXT", "Trimethoprim-sulfamethoxazole", "Sulfonamides")
Kd <- iso %>% filter(sp %in% KE) %>% select(ID_Isolat, sp, spec, all_of(classes$atb)) %>%
  pivot_longer(all_of(classes$atb), names_to = "atb", values_to = "sir") %>% filter(!is.na(sir)) %>%
  group_by(sp, spec, atb) %>% summarise(k = sum(sir == 1), n = n(), .groups = "drop") %>%
  mutate(p = k / n, low = map2_dbl(k, n, ~ wilson(.x, .y)[2]), high = map2_dbl(k, n, ~ wilson(.x, .y)[3])) %>%
  left_join(classes, by = "atb") %>%
  mutate(nom = factor(nom, rev(classes$nom)), classe = factor(classe, unique(classes$classe)),
         espece = factor(ifelse(sp == "Kp", "K. pneumoniae", "E. coli"), c("K. pneumoniae", "E. coli")),
         prelevement = factor(ifelse(spec == "selles", "Stool", "Blood"), c("Stool", "Blood")))
nK <- Kd %>% group_by(espece, prelevement) %>% summarise(n = max(n), .groups = "drop")
strip_lab <- setNames(sprintf("%s\nstool n = %d\nblood n = %d", levels(Kd$espece),
                              nK$n[nK$prelevement == "Stool"][match(levels(Kd$espece), nK$espece[nK$prelevement == "Stool"])],
                              nK$n[nK$prelevement == "Blood"][match(levels(Kd$espece), nK$espece[nK$prelevement == "Blood"])]), levels(Kd$espece))
write.csv(Kd, file.path(SORTIE, "tableaux", "antibiogrammes_resistance.csv"), row.names = FALSE, fileEncoding = "UTF-8")
Kd <- Kd %>% mutate(nom_c = factor(atb, classes$atb),
                    groupe = factor(paste(espece, prelevement, sep = " – "),
                                    c("K. pneumoniae – Stool", "K. pneumoniae – Blood", "E. coli – Stool", "E. coli – Blood")))
nn <- Kd %>% group_by(groupe) %>% summarise(n = max(n), .groups = "drop")
lab_groupe <- setNames(sprintf("%s (n = %d)", nn$groupe, nn$n), nn$groupe)
titre_esp <- Kd %>% group_by(espece) %>% summarise(t = sprintf("%s – stool n = %d, blood n = %d", first(espece),
                      max(n[prelevement == "Stool"]), max(n[prelevement == "Blood"])), .groups = "drop")
figK <- ggplot(Kd, aes(nom_c, 100 * p, fill = groupe)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.78) +
  geom_text(aes(label = sprintf("%.0f", 100 * p)), position = position_dodge(width = 0.82), vjust = -0.4, size = 2.2, colour = ENCRE2) +
  facet_wrap(~espece, ncol = 2, labeller = labeller(espece = setNames(titre_esp$t, titre_esp$espece))) +
  scale_fill_manual(values = c("K. pneumoniae – Stool" = "#0b3a8c", "K. pneumoniae – Blood" = "#5aa9e6",
                               "E. coli – Stool" = "#1b6b2f", "E. coli – Blood" = "#8cc63f"),
                    labels = lab_groupe, name = NULL) +
  scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Antibiotics (grouped by class: penicillins | cephalosporins | carbapenems | aminoglycosides | fluoroquinolones | sulfonamides)",
       y = "Resistance rate (%)",
       title = "Antimicrobial resistance of K. pneumoniae and E. coli isolates from stool and blood",
       caption = paste0("AMP ampicillin; AMC amoxicillin-clavulanate; CFM cefixime; CTX cefotaxime; CAZ ceftazidime; IMI imipenem; MRP meropenem; CN gentamicin;\n",
                       "TOB tobramycin; AK amikacin; CIP ciprofloxacin; LEV levofloxacin; SXT trimethoprim-sulfamethoxazole.\nIsolates with susceptibility testing (CHROMagar KPC-positive). Resistant = R (EUCAST 2025); \"susceptible, increased exposure\" counted as not resistant.")) +
  geom_vline(xintercept = c(2.5, 5.5, 7.5, 10.5, 12.5), linetype = "dashed", colour = "#c9c8c3", linewidth = 0.3) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold.italic", size = 10.5, hjust = 0),
        panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 8.5), axis.title.x = element_text(size = 8.5, colour = ENCRE2)) +
  guides(fill = guide_legend(nrow = 1))
sauver(figK, "Fig_AST_resistance.png", 13, 5.2)

# =============================================================================
# FIGURE 2 (regroupée) : du sepsis suspecté au germe, à l'issue et à la résistance
# =============================================================================
Hm <- iso %>% filter(sp %in% KE) %>% left_join(select(pat, ID_Patient, deces_p = deces, age_p = age), by = "ID_Patient") %>%
  select(ID_Isolat, sp, deces_p, age_p, all_of(classes$atb)) %>%
  pivot_longer(all_of(classes$atb), names_to = "atb", values_to = "sir") %>% filter(!is.na(sir))
Hm <- bind_rows(
  Hm %>% mutate(groupe = ifelse(deces_p == 1, "Died", "Survived"), dimension = "Outcome"),
  Hm %>% filter(!is.na(age_p)) %>% mutate(groupe = ifelse(age_p <= 3, "Early-onset\n(≤3 d)", "Late-onset\n(>3 d)"), dimension = "Onset")) %>%
  group_by(sp, dimension, groupe, atb) %>% summarise(k = sum(sir == 1), n = n(), .groups = "drop") %>%
  mutate(p = k / n, atb = factor(atb, rev(classes$atb)),
         espece = factor(ifelse(sp == "Kp", "K. pneumoniae", "E. coli"), c("K. pneumoniae", "E. coli")),
         dimension = factor(dimension, c("Outcome", "Onset")),
         groupe = factor(groupe, c("Died", "Survived", "Early-onset\n(≤3 d)", "Late-onset\n(>3 d)")))
nIso <- Hm %>% group_by(espece, dimension, groupe) %>% summarise(N = max(n), .groups = "drop")
Hm <- Hm %>% left_join(nIso, by = c("espece", "dimension", "groupe")) %>% mutate(col_lab = sprintf("%s\nn = %d", groupe, N),
  col_key = paste(espece, groupe), col_key = factor(col_key, unique(col_key[order(espece, groupe)])))
lab_map <- Hm %>% distinct(col_key, col_lab) %>% { setNames(.$col_lab, .$col_key) }
pD <- ggplot(Hm, aes(col_key, atb, fill = 100 * p)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f", 100 * p), colour = p > 0.6), size = 2.7) +
  facet_grid(. ~ espece + dimension, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#f7f3f2", high = "#b3201f", limits = c(0, 100), name = "% resistant") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ENCRE), guide = "none") +
  scale_x_discrete(labels = lab_map) +
  labs(x = NULL, y = NULL, subtitle = "Resistance (%) of K. pneumoniae and E. coli isolates by outcome and by onset (n = isolates tested)") +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold.italic", size = 9), legend.position = "right",
        axis.text.y = element_text(size = 8.5), axis.text.x = element_text(size = 8))
# n sous chaque colonne

pA <- figD + labs(title = NULL, caption = NULL, subtitle = "Each neonate with a blood culture: day of life at sampling, result and outcome") +
  theme(legend.position = "top")
pB <- figC + labs(title = NULL, caption = NULL, subtitle = "Mortality by blood culture result") +
  theme(axis.text.y = element_text(size = 8.5)) + scale_x_continuous(limits = c(0, 120), breaks = seq(0, 100, 25))
pC <- figI + labs(title = NULL, caption = NULL, subtitle = "Early-onset vs late-onset: organisms, resistance and death") +
  theme(legend.position = "top", axis.text.y = element_text(size = 8.5)) + scale_x_continuous(limits = c(0, 115), breaks = seq(0, 100, 25))
fig2 <- (pA) / (pB | pC) / (pD) +
  plot_layout(heights = c(1.05, 1, 1.25)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 10, colour = ENCRE))
sauver(fig2, "Figure2_grouped.png", 15, 17)

# =============================================================================
# TABLEAU 1 (Word) : caractéristiques et résultats microbiologiques, global et par issue
# =============================================================================
suppressPackageStartupMessages({ library(flextable); library(officer) })
oui_non <- function(x, oui = "^Oui", non = "^Non") ifelse(grepl(oui, x), 1, ifelse(grepl(non, x), 0, NA))
clin <- quest %>% transmute(
  ID_Patient = str_trim(ID_Patient),
  premature  = case_when(grepl("37", .data[[col(quest, "^.ge_gestationnel")]]) ~ 0,
                         grepl("28", .data[[col(quest, "^.ge_gestationnel")]]) ~ 1, TRUE ~ NA_real_),
  lbw        = case_when(grepl("> ?= ?2500", .data[[col(quest, "^poids")]]) ~ 0,
                         grepl("2500", .data[[col(quest, "^poids")]]) ~ 1, TRUE ~ NA_real_),
  cesar      = oui_non(.data[[col(quest, "^Comment avait")]], "C.sarienne", "Voie basse"),
  prom       = oui_non(.data[[col(quest, "rupture pr.matur.e")]]),
  inf_mat    = oui_non(.data[[col(quest, "La m.re a-t-elle pr.sent. une infection")]]),
  hosp48     = oui_non(.data[[col(quest, "^Dur.e_hospi")]], "Plus", "Moins"),
  oxygene    = oui_non(.data[[col(quest, "sous oxyg")]]),
  transfu    = oui_non(.data[[col(quest, "transfusion")]])) %>%
  group_by(ID_Patient) %>% slice_tail(n = 1) %>% ungroup()
prise <- iso %>% group_by(ID_Patient) %>% summarise(atb_avant = { v <- str_to_lower(str_trim(first(prise_atb)))
  ifelse(v == "oui", 1, ifelse(v == "non", 0, NA)) }, .groups = "drop")
T1 <- pat %>% left_join(clin, by = "ID_Patient") %>% left_join(prise, by = "ID_Patient") %>%
  mutate(male = ifelse(sexe == "M", 1, ifelse(sexe == "F", 0, NA)), eos = ifelse(is.na(age), NA, as.numeric(age <= 3)))
T1 <- T1 %>% mutate(hosp48 = ifelse(hosp48 %in% 1 & !is.na(age) & age <= 1, NA, hosp48))   # 4 valeurs impossibles (>48 h mais prélevé à J1) → manquantes
grp_d <- T1$deces == 1
cellule <- function(v, idx) { v <- v[idx]; n <- sum(!is.na(v)); k <- sum(v == 1, na.rm = TRUE)
  if (n == 0) "–" else sprintf("%d/%d (%.0f)", k, n, 100 * k / n) }
pval <- function(v) { ok <- !is.na(v); if (length(unique(v[ok])) < 2) return("–")
  pv <- fisher.test(table(factor(v[ok], 0:1), T1$deces[ok]))$p.value; ifelse(pv < 0.001, "<0.001", sprintf("%.3f", pv)) }
ligne <- function(lab, v, sub = NULL) tibble(Characteristic = lab, Total = cellule(v, TRUE), Died = cellule(v, grp_d),
                                            Survived = cellule(v, !grp_d), p = pval(v))
sous <- function(v, cond) ifelse(cond, v, NA)   # dénominateur restreint
med_iqr <- function(v) sprintf("%.0f (%.0f–%.0f)", median(v, na.rm = TRUE), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE))
titre <- function(lab) tibble(Characteristic = lab, Total = "", Died = "", Survived = "", p = "")
site_p <- fisher.test(table(T1$site, T1$deces))$p.value
tab1 <- bind_rows(
  titre("Hospital"),
  map_dfr(c("HLD", "HGD", "HGOPED"), ~ tibble(Characteristic = paste0("   ", .x), Total = cellule(as.numeric(T1$site == .x), TRUE),
           Died = cellule(as.numeric(T1$site == .x), grp_d), Survived = cellule(as.numeric(T1$site == .x), !grp_d),
           p = ifelse(.x == "HLD", sprintf("%.3f", site_p), ""))),
  titre("Neonate"),
  ligne("   Male sex", T1$male),
  tibble(Characteristic = "   Age at sampling, days, median (IQR)", Total = med_iqr(T1$age), Died = med_iqr(T1$age[grp_d]),
         Survived = med_iqr(T1$age[!grp_d]), p = sprintf("%.3f", wilcox.test(age ~ deces, data = T1, exact = FALSE)$p.value)),
  ligne("   Early-onset (sampled at ≤3 days of life)", T1$eos),
  ligne("   Preterm (<37 weeks)", T1$premature),
  ligne("   Low birth weight (<2500 g)", T1$lbw),
  ligne("   Hospital stay >48 h before sampling", T1$hosp48),
  ligne("   Antibiotics before sampling", T1$atb_avant),
  ligne("   Oxygen therapy", T1$oxygene),
  ligne("   Blood transfusion", T1$transfu),
  titre("Mother / delivery"),
  ligne("   Caesarean section", T1$cesar),
  ligne("   Prelabour rupture of membranes", T1$prom),
  ligne("   Maternal infection (pregnancy/delivery)", T1$inf_mat),
  titre("Blood culture"),
  ligne("   Blood culture performed", as.numeric(T1$sang_fait)),
  ligne("   Positive, any organism", sous(as.numeric(T1$sang_pos), T1$sang_fait)),
  ligne("   E. coli and/or K. pneumoniae", sous(as.numeric(T1$sang_KE), T1$sang_fait)),
  ligne("      K. pneumoniae", sous(as.numeric(T1$sang_Kp), T1$sang_fait)),
  ligne("      E. coli", sous(as.numeric(T1$sang_Ec), T1$sang_fait)),
  ligne("      ESBL producer", sous(as.numeric(T1$sang_esbl), T1$sang_fait)),
  ligne("      Growth on CHROMagar KPC (KPC+)", sous(as.numeric(T1$sang_kpc), T1$sang_fait)),
  ligne("      Carbapenemase gene (PCR)", sous(as.numeric(T1$sang_gene), T1$sang_fait)),
  titre("Stool (intestinal carriage)"),
  ligne("   Stool sample collected", as.numeric(T1$selles_fait)),
  ligne("   E. coli and/or K. pneumoniae", sous(as.numeric(T1$selles_KE), T1$selles_fait)),
  ligne("      K. pneumoniae", sous(as.numeric(T1$selles_Kp), T1$selles_fait)),
  ligne("      E. coli", sous(as.numeric(T1$selles_Ec), T1$selles_fait)),
  ligne("      ESBL producer", sous(as.numeric(T1$selles_esbl), T1$selles_fait)),
  ligne("      Growth on CHROMagar KPC (KPC+)", sous(as.numeric(T1$selles_kpc), T1$selles_fait)),
  ligne("      Carbapenemase gene (PCR)", sous(as.numeric(T1$selles_gene), T1$selles_fait)))
names(tab1) <- c("Characteristic", sprintf("Total\n(N = %d)", nrow(T1)), sprintf("Died\n(n = %d)", sum(grp_d)),
                 sprintf("Survived\n(n = %d)", sum(!grp_d)), "p-value")
write.csv(tab1, file.path(SORTIE, "tableaux", "Table1.csv"), row.names = FALSE, fileEncoding = "UTF-8")
titres_l <- which(tab1[[2]] == "")
ft <- flextable(tab1) %>%
  set_caption(caption = as_paragraph(as_b("Table 1. "), "Characteristics and microbiological results of neonates with suspected sepsis, overall and by outcome")) %>%
  bold(i = titres_l, j = 1) %>% bg(i = titres_l, bg = "#f1f0ec") %>% bold(part = "header") %>%
  align(j = 2:5, align = "center", part = "all") %>% fontsize(size = 9, part = "all") %>% font(fontname = "Times New Roman", part = "all") %>%
  italic(i = grep("coli|pneumoniae", tab1$Characteristic), j = 1) %>%
  width(j = 1, width = 3.1) %>% width(j = 2:4, width = 1.15) %>% width(j = 5, width = 0.7) %>%
  border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
  hline(i = 1, border = fp_border(width = 0.6), part = "header") %>%
  add_footer_lines(c("Values are n/N (%), where N is the number of neonates with available data (for microbiological results, the number with the corresponding specimen), unless stated otherwise.",
                     "p-values: Fisher's exact test (Wilcoxon rank-sum test for age); exploratory, not adjusted for multiple comparisons.",
                     "HLD, Laquintinie Hospital of Douala; HGD, Douala General Hospital; HGOPED, Douala Gynaeco-Obstetric and Paediatric Hospital; ESBL, extended-spectrum β-lactamase; IQR, interquartile range. Carbapenemase genes: blaNDM, blaVIM, blaKPC, blaOXA-48.")) %>%
  fontsize(size = 8, part = "footer") %>% font(fontname = "Times New Roman", part = "all") %>%
  padding(padding.top = 0.8, padding.bottom = 0.8, part = "body") %>% fontsize(size = 8.5, part = "body")
save_as_docx(ft, path = file.path(SORTIE, "tableaux", "Table1.docx"), pr_section = prop_section(page_size = page_size(orient = "portrait")))
cat("\n===== TABLEAU 1 =====\n"); print(as.data.frame(tab1), right = FALSE)

# =============================================================================
# TABLEAU 2 (Word, paysage) : facteurs associés – odds ratios unifiés
#   Régression logistique pénalisée de Firth (fonction firth() ci-dessous) : OR finis même avec une case vide
#   et biais réduit pour les petits effectifs. Univariée pour le décès et la bactériémie à Kp
#   (13–15 événements) ; pour le portage digestif, OR ajusté sur le jour de vie et l'hôpital.
# =============================================================================
qv <- function(motif) quest[[col(quest, motif)]]
clin2 <- quest %>% transmute(
  ID_Patient = str_trim(ID_Patient),
  apgar5   = case_when(grepl("\\]6 ; 10\\]", qv("Apgar_ 5")) ~ 0, grepl("\\]3 ; 6\\]|\\]0 ; 3\\]", qv("Apgar_ 5")) ~ 1, TRUE ~ NA_real_),
  allait   = case_when(grepl("exclusif", qv("^Type_Alimentation")) ~ 1, !is.na(qv("^Type_Alimentation")) ~ 0, TRUE ~ NA_real_),
  tetee1h  = oui_non(qv("premi.re t.t.e")),
  photo    = oui_non(qv("phototh.rapie")),
  detresse = num(qv("^D.tresse")),
  fievre_pp = num(qv("^Fi.vre peripartale")),
  liquide  = case_when(grepl("^Clair", qv("^Aspect du liquide")) ~ 0, !is.na(qv("^Aspect du liquide")) ~ 1, TRUE ~ NA_real_),
  mains    = case_when(qv("^lavez-vous les mains") == "Toujours" ~ 1, !is.na(qv("^lavez-vous les mains")) ~ 0, TRUE ~ NA_real_)) %>%
  group_by(ID_Patient) %>% slice_tail(n = 1) %>% ungroup()
kp_pat <- iso %>% group_by(ID_Patient) %>% summarise(
  selles_Kp_esbl = any(spec == "selles" & sp %in% "Kp" & esbl),
  selles_Kp_cp   = any(spec == "selles" & sp %in% "Kp" & carba_gene), .groups = "drop")
T2 <- T1 %>% left_join(clin2, by = "ID_Patient") %>% left_join(kp_pat, by = "ID_Patient") %>%
  left_join(quest %>% transmute(ID_Patient = str_trim(ID_Patient), service = Service) %>% group_by(ID_Patient) %>% slice_tail(n = 1) %>% ungroup(),
            by = "ID_Patient") %>%
  mutate(hld = as.numeric(site == "HLD"),
         hopital = factor(site, c("HLD", "HGD", "HGOPED")),
         # unité : Int = nouveau-nés nés dans l'hôpital (inborn), Ext = nés ailleurs (outborn), Préma = unité des prématurés ;
         # « Néonatologie » sans précision (HGD, n = 6) → manquant
         unite = factor(case_when(grepl("Pr.ma", service) ~ "Preterm unit", grepl("Ext", service) ~ "Outborn unit",
                                  grepl("Int", service) ~ "Inborn unit", TRUE ~ NA_character_),
                        c("Inborn unit", "Outborn unit", "Preterm unit")),
         y_deces  = deces,
         y_sangpos = ifelse(sang_fait, as.numeric(sang_pos), NA),
         y_sangKp = ifelse(sang_fait, as.numeric(sang_Kp), NA),
         y_esblKp = ifelse(selles_fait, as.numeric(selles_Kp_esbl), NA),
         y_cpKp   = ifelse(selles_fait, as.numeric(selles_Kp_cp), NA))
for (v in c("male", "eos", "premature", "lbw", "apgar5", "hosp48", "atb_avant", "oxygene", "transfu", "photo", "allait", "tetee1h",
            "cesar", "prom", "inf_mat", "fievre_pp", "mains"))
  T2[[v]] <- factor(T2[[v]], c(0, 1), c("No", "Yes"))
# exposition : variable, libellé, bloc, niveau de référence
expo <- tribble(~var, ~lab, ~bloc, ~ref,
  "hopital", "Hospital", "Setting", "HLD",
  "unite", "Neonatal unit", "Setting", "Inborn unit",
  "male", "Male sex", "Neonate", "No",
  "eos", "Early-onset (sampled at ≤3 days of life)", "Neonate", "No",
  "premature", "Preterm (<37 weeks)", "Neonate", "No",
  "lbw", "Low birth weight (<2500 g)", "Neonate", "No",
  "apgar5", "Apgar score at 5 min ≤6", "Neonate", "No",
  "hosp48", "Hospital stay >48 h before sampling", "Care", "No",
  "atb_avant", "Antibiotics before sampling", "Care", "No",
  "oxygene", "Oxygen therapy", "Care", "No",
  "transfu", "Blood transfusion", "Care", "No",
  "photo", "Phototherapy", "Care", "No",
  "allait", "Exclusive breastfeeding", "Care", "No",
  "tetee1h", "First feed within 1 h of birth", "Care", "No",
  "cesar", "Caesarean section", "Mother / delivery", "No",
  "prom", "Prelabour rupture of membranes", "Mother / delivery", "No",
  "inf_mat", "Maternal infection (pregnancy/delivery)", "Mother / delivery", "No",
  "fievre_pp", "Peripartum fever", "Mother / delivery", "No",
  "mains", "Mother always washes hands before care", "Mother / delivery", "No")
lab_niv <- c(HLD = "Laquintinie (HLD)", HGD = "Douala General (HGD)", HGOPED = "Gynaeco-Obstetric and Paediatric (HGOPED)")
issues <- tribble(~y, ~nom, ~ajust,
  "y_deces", "Death", FALSE,
  "y_sangpos", "Positive blood culture (any organism)", FALSE,
  "y_sangKp", "K. pneumoniae bacteraemia", FALSE,
  "y_esblKp", "Stool ESBL-K. pneumoniae", TRUE,
  "y_cpKp", "Stool carbapenemase-producing K. pneumoniae", TRUE)
fmt_p2 <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# Firth = maximisation de la log-vraisemblance pénalisée l(β) + ½·log|I(β)| (Firth 1993) ;
# IC à 95 % par profil de vraisemblance pénalisée et p par test du rapport de vraisemblance pénalisé (Heinze & Schemper 2002),
# comme le package logistf (méthode de référence pour les IC et les p).
pll <- function(beta, X, y) { eta <- as.vector(X %*% beta); pr <- plogis(eta); w <- pr * (1 - pr)
  sum(y * eta - log1p(exp(eta))) + 0.5 * as.numeric(determinant(crossprod(X * sqrt(w)), logarithm = TRUE)$modulus) }
fit_pen <- function(X, y, fixe = NULL, val = 0) {
  libres <- setdiff(seq_len(ncol(X)), fixe)
  f <- function(b) { beta <- numeric(ncol(X)); beta[libres] <- b; if (!is.null(fixe)) beta[fixe] <- val; -pll(beta, X, y) }
  o <- optim(rep(0, length(libres)), f, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
  list(par = o$par, ll = -o$value) }
firth <- function(X, y, j) {
  full <- fit_pen(X, y); b <- full$par[j]
  dev <- function(v) 2 * (full$ll - fit_pen(X, y, j, v)$ll); cr <- qchisq(0.95, 1)
  lo <- tryCatch(uniroot(function(v) dev(v) - cr, c(b - 20, b))$root, error = function(e) NA)
  hi <- tryCatch(uniroot(function(v) dev(v) - cr, c(b, b + 20))$root, error = function(e) NA)
  c(b = b, lo = lo, hi = hi, p = pchisq(max(dev(0), 0), 1, lower.tail = FALSE)) }
fmt_or <- function(r) if (is.na(r[["b"]])) "–" else
  sprintf("%.2f (%.2f–%s)", exp(r[["b"]]), exp(r[["lo"]]), ifelse(exp(r[["hi"]]) > 999, ">999", sprintf("%.2f", exp(r[["hi"]]))))
# une ligne par niveau : n/N (%), OR (IC 95 %), p, et aOR pour le portage digestif
res2 <- map_dfr(seq_len(nrow(expo)), function(i) {
  v <- expo$var[i]; ref <- expo$ref[i]
  map_dfr(seq_len(nrow(issues)), function(j) {
    d <- T2 %>% transmute(y = .data[[issues$y[j]]], x = droplevels(relevel(factor(.data[[v]]), ref)), age, hld) %>% filter(!is.na(y), !is.na(x))
    niveaux <- levels(d$x)
    X <- model.matrix(~ x, d)
    covar <- if (v == "hopital") ~ x + age else if (v == "eos") ~ x + hld else ~ x + age + hld
    da <- filter(d, !is.na(age)); Xa <- model.matrix(covar, da)
    map_dfr(niveaux, function(nv) {
      k <- sum(d$y[d$x == nv]); n <- sum(d$x == nv)
      if (nv == ref) return(tibble(var = v, niveau = nv, issue = issues$nom[j], npc = sprintf("%d/%d (%.0f)", k, n, 100 * k / n),
                                   or = "1 (ref.)", p = "", aor = if (issues$ajust[j]) "1 (ref.)" else NA, ap = if (issues$ajust[j]) "" else NA, p_num = NA, ap_num = NA))
      u <- firth(X, d$y, match(paste0("x", nv), colnames(X)))
      a <- if (issues$ajust[j]) firth(Xa, da$y, match(paste0("x", nv), colnames(Xa))) else c(b = NA, lo = NA, hi = NA, p = NA)
      tibble(var = v, niveau = nv, issue = issues$nom[j], npc = sprintf("%d/%d (%.0f)", k, n, 100 * k / n),
             or = fmt_or(u), p = fmt_p2(u[["p"]]),
             aor = if (issues$ajust[j]) fmt_or(a) else NA, ap = if (issues$ajust[j]) fmt_p2(a[["p"]]) else NA,
             p_num = u[["p"]], ap_num = a[["p"]])
    })
  })
})
write.csv(res2, file.path(SORTIE, "tableaux", "Tables2_3_odds_ratios_long.csv"), row.names = FALSE, fileEncoding = "UTF-8")
nev <- function(y) { d <- T2[[y]]; sprintf("%d/%d", sum(d, na.rm = TRUE), sum(!is.na(d))) }
# construction d'un tableau Word paysage pour un ensemble d'issues
construire <- function(iss, numero, titre, notes, fichier) {
  ajust <- issues$ajust[match(iss, issues$nom)]
  cols <- unlist(lapply(seq_along(iss), function(k) if (ajust[k]) c("npc", "or", "p", "aor", "ap") else c("npc", "or", "p")))
  tabl <- bind_rows(lapply(seq_len(nrow(expo)), function(i) {
    r <- res2 %>% filter(var == expo$var[i], issue %in% iss)
    niv <- unique(r$niveau); niv <- c(expo$ref[i], setdiff(niv, expo$ref[i]))
    corps <- map_dfr(niv, function(nv) {
      ligne <- tibble(Exposure = paste0("   ", ifelse(expo$var[i] == "hopital", lab_niv[nv], nv)))
      for (k in seq_along(iss)) { rr <- r %>% filter(niveau == nv, issue == iss[k])
        vals <- if (ajust[k]) c(rr$npc, rr$or, rr$p, rr$aor, rr$ap) else c(rr$npc, rr$or, rr$p)
        nm <- paste0(k, "_", if (ajust[k]) c("npc", "or", "p", "aor", "ap") else c("npc", "or", "p"))
        for (m in seq_along(vals)) ligne[[nm[m]]] <- vals[m] }
      ligne })
    bind_rows(tibble(Exposure = expo$lab[i]), corps)
  })) %>% mutate(across(everything(), ~ replace_na(.x, "")))
  blocs <- unique(expo$bloc)
  tabl <- bind_rows(lapply(blocs, function(b) { vs <- expo$lab[expo$bloc == b]
    debut <- which(tabl$Exposure %in% vs); idx <- unlist(lapply(debut, function(s) { e <- s + 1; while (e <= nrow(tabl) && grepl("^   ", tabl$Exposure[e])) e <- e + 1; s:(e - 1) }))
    bind_rows(tibble(Exposure = toupper(b)), tabl[idx, ]) })) %>% mutate(across(everything(), ~ replace_na(.x, "")))
  sous <- unlist(lapply(seq_along(iss), function(k) if (ajust[k]) c("n/N (%)", "OR (95% CI)", "p", "aOR (95% CI)", "p") else c("n/N (%)", "OR (95% CI)", "p")))
  larg <- sapply(seq_along(iss), function(k) if (ajust[k]) 5 else 3)
  entetes <- sapply(seq_along(iss), function(k) sprintf("%s\n(%s)", iss[k], nev(issues$y[issues$nom == iss[k]])))
  ft <- flextable(tabl) %>% set_header_labels(values = setNames(as.list(c("Exposure", sous)), names(tabl))) %>%
    add_header_row(values = c("", entetes), colwidths = c(1, larg)) %>%
    set_caption(caption = as_paragraph(as_b(paste0("Table ", numero, ". ")), titre)) %>%
    bold(part = "header") %>% align(j = 2:ncol(tabl), align = "center", part = "all") %>%
    font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 8, part = "all") %>% fontsize(size = 7.5, part = "body")
  lt <- which(!grepl("^   ", tabl$Exposure)); lb <- which(tabl$Exposure %in% toupper(blocs))
  ft <- ft %>% bold(i = lt, j = 1) %>% bg(i = lb, bg = "#e8e6e0") %>% italic(i = which(grepl("ref\\.", apply(tabl, 1, paste, collapse = " "))), j = 1)
  # gras si p < 0,05
  pos <- 2
  for (k in seq_along(iss)) {
    for (cc in if (ajust[k]) list(c("or", "p"), c("aor", "ap")) else list(c("or", "p"))) {
      jcol <- match(paste0(k, "_", cc), names(tabl))
      pv <- suppressWarnings(as.numeric(sub("<", "", tabl[[jcol[2]]])))
      ii <- which(!is.na(pv) & pv < 0.05); if (length(ii)) ft <- bold(ft, i = ii, j = jcol)
    }
  }
  sep <- cumsum(c(1, larg))[-length(larg) - 1]
  ft <- ft %>% border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
    hline(i = 1, j = 2:ncol(tabl), border = fp_border(width = 0.6), part = "header") %>%
    vline(j = sep, border = fp_border(width = 0.4, color = "#bdbbb4"), part = "all") %>%
    width(j = 1, width = 2.6) %>%
    width(j = grep("_npc$", names(tabl)), width = 0.85) %>% width(j = grep("_(or|aor)$", names(tabl)), width = 1.15) %>%
    width(j = grep("_(p|ap)$", names(tabl)), width = 0.45) %>%
    padding(padding.top = 0.2, padding.bottom = 0.2, part = "body") %>% height_all(height = 0.16, part = "body") %>% hrule(rule = "exact", part = "body") %>%
    add_footer_lines(notes) %>% fontsize(size = 7, part = "footer") %>% font(fontname = "Times New Roman", part = "footer") %>% padding(padding.top = 0, padding.bottom = 0, part = "footer")
  write.csv(tabl, file.path(SORTIE, "tableaux", fichier), row.names = FALSE, fileEncoding = "UTF-8")
  list(tabl = tabl, ft = ft)
}
note_commune <- c(
  "n/N (%): neonates with the outcome / neonates in the category with data for both the exposure and the outcome (row percentage). OR, odds ratio vs the reference category (ref.); Firth penalised logistic regression with profile penalised-likelihood 95% CI and penalised likelihood-ratio test p-values. Bold: p < 0.05.",
  "Neonatal unit: inborn = neonates born in the hospital; outborn = neonates admitted from another facility or from home; general neonatology ward of HGD (n = 6) not classified. Hospital stay >48 h recorded for 4 neonates sampled on day 1 set to missing. \"Don't know\" treated as missing.",
  "Not analysed: thermoregulation disorder (coding combined fever and hypothermia), invasive procedure (101/103 exposed), respiratory distress (38/39), amniotic fluid aspect (16 with data). Exploratory analysis, no correction for multiple comparisons; twins analysed as independent observations.")
tS2a <- construire(c("Death", "Positive blood culture (any organism)", "K. pneumoniae bacteraemia"), "S2a",
  "Factors associated with death, culture-proven sepsis and K. pneumoniae bacteraemia among neonates with suspected sepsis",
  c(note_commune[1], "Death: all sampled neonates (N = 107). Positive blood culture and K. pneumoniae bacteraemia: neonates with a blood culture (N = 102); K. pneumoniae bacteraemia is compared with all other blood culture results (negative or other organism). Unadjusted analysis only (15, 28 and 13 events).",
    note_commune[2:3], "HLD, Laquintinie Hospital; HGD, Douala General Hospital; HGOPED, Douala Gynaeco-Obstetric and Paediatric Hospital."),
  "TableS2a_odds_ratios_detailed.csv")
tS2b <- construire(c("Stool ESBL-K. pneumoniae", "Stool carbapenemase-producing K. pneumoniae"), "S2b",
  "Factors associated with intestinal carriage of ESBL-producing and carbapenemase-producing K. pneumoniae (neonates with a stool sample)",
  c(note_commune[1], "Neonates with a stool sample (N = 57). aOR, odds ratio adjusted for day of life at sampling (continuous) and hospital (HLD vs others); hospital row adjusted for day of life only; early-onset row adjusted for hospital only. Carbapenemase: blaNDM, blaVIM, blaKPC or blaOXA-48 detected by PCR in a K. pneumoniae isolate.",
    "Low birth weight and the preterm unit largely overlap (17 of the 21 low-birth-weight neonates with a stool sample were in the preterm unit), so their associations cannot be separated.",
    note_commune[2:3], "ESBL, extended-spectrum β-lactamase; HLD, Laquintinie Hospital; HGD, Douala General Hospital; HGOPED, Douala Gynaeco-Obstetric and Paediatric Hospital."),
  "TableS2b_odds_ratios_detailed.csv")
paysage <- prop_section(page_size = page_size(orient = "landscape"), page_margins = page_mar(left = 0.5, right = 0.5, top = 0.4, bottom = 0.4, header = 0.2, footer = 0.2))
save_as_docx(`Table S2a` = tS2a$ft, `Table S2b` = tS2b$ft, path = file.path(SORTIE, "tableaux", "TableS2_odds_ratios_detailed.docx"), pr_section = paysage)
cat("\n===== TABLEAUX 2–3 =====\n"); print(as.data.frame(res2 %>% select(var, niveau, issue, npc, or, p, aor, ap)), right = FALSE)
# =============================================================================
# TABLEAU 2 (compact, paysage) : une ligne par exposition, 4 issues
# =============================================================================
iss4 <- c("Death", "K. pneumoniae bacteraemia", "Stool ESBL-K. pneumoniae", "Stool carbapenemase-producing K. pneumoniae")
cle <- c("d", "k", "e", "c")
lignes_c <- bind_rows(lapply(seq_len(nrow(expo)), function(i) {
  v <- expo$var[i]; r <- res2 %>% filter(var == v, issue %in% iss4)
  niv <- setdiff(unique(r$niveau), expo$ref[i])
  binaire <- identical(sort(c(expo$ref[i], niv)), c("No", "Yes"))
  une <- function(nv, lab) { l <- tibble(bloc = expo$bloc[i], Exposure = lab)
    for (k in seq_along(iss4)) { rr <- r %>% filter(niveau == nv, issue == iss4[k])
      l[[paste0(cle[k], "_or")]] <- rr$or; l[[paste0(cle[k], "_p")]] <- rr$p
      if (k >= 3) { l[[paste0(cle[k], "_aor")]] <- rr$aor; l[[paste0(cle[k], "_ap")]] <- rr$ap } }
    l }
  if (binaire) une("Yes", paste0("   ", expo$lab[i])) else
    bind_rows(tibble(bloc = expo$bloc[i], Exposure = sprintf("   %s (ref. %s)", expo$lab[i], ifelse(v == "hopital", "Laquintinie", tolower(expo$ref[i])))),
              bind_rows(lapply(niv, function(nv) une(nv, paste0("      ", ifelse(v == "hopital", lab_niv[nv], nv))))))
}))
tab2c <- bind_rows(lapply(unique(lignes_c$bloc), function(b) bind_rows(tibble(Exposure = b), lignes_c %>% filter(bloc == b) %>% select(-bloc)))) %>%
  mutate(across(everything(), ~ replace_na(.x, "")))
write.csv(tab2c, file.path(SORTIE, "tableaux", "Table2_odds_ratios.csv"), row.names = FALSE, fileEncoding = "UTF-8")
titres2 <- which(tab2c$Exposure %in% unique(expo$bloc))
ft2 <- flextable(tab2c) %>%
  set_header_labels(Exposure = "Exposure", d_or = "OR (95% CI)", d_p = "p", k_or = "OR (95% CI)", k_p = "p",
                    e_or = "OR (95% CI)", e_p = "p", e_aor = "aOR (95% CI)", e_ap = "p",
                    c_or = "OR (95% CI)", c_p = "p", c_aor = "aOR (95% CI)", c_ap = "p") %>%
  add_header_row(values = c("", sprintf("Death\n(%s neonates)", nev("y_deces")),
                            sprintf("K. pneumoniae bacteraemia\n(%s blood cultures)", nev("y_sangKp")),
                            sprintf("Stool ESBL-producing K. pneumoniae\n(%s stool samples)", nev("y_esblKp")),
                            sprintf("Stool carbapenemase-producing K. pneumoniae\n(%s stool samples)", nev("y_cpKp"))),
                 colwidths = c(1, 2, 2, 4, 4)) %>%
  set_caption(caption = as_paragraph(as_b("Table 2. "), "Factors associated with death, K. pneumoniae bacteraemia and intestinal carriage of ESBL- and carbapenemase-producing K. pneumoniae")) %>%
  bold(part = "header") %>% italic(i = 1, j = 4:13, part = "header") %>%
  bold(i = titres2, j = 1) %>% bg(i = titres2, bg = "#f1f0ec") %>%
  align(j = 2:13, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 8, part = "all") %>% fontsize(size = 7.5, part = "body") %>%
  width(j = 1, width = 2.25) %>% width(j = c(2, 4, 6, 8, 10, 12), width = 1.06) %>% width(j = c(3, 5, 7, 9, 11, 13), width = 0.4) %>%
  border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
  hline(i = 1, j = 2:13, border = fp_border(width = 0.6), part = "header") %>%
  vline(j = c(1, 3, 5, 9), border = fp_border(width = 0.4, color = "#bdbbb4"), part = "all") %>%
  padding(padding.top = 0.2, padding.bottom = 0.2, part = "body") %>% height_all(height = 0.16, part = "body") %>% hrule(rule = "exact", part = "body")
for (cc in list(c("d_or", "d_p"), c("k_or", "k_p"), c("e_or", "e_p"), c("e_aor", "e_ap"), c("c_or", "c_p"), c("c_aor", "c_ap"))) {
  pv <- suppressWarnings(as.numeric(sub("<", "", tab2c[[cc[2]]]))); ii <- which(!is.na(pv) & pv < 0.05)
  if (length(ii)) ft2 <- bold(ft2, i = ii, j = cc)
}
ft2 <- ft2 %>% add_footer_lines(c(
  "OR, unadjusted odds ratio (exposed vs not exposed, or vs the reference category); aOR, adjusted odds ratio. Firth penalised logistic regression with profile penalised-likelihood 95% CI and penalised likelihood-ratio test p-values. Bold: p < 0.05. Numbers of neonates with each outcome in each category are given in Table S2.",
  "Death (all sampled neonates) and K. pneumoniae bacteraemia (neonates with a blood culture; compared with all other results): unadjusted only (15 and 13 events). Stool outcomes: aOR adjusted for day of life at sampling and hospital (Laquintinie vs others); hospital rows adjusted for day of life only; early-onset row for hospital only.",
  "Inborn unit: neonates born in the hospital; outborn unit: admitted from another facility or from home. Low birth weight and the preterm unit largely overlap (17 of the 21 low-birth-weight neonates with a stool sample were in the preterm unit). \"Don't know\" and 4 impossible values of hospital stay (>48 h but sampled on day 1) treated as missing.",
  "Exploratory analysis without correction for multiple comparisons. ESBL, extended-spectrum β-lactamase; carbapenemase genes: blaNDM, blaVIM, blaKPC, blaOXA-48 (PCR); HGD, Douala General Hospital; HGOPED, Douala Gynaeco-Obstetric and Paediatric Hospital.")) %>%
  fontsize(size = 7, part = "footer") %>% font(fontname = "Times New Roman", part = "footer") %>% padding(padding.top = 0, padding.bottom = 0, part = "footer")
save_as_docx(ft2, path = file.path(SORTIE, "tableaux", "Table2_odds_ratios.docx"), pr_section = paysage)

# =============================================================================
# TABLEAU S1 : données manquantes (population analysée = 107 nouveau-nés prélevés)
# =============================================================================
qd <- quest %>% mutate(ID_Patient = str_trim(ID_Patient)) %>% group_by(ID_Patient) %>% slice_tail(n = 1) %>% ungroup()
qd <- tibble(ID_Patient = pat$ID_Patient) %>% left_join(qd, by = "ID_Patient")
vars_s1 <- tribble(~motif, ~lab, ~bloc,
  "^.ge_gestationnel", "Gestational age", "Neonate",
  "^poids", "Birth weight", "Neonate",
  "Apgar_ 5", "Apgar score at 5 min", "Neonate",
  "^Dur.e_hospi", "Hospital stay before sampling", "Neonate",
  "sous oxyg", "Oxygen therapy", "Neonate",
  "transfusion", "Blood transfusion", "Neonate",
  "phototh.rapie", "Phototherapy", "Neonate",
  "^Type_Alimentation", "Type of feeding", "Neonate",
  "premi.re t.t.e", "First feed within 1 h of birth", "Neonate",
  "^Trouble_ thermor", "Thermoregulation disorder", "Neonate",
  "^Comment avait", "Mode of delivery", "Mother / delivery",
  "rupture pr.matur.e", "Prelabour rupture of membranes", "Mother / delivery",
  "La m.re a-t-elle pr.sent. une infection", "Maternal infection", "Mother / delivery",
  "^Fi.vre peripartale", "Peripartum fever", "Mother / delivery",
  "^lavez-vous les mains", "Mother's hand washing before care", "Mother / delivery",
  "^Revenu", "Monthly household income", "Socio-demographic",
  "^Quartier", "District of residence", "Socio-demographic",
  "^Niveau d", "Mother's/guardian's education", "Socio-demographic",
  "^Statut matrimonial", "Marital status", "Socio-demographic",
  "^.ge du parent", "Age of parent or guardian", "Socio-demographic",
  "^Profession", "Occupation", "Socio-demographic",
  "source d.eau", "Drinking-water source", "Socio-demographic")
nsp <- function(x) grepl("ne sais pas|je ne sais|^na$", str_to_lower(str_trim(x)))
s1 <- map_dfr(seq_len(nrow(vars_s1)), function(i) {
  x <- qd[[col(quest, vars_s1$motif[i])]]
  manq <- is.na(x) | str_trim(x) == ""; dk <- !manq & nsp(x)
  tibble(bloc = vars_s1$bloc[i], Variable = vars_s1$lab[i],
         `Not recorded, n (%)` = sprintf("%d (%.0f)", sum(manq), 100 * mean(manq)),
         `"Don't know" / not applicable, n` = as.character(sum(dk)),
         `Available, n (%)` = sprintf("%d (%.0f)", sum(!manq & !dk), 100 * mean(!manq & !dk)))
})
s1 <- bind_rows(tibble(bloc = "Neonate", Variable = "Age at sampling (laboratory records)",
                       `Not recorded, n (%)` = sprintf("%d (%.0f)", sum(is.na(pat$age)), 100 * mean(is.na(pat$age))),
                       `"Don't know" / not applicable, n` = "0",
                       `Available, n (%)` = sprintf("%d (%.0f)", sum(!is.na(pat$age)), 100 * mean(!is.na(pat$age)))), s1)
s1t <- bind_rows(lapply(unique(s1$bloc), function(b) bind_rows(tibble(Variable = b), s1 %>% filter(bloc == b) %>% select(-bloc) %>% mutate(Variable = paste0("   ", Variable))))) %>%
  mutate(across(everything(), ~ replace_na(.x, "")))
write.csv(s1t, file.path(SORTIE, "tableaux", "TableS1_missing_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")
tS1 <- flextable(s1t) %>%
  set_caption(caption = as_paragraph(as_b("Table S1. "), sprintf("Completeness of questionnaire data among the %d sampled neonates", nrow(pat)))) %>%
  bold(part = "header") %>% bold(i = which(!grepl("^   ", s1t$Variable)), j = 1) %>% bg(i = which(!grepl("^   ", s1t$Variable)), bg = "#f1f0ec") %>%
  align(j = 2:4, align = "center", part = "all") %>% font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 9, part = "all") %>%
  width(j = 1, width = 3) %>% width(j = 2:4, width = 1.4) %>%
  border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
  add_footer_lines(c(sprintf("%d neonates were sampled without a questionnaire and are counted as not recorded for all questionnaire variables. Percentages use the %d sampled neonates as denominator.", length(sans_q), nrow(pat)),
                     "Analyses were complete-case for each variable; \"don't know\" answers were treated as missing. Income was not analysed as an exposure because of the proportion of missing data.")) %>%
  fontsize(size = 8, part = "footer")

# =============================================================================
# TABLEAU S3 : résistance aux antibiotiques par espèce et prélèvement (isolats testés)
# =============================================================================
Kd3 <- Kd %>% mutate(cellule = sprintf("%d/%d (%.0f)", k, n, 100 * p), colonne = paste(espece, prelevement, sep = " – ")) %>%
  select(classe, nom, atb, colonne, cellule) %>%
  pivot_wider(names_from = colonne, values_from = cellule) %>%
  mutate(nom = as.character(nom), ordre = match(atb, classes$atb)) %>% arrange(ordre)
cols3 <- c("K. pneumoniae – Stool", "K. pneumoniae – Blood", "E. coli – Stool", "E. coli – Blood")
s3 <- bind_rows(lapply(unique(as.character(Kd3$classe)), function(cl) bind_rows(tibble(Antibiotic = cl),
  Kd3 %>% filter(classe == cl) %>% transmute(Antibiotic = sprintf("   %s (%s)", nom, atb), !!!syms(cols3))))) %>%
  mutate(across(everything(), ~ replace_na(.x, "–")))
for (cn in cols3) s3[[cn]][!grepl("^   ", s3$Antibiotic)] <- ""
n3 <- sapply(cols3, function(cn) { x <- Kd %>% filter(paste(espece, prelevement, sep = " – ") == cn); max(x$n) })
write.csv(s3, file.path(SORTIE, "tableaux", "TableS3_AST.csv"), row.names = FALSE, fileEncoding = "UTF-8")
tS3 <- flextable(s3) %>%
  set_header_labels(values = setNames(as.list(c("Antibiotic", sprintf("%s\n(n = %d)", sub(" – ", "\n", cols3), n3))), names(s3))) %>%
  set_caption(caption = as_paragraph(as_b("Table S3. "), "Resistance of K. pneumoniae and E. coli isolates to 13 antibiotics, by specimen")) %>%
  bold(part = "header") %>% italic(j = 2:5, part = "header") %>% bold(i = which(!grepl("^   ", s3$Antibiotic)), j = 1) %>%
  bg(i = which(!grepl("^   ", s3$Antibiotic)), bg = "#f1f0ec") %>%
  align(j = 2:5, align = "center", part = "all") %>% font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 9, part = "all") %>%
  width(j = 1, width = 2.8) %>% width(j = 2:5, width = 1.15) %>%
  border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
  add_footer_lines(paste0("Values are resistant isolates / isolates tested (%). Disc diffusion on Mueller–Hinton agar interpreted with EUCAST 2025 breakpoints; \"susceptible, increased exposure\" counted as not resistant. Susceptibility testing was performed on one isolate per species and specimen per neonate; ", sum(n3), " isolates were tested, ", sum(iso$sp %in% KE & !is.na(iso$IMI) & iso$kpcph), " of which grew on CHROMagar KPC.")) %>%
  fontsize(size = 8, part = "footer")

# =============================================================================
# TABLEAU S4 : gènes de résistance par espèce et prélèvement
# =============================================================================
gcols <- c(NDM = "blaNDM", VIM = "blaVIM", KPC_gene = "blaKPC", OXA48 = "blaOXA-48", CTXM = "blaCTX-M", TEM = "blaTEM")
Gt <- iso %>% filter(sp %in% KE, gene_teste) %>% mutate(espece = ifelse(sp == "Kp", "K. pneumoniae", "E. coli"), prel = ifelse(spec == "sang", "Blood", "Stool"))
cell_g <- function(x) sprintf("%d/%d (%.0f)", sum(x %in% 1), sum(!is.na(x)), 100 * sum(x %in% 1) / max(sum(!is.na(x)), 1))
s4 <- bind_rows(
  Gt %>% group_by(espece, prel) %>% summarise(n = n(), across(all_of(names(gcols)), cell_g), .groups = "drop"),
  Gt %>% group_by(espece) %>% summarise(prel = "All", n = n(), across(all_of(names(gcols)), cell_g), .groups = "drop"),
  Gt %>% summarise(espece = "Both species", prel = "All", n = n(), across(all_of(names(gcols)), cell_g))) %>%
  mutate(espece = factor(espece, c("K. pneumoniae", "E. coli", "Both species")), prel = factor(prel, c("Blood", "Stool", "All"))) %>%
  arrange(espece, prel) %>% mutate(espece = as.character(espece), prel = as.character(prel))
s4$espece[duplicated(s4$espece)] <- ""
names(s4) <- c("Species", "Specimen", "Isolates tested", unname(gcols))
s4 <- s4 %>% mutate(`Isolates tested` = as.character(`Isolates tested`))
write.csv(s4, file.path(SORTIE, "tableaux", "TableS4_resistance_genes.csv"), row.names = FALSE, fileEncoding = "UTF-8")
tS4 <- flextable(s4) %>%
  set_caption(caption = as_paragraph(as_b("Table S4. "), "Resistance genes detected by PCR in K. pneumoniae and E. coli isolates, by species and specimen")) %>%
  bold(part = "header") %>% italic(j = 4:9, part = "header") %>% italic(j = 1, part = "body") %>%
  bold(i = which(s4$Specimen == "All"), part = "body") %>%
  align(j = 2:9, align = "center", part = "all") %>% font(fontname = "Times New Roman", part = "all") %>% fontsize(size = 9, part = "all") %>%
  fontsize(size = 8, part = "all") %>% width(j = 1, width = 1.0) %>% width(j = 2, width = 0.6) %>% width(j = 3, width = 0.55) %>% width(j = 4:9, width = 0.7) %>%
  border_remove() %>% hline_top(border = fp_border(width = 1.2), part = "all") %>% hline_bottom(border = fp_border(width = 1.2), part = "all") %>%
  hline(i = which(s4$Specimen == "All"), border = fp_border(width = 0.5, color = "#bdbbb4"), part = "body") %>%
  add_footer_lines(c("Values are isolates positive / isolates with an interpretable PCR result for that gene (%); denominators differ between genes because not every gene was interpretable for every isolate.",
                     sprintf("PCR was performed on %d isolates (%d of them KPC-positive on CHROMagar KPC). blaNDM, blaVIM, blaKPC and blaOXA-48 encode carbapenemases; blaCTX-M and blaTEM encode β-lactamases (ESBL/penicillinase).",
                             nrow(Gt), sum(Gt$kpcph)))) %>%
  fontsize(size = 7.5, part = "footer")
save_as_docx(`Table S1` = tS1, path = file.path(SORTIE, "tableaux", "TableS1_tmp.docx"))
# un seul document pour les tableaux supplémentaires : S1, S3, S4 en portrait ; S2 en paysage (fichier séparé)
doc_s <- read_docx() %>%
  body_add_flextable(tS1) %>% body_add_break() %>%
  body_add_flextable(tS3) %>% body_add_break() %>%
  body_add_flextable(tS4)
print(doc_s, target = file.path(SORTIE, "tableaux", "TablesS1_S3_S4.docx"))
file.remove(file.path(SORTIE, "tableaux", "TableS1_tmp.docx"))

# =============================================================================
# FIGURES SUPPLÉMENTAIRES (sans titre ni légende dans l'image)
# =============================================================================
sauver(figK + labs(title = NULL, caption = NULL), "FigureS1_AST_resistance.png", 13, 5)
sauver(figG + labs(title = NULL, subtitle = NULL, caption = NULL), "FigureS2_ERIC_timeline.png", 12, 0.24 * nrow(eric) + 2.6)
sauver(figH + labs(title = NULL, subtitle = NULL, caption = NULL), "FigureS3_empirical_antibiotics.png", 13, 0.32 * n_distinct(Hd$ligne) + 2.2)
# figures principales également en PDF vectoriel
ggsave(file.path(SORTIE, "figures", "Figure1_flow_diagram.pdf"), figJ, width = 15, height = 8.2, device = cairo_pdf)
ggsave(file.path(SORTIE, "figures", "Figure2_grouped.pdf"), fig2, width = 15, height = 17, device = cairo_pdf)


# =============================================================================
# LÉGENDES DES FIGURES (Word) : titre + légende imprimés sous chaque figure
# =============================================================================
nA <- nrow(Dd); nA_na <- sum(pat$sang_fait & is.na(pat$age))
leg1 <- sprintf(paste(
  "Of %d neonates with suspected sepsis and a completed questionnaire, %d were not sampled (%d of whom died before sampling); %d further neonates were sampled without a questionnaire,",
  "giving %d sampled neonates, of whom %d (%.0f%%) died. Each outcome group is split by specimen (blood culture, stool), then by species (Klebsiella pneumoniae, Escherichia coli),",
  "resistance phenotype and carbapenemase/ESBL genes. A neonate may contribute to both the blood and the stool branch (%d deceased and %d surviving neonates had both specimens);",
  "deaths are counted once, at outcome level. Specimen boxes are at neonate level; species, phenotype and gene boxes are at isolate level.",
  "ESBL, extended-spectrum β-lactamase producer; KPC+, growth on CHROMagar KPC (screening medium for carbapenem-resistant Enterobacterales); genes, number positive/number tested by PCR (blaCTX-M, blaTEM, blaNDM, blaVIM, blaKPC, blaOXA-48)."),
  n_q, length(non_p), sum(dc_np == 1), length(sans_q), nrow(pat), sum(pat$deces), 100 * mean(pat$deces), both_d, both_s)
leg2 <- list(
  c("(A) ", sprintf(paste("Each mark represents one neonate with a blood culture (n = %d), plotted by day of life at sampling (x-axis) and blood culture result (y-axis; small vertical jitter to avoid overlap).",
    "Coloured dots: neonates who survived; black crosses (×): neonates who died. Purple shading: early-onset sepsis, defined as blood culture sampled at ≤3 days of life;",
    "blue shading: late-onset sepsis, defined as blood culture sampled at >3 days of life; the dashed vertical line marks the boundary between day 3 and day 4.%s"),
    nA, ifelse(nA_na > 0, sprintf(" %d %s with unknown age %s not shown.", nA_na, ifelse(nA_na == 1, "neonate", "neonates"), ifelse(nA_na == 1, "is", "are")), ""))),
  c("(B) ", sprintf(paste("Mortality according to the blood culture result: proportion of neonates who died, with Wilson 95%% confidence intervals.",
    "Mortality was higher with KPC+ E. coli/K. pneumoniae bacteraemia than with a negative blood culture (OR %.1f, 95%% CI %.1f–%.1f; Fisher's exact test p = %.3f; exploratory)."),
    ft_mort$estimate, ft_mort$conf.int[1], ft_mort$conf.int[2], ft_mort$p.value)),
  c("(C) ", paste("Early-onset (sampled at ≤3 days of life) vs late-onset (sampled at >3 days of life): proportion of neonates who died, with each blood culture result, and with ESBL-producing",
    "or KPC+ E. coli/K. pneumoniae in stool, with 95% confidence intervals. Denominators are the neonates of each group who had the relevant specimen; no difference was statistically significant.")),
  c("(D) ", paste("Percentage of K. pneumoniae and E. coli isolates resistant to each antibiotic, by outcome (died vs survived) and by onset (early vs late), stool and blood isolates pooled;",
    "n = number of isolates tested. Resistance categorised according to EUCAST 2025 breakpoints; \"susceptible, increased exposure\" counted as not resistant. Percentages based on fewer",
    "than 5 isolates (E. coli from deceased neonates, n = 2) should be interpreted with caution.")),
  c("", paste("AMP, ampicillin; AMC, amoxicillin–clavulanate; CFM, cefixime; CTX, cefotaxime; CAZ, ceftazidime; IMI, imipenem; MRP, meropenem; CN, gentamicin; TOB, tobramycin; AK, amikacin;",
    "CIP, ciprofloxacin; LEV, levofloxacin; SXT, trimethoprim–sulfamethoxazole; CoNS, coagulase-negative staphylococci; ESBL, extended-spectrum β-lactamase; KPC+, growth on CHROMagar KPC; OR, odds ratio.")))
tnr <- fp_text(font.family = "Times New Roman", font.size = 11)
tnr_b <- update(tnr, bold = TRUE); tnr_i <- update(tnr, italic = TRUE)
# met en italique les noms d'espèces dans un texte
par_esp <- function(prefixe, txt) {
  morceaux <- str_split(txt, "(?=(K\\. pneumoniae|E\\. coli|Klebsiella pneumoniae|Escherichia coli))|(?<=(K\\. pneumoniae|E\\. coli|Klebsiella pneumoniae|Escherichia coli))")[[1]]
  morceaux <- morceaux[morceaux != ""]
  elts <- lapply(morceaux, function(m) ftext(m, if (grepl("^(K\\. pneumoniae|E\\. coli|Klebsiella pneumoniae|Escherichia coli)$", m)) tnr_i else tnr))
  do.call(fpar, c(if (nchar(prefixe)) list(ftext(prefixe, tnr_b)) else list(), elts, list(fp_p = fp_par(line_spacing = 1.5, padding.bottom = 6))))
}
doc <- read_docx() %>%
  body_add_fpar(fpar(ftext("Figure legends", update(tnr, bold = TRUE, font.size = 14)))) %>%
  body_add_fpar(fpar(ftext("Figure 1. ", tnr_b), ftext("Study flow diagram: neonates with suspected sepsis, specimens, organisms, resistance phenotypes and resistance genes, by outcome.", tnr_b),
                     fp_p = fp_par(line_spacing = 1.5, padding.top = 12))) %>%
  body_add_fpar(par_esp("", leg1)) %>%
  body_add_fpar(fpar(ftext("Figure 2. ", tnr_b), ftext("Neonates with suspected sepsis: blood culture result, timing of onset, outcome and antimicrobial resistance.", tnr_b),
                     fp_p = fp_par(line_spacing = 1.5, padding.top = 18)))
for (l in leg2) doc <- body_add_fpar(doc, par_esp(l[1], l[2]))
paires_txt <- paste(apply(seg_id, 1, function(r) {
  A <- eric[eric$code == r[["a"]], ]; B <- eric[eric$code == r[["b"]], ]
  sprintf("%s (%s, %s) and %s (%s, %s), %d days apart", A$ID_Patient, A$site, ifelse(A$sang, "blood", "stool"),
          B$ID_Patient, B$site, ifelse(B$sang, "blood", "stool"), abs(as.integer(B$date - A$date))) }), collapse = "; ")
supp <- list(
  list("Figure S1. ", "Antimicrobial resistance of K. pneumoniae and E. coli isolates from stool and blood.",
       sprintf(paste("Percentage of isolates resistant to each antibiotic, by species (K. pneumoniae, left; E. coli, right) and specimen (darker bars, stool; lighter bars, blood); n = isolates tested. Antibiotics are grouped by class (dashed lines).",
                     "Disc diffusion interpreted with EUCAST 2025 breakpoints; \"susceptible, increased exposure\" counted as not resistant. Exact numbers are given in Table S3.",
                     "AMP, ampicillin; AMC, amoxicillin–clavulanate; CFM, cefixime; CTX, cefotaxime; CAZ, ceftazidime; IMI, imipenem; MRP, meropenem; CN, gentamicin; TOB, tobramycin; AK, amikacin; CIP, ciprofloxacin; LEV, levofloxacin; SXT, trimethoprim–sulfamethoxazole."))),
  list("Figure S2. ", "Timeline of the isolates typed by ERIC-PCR, by species and hospital.",
       paste("Each line is one isolate, placed at its sampling date and labelled with the neonate identifier, the ERIC code and the specimen (circles, stool; triangles, blood). Shaded bands separate the three hospitals.",
             "Red curves join isolates with identical ERIC profiles recovered from two different neonates; dashed curves join the blood and stool isolates of the same neonate; black open circles mark isolates from neonates who died.",
             sprintf("Identical profiles were found in three pairs of neonates: %s.", paires_txt))),
  list("Figure S3. ", "Empirical antibiotics received by neonates with E. coli or K. pneumoniae bacteraemia, compared with the susceptibility of the blood isolate.",
       sprintf(paste("One row per blood isolate. Bright colours: antibiotic given before the culture result (red, isolate resistant; green, isolate susceptible; grey, not tested); pale colours: antibiotic not given (susceptibility only).",
                     "Outcome and day of life at sampling are shown on the right. Of the %d neonates whose treatment and susceptibility results could be assessed, %d received no antibiotic active against their isolate.",
                     "\"Susceptible, increased exposure\" counted as active. Antibiotics at admission were taken from the questionnaire."), sum(atb_actif$evaluable), sum(atb_actif$aucune_active))))
doc <- body_add_fpar(doc, fpar(ftext("Supplementary figures", update(tnr, bold = TRUE, font.size = 13)), fp_p = fp_par(padding.top = 24)))
for (l in supp) {
  doc <- body_add_fpar(doc, fpar(ftext(l[[1]], tnr_b), ftext(l[[2]], tnr_b), fp_p = fp_par(line_spacing = 1.5, padding.top = 12)))
  doc <- body_add_fpar(doc, par_esp("", l[[3]]))
}
print(doc, target = file.path(SORTIE, "Figure_legends.docx"))

cat("\nTerminé. Résultats dans le dossier :", normalizePath(SORTIE), "\n")
