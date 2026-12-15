# Data dictionary

File: `neonatal_sepsis_douala_deidentified.xlsx`. One row per neonate in `Questionnaire` (n = 111 questionnaires; 107 neonates were sampled, 4 sampled neonates have no questionnaire, 8 questionnaires have no sample). One row per isolate, or per negative specimen, in `Isolats` (n = 190 rows, 107 neonates). Missing values are empty cells.

Neonate identifier `ID_Patient`: study code, first digit = hospital (3 = HLD Laquintinie, 4 = HGD Douala General, 7 = HGOPED Gynaeco-Obstetric and Paediatric Hospital). Column names are those of the original French-language database.

## Sheet `Isolats`
| Column | Meaning |
|---|---|
| `Décès` | 1 = neonate died, 0 = survived |
| `ID_Patient` | Neonate study code |
| `Résultat_Analyse_Echantillon` | Culture result of the specimen: Positif / Négatif |
| `ID_Isolat` | Isolate code (key to sheets `Genes` and `ERIC`); empty for negative specimens |
| `Espece` | Species of the isolate |
| `Sexe` | F / M |
| `Age (jours)` | Age in days at sampling (day 1 = first day of life) |
| `Site_collecte` | Hospital (HLD / HGD / HGOPED, Douala) |
| `Prelevement` | Specimen: Sang (blood) / Selles (stool) |
| `Prise_ATB` | Antibiotics before sampling: oui / non / inconnu |
| `ESBL` | ESBL producer (double-disk synergy test): oui / non / na |
| `KPC` | Growth on CHROMagar KPC (screening medium): oui / non / na |
| `AK, CN, CIP, SXT, CAZ, TOB, AMC, LEV, AMP, CTX, IMI, MRP, CFM` | Disk diffusion, EUCAST 2025: 0 = susceptible, 1 = resistant, 2 = susceptible at increased exposure |

## Sheet `Questionnaire`
Clinical and maternal questionnaire (answers kept as recorded, in French; bins as collected). `Service` is the neonatal unit (Int = inborn, Ext = outborn, Préma = preterm unit). `Âge_gestationnel`, `poids_naissance` and Apgar are recorded in categories. `Trouble_ thermorégulation`, `Détresse _respiratoire`, `Fièvre peripartale`: 1 = yes, 0 = no. "Ne sais pas" / "Je ne sais pas" = don't know (treated as missing in the analysis).

`Delai_admission_prelevement_jours` = days between admission and sampling, computed from the original dates (calendar dates are not shared). Three values are negative (3N023, 3N073, 3N076): the admission date was entered after the sampling date in the source database; these neonates are not used for any time-based result.

**Masked columns.** `Âge du parent ou tuteur légal (ans)`, `Quartier de résidence`, `Niveau d’éducation`, `Statut matrimonial`, `Profession`, `Revenu mensuel (FCFA)`: every recorded answer is replaced by `Recorded`; empty cells and "don't know" answers are kept, so that the completeness reported in Table S1 can be reproduced without releasing the values.

## Sheet `Genes`
PCR results per isolate (`ID_Isolat`): `NDM`, `VIM`, `KPC`, `OXA-48`, `CTX-M`, `TEM`; 1 = detected, 0 = not detected, empty = not tested. Only part of the isolates were tested (see Table S4 of the article); an empty cell is not a negative result.

## Sheet `ERIC`
Isolates typed by ERIC-PCR: `Date _Prélèvement` (specimen date), `Type_Echant` (Sang / Selles), `code isolats` (isolate code), `Code_Mol` (ERIC profile code, E = E. coli, K = K. pneumoniae), and the PCR results as in `Genes`.

## Removed from the original database
Contact and metadata sheet, death-information sheet (dates and free text), data dictionary sheet, laboratory sample numbers and freezer positions, constant descriptor columns, all other questionnaire fields (free text, dates, laboratory values, hygiene details not used in the analysis).
