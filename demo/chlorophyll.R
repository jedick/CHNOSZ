# CHNOSZ/demo/chlorophyll.R
# Plot relative stabilities of chlorophyll and intermediates,
# using thermodynamic data from Popovic et al. (2026)
# 20270101 jmd

# Species and reaction names from PTP26
species <- c(
  R.1 = "glutamate-1-semialdehyde", R.2 = "\u03b4-aminolevulinic acid", # C5
  R.3 = "porphobilinogen", # C10
  R.4 = "hydroxymethylbilane", R.5 = "uroporphyrinogen III", # C40
  R.6 = "coproporphyrinogen III", # C36
  R.7 = "protoproporphyrinogen IX", R.8 = "protoproporphyrin IX", # C34
  R.9 = "magnesium protoporphyrin IX", # C34Mg
  R.10 = "magnesium protoporphyrin IX monomethylester", R.11 = "divinyl-protochlorophyllide", # C35Mg
  R.12LD = "divinyl chlorophyllide a", R.12IN = "protochlorophyllide a", # C35Mg
  R.13 = "chlorophyllide a", R.15 = "chlorophyllide b", # C35Mg
  R.14 = "chlorophyll a", R.16 = "chlorophyll b" # C55Mg
)

# Setup system
basis('MgCHNOPS+')
species(species)

# Use QEC basis species
swap.basis("CO2", "glutamic acid")
swap.basis("NH3", "glutamine")
swap.basis("H2S", "cysteine")

# Set activities of QEC basis species
basis("C5H9NO4", -4.5)
basis("C5H10N2O3", -3.2)
basis("C3H7NO2S", -3.6)

# Color by number of carbon atoms
nC <- sapply(makeup(info(species)), "[", "C")
cols <- hcl.colors(max(nC) * 1.5, "Green-Yellow", rev = TRUE)

# Calculate affinity and make diagram
a <- affinity(O2 = c(-75, -55), H2O = c(-5, 15))
diagram(a, names = names(species), format.names = FALSE, fill = cols[nC])

# Add color scale
nC_vals <- do.call(seq, as.list(range(nC)))
col_vals <- cols[nC_vals]
# Specify x position and y start and delta for color bars
x1 <- -74
x2 <- -73
y <- 14
dy <- -0.1
for(i in 1:length(nC_vals)) {
  rect(x1, y, x2, y + dy, col = col_vals[i], border = NA)
  y <- y + dy
}
# Add outer rectangle
y_start <- y - dy * length(nC_vals)
rect(x1, y, x2, y_start)
# Add labels
dx <- 0.2
text(x2 + dx, y, max(nC_vals), adj = 0)
text(x2 + dx, y_start, min(nC_vals), adj = 0)
text(x2 + dx, mean(c(y, y_start)), quote(italic(n)[C]), adj = 0, cex = 1.2)

# Add plot title
title("Chlorophyll biosynthesis; data from Popovi\u0107 et al. (2026)", font.main = 1)
