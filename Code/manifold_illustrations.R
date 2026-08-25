# ================================================================
# Illustrazioni manifold per Introduzione/Method Overview (poster
# + tesi): piano piatto, Swiss Roll, sfera. Nessuna simulazione
# pesante, solo campionamento e plotting -- scatterplot3d (gia'
# installato, niente dipendenze OpenGL rotte come rgl).
# ================================================================
library(scatterplot3d)

set.seed(42)
n <- 1500
out_dir <- "Images"
if (!dir.exists(out_dir)) dir.create(out_dir)

# palette sequenziale a singola tonalita' (non arcobaleno) per la
# variabile che colora ciascun plot
seq_pal <- function(x, palette = "Blues 3") {
  r <- (x - min(x)) / (max(x) - min(x))
  hcl.colors(100, palette)[pmax(1, pmin(100, round(r * 99) + 1))]
}

# ---------------------------------------------------------------
# 1) Piano piatto (Gaussian 2D, embedding piatto in 3D: z=0)
# ---------------------------------------------------------------
flat <- matrix(rnorm(n * 2), ncol = 2)
png(file.path(out_dir, "manifold_flat.png"), width = 1200, height = 1200, res = 200)
par(mar = c(0, 0, 2, 0))
scatterplot3d(flat[, 1], flat[, 2], rep(0, n),
              color = "grey40", pch = 16, cex.symbols = 0.5,
              xlab = "", ylab = "", zlab = "",
              angle = 40, box = FALSE, axis = FALSE,
              main = "Flat (Gaussian)")
dev.off()

# ---------------------------------------------------------------
# 2) Swiss Roll -- formula parametrica classica, colorato per t
#    (la coordinata intrinseca "srotolata") come nei paper Isomap
# ---------------------------------------------------------------
t <- (3 * pi / 2) * (1 + 2 * runif(n))
height <- 21 * runif(n)
swiss <- cbind(t * cos(t), height, t * sin(t))
png(file.path(out_dir, "manifold_swissroll.png"), width = 1200, height = 1200, res = 200)
par(mar = c(0, 0, 2, 0))
scatterplot3d(swiss[, 1], swiss[, 2], swiss[, 3],
              color = seq_pal(t), pch = 16, cex.symbols = 0.6,
              xlab = "", ylab = "", zlab = "",
              angle = 30, box = FALSE, axis = FALSE,
              main = "Curved (Swiss Roll)")
dev.off()

# ---------------------------------------------------------------
# 3) Sfera S^2 -- punti uniformi via normalizzazione Gaussiana,
#    colorata per z (latitudine)
# ---------------------------------------------------------------
v <- matrix(rnorm(n * 3), ncol = 3)
v <- v / sqrt(rowSums(v^2))
png(file.path(out_dir, "manifold_sphere.png"), width = 1200, height = 1200, res = 200)
par(mar = c(0, 0, 2, 0))
scatterplot3d(v[, 1], v[, 2], v[, 3],
              color = seq_pal(v[, 3]), pch = 16, cex.symbols = 0.6,
              xlab = "", ylab = "", zlab = "",
              angle = 30, box = FALSE, axis = FALSE,
              main = "Curved (Sphere)")
dev.off()

message("Salvati in Images/: manifold_flat.png, manifold_swissroll.png, manifold_sphere.png")
