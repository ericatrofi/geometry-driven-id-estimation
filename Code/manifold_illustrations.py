"""
Illustrazioni manifold per Introduzione/Method Overview (poster + tesi):
piano piatto, Swiss Roll, sfera, Swiss Roll/Torus con assi. matplotlib
mplot3d ha controllo pieno di elevazione+azimuth (a differenza di
scatterplot3d in R), quindi si riesce a inquadrare bene la spirale
dello Swiss Roll. File unico: tutte le forme (vecchie e nuove) vivono
qui, cosi' e' sempre chiaro dove aggiungere la prossima.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors
from sklearn.datasets import make_swiss_roll
from sklearn.neighbors import NearestNeighbors

np.random.seed(42)
n = 1500
out_dir = "Images"

def style_ax(ax):
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
    ax.set_axis_off()

def style_ax_with_axes(ax, xlabel="x", ylabel="y", zlabel="z"):
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_zlabel(zlabel, fontsize=11)
    ax.tick_params(labelsize=8)

def truncate_colormap(cmap_name, minval=0.0, maxval=1.0, n=256):
    """Prende solo la fetta [minval, maxval] di una colormap esistente --
    utile per evitare l'estremo chiaro (quasi bianco) di scale come PuBu."""
    base = matplotlib.colormaps[cmap_name]
    colors = base(np.linspace(minval, maxval, n))
    return matplotlib.colors.LinearSegmentedColormap.from_list(
        f"{cmap_name}_trunc", colors)

pubu_dark = truncate_colormap("PuBu", 0.3, 1.0)
BuPu_dark = truncate_colormap("BuPu", 0.2, 0.7)

def two_color_cmap(color1, color2, n=256):
    """Gradiente lineare tra due colori a scelta (hex o nome), es.
    two_color_cmap('#619CFF', '#C77CFF') -- blu -> viola."""
    return matplotlib.colors.LinearSegmentedColormap.from_list(
        "two_color", [color1, color2], N=n)

# blu -> viola usando gli stessi hex della palette R (Code/ID_plot_style.R:
# id_palette["blue"]/["purple"]), cosi' resta coerente col resto della tesi
blue_purple = two_color_cmap("#4086FF", "#C16FFF")
# ---------------------------------------------------------------
# 1) Piano piatto (Gaussian 2D, z=0)
# ---------------------------------------------------------------
flat = np.random.randn(n, 2)
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(flat[:, 0], flat[:, 1], np.zeros(n), c="#555555", s=8, alpha=0.8)
ax.view_init(elev=25, azim=-60)
style_ax(ax)
ax.set_title("Flat (Gaussian)", fontsize=16)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_flat.png", dpi=200, transparent=False)
plt.close()

# ---------------------------------------------------------------
# 2) Swiss Roll -- sklearn generator, colorato per la coordinata
#    intrinseca "srotolata" (il t restituito da make_swiss_roll).
#    n_swiss > n condiviso (1500): con piu' punti il rotolo sembra una
#    superficie piena invece di punti sparsi, s piu' piccolo per non
#    farli sovrapporre troppo.
# ---------------------------------------------------------------
n_swiss = 6000
swiss, t = make_swiss_roll(n_samples=n_swiss, noise=0.2, random_state=42)
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(swiss[:, 0], swiss[:, 1], swiss[:, 2], c=t, cmap=pubu_dark, s=4, alpha=0.85)
ax.view_init(elev=15, azim=-70)  # vista che rivela la spirale
style_ax_with_axes(ax)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_swissroll.png", dpi=300, transparent=False)
plt.close()

pubu_dark = truncate_colormap("PuBu", 0.3, 1.0)
# ---------------------------------------------------------------
# 3) Sfera S^2 -- punti uniformi via normalizzazione Gaussiana,
#    colorata per z (latitudine)
# ---------------------------------------------------------------
v = np.random.randn(n, 3)
v = v / np.linalg.norm(v, axis=1, keepdims=True)
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(v[:, 0], v[:, 1], v[:, 2], c=v[:, 2], cmap="Blues", s=8, alpha=0.9)
ax.view_init(elev=20, azim=30)
style_ax(ax)
ax.set_title("Curved (Sphere)", fontsize=16)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_sphere.png", dpi=200, transparent=False)
plt.close()

# ---------------------------------------------------------------
# 4) Swiss Roll CON assi (stessa vista/colore di manifold_swissroll.png,
#    ma per contesti dove serve mostrare gli assi x/y/z)
# ---------------------------------------------------------------
fig = plt.figure(figsize=(6.5, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(swiss[:, 0], swiss[:, 1], swiss[:, 2], c=t, cmap="Blues", s=4, alpha=0.9)
ax.view_init(elev=15, azim= -70)
style_ax_with_axes(ax)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_swissroll_axes.png", dpi=300,  transparent=True, 
    bbox_inches='tight', 
    pad_inches=0.05)
plt.close()


# ---------------------------------------------------------------
# 5) Torus -- parametrizzazione classica (theta, phi), R = raggio
# maggiore, r = raggio minore. Superficie continua (plot_surface),
# non scatter: un cloud di punti casuali sulla ciambella non rivela
# la forma (nessun angolo la fa leggere come toro, provato), mentre
# la superficie e' riconoscibile subito -- stessa logica gia' usata
# per l'HyperCube (wireframe) invece dello scatter puro.
# ---------------------------------------------------------------


R, r = 2.0, 0.8
theta_g = np.linspace(0, 2 * np.pi, 80)
phi_g = np.linspace(0, 2 * np.pi, 40)
theta_g, phi_g = np.meshgrid(theta_g, phi_g)
xt = (R + r * np.cos(phi_g)) * np.cos(theta_g)
yt = (R + r * np.cos(phi_g)) * np.sin(theta_g)
zt = r * np.sin(phi_g)

fig = plt.figure(figsize=(6.5, 6))
ax = fig.add_subplot(111, projection="3d")
ax.plot_surface(xt, yt, zt, cmap=pubu_dark, edgecolor="none", alpha=0.75, rcount=80, ccount=40)
ax.view_init(elev=30, azim=-45)
ax.set_box_aspect([2 * (R + r), 2 * (R + r), 2 * r])
style_ax_with_axes(ax)
ax.set_title("Torus", fontsize=16)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_torus_axes.png", dpi=200, transparent=False)
plt.close()

# ---------------------------------------------------------------
# 5b) Torus, versione scatter (punti campionati uniformemente su
# theta/phi, colorati per phi) -- per confronto diretto con la
# superficie sopra. Con n=1500 (usato per le altre forme) il buco
# si perdeva nel rumore: la superficie del torus e' ~5x quella della
# sfera (4*pi^2*R*r vs 4*pi*r^2), quindi a parita' di n la densita' di
# punti e' molto piu' bassa -- con n_torus_scatter=10000 si legge bene.
# ---------------------------------------------------------------
pubu_dark = truncate_colormap("PuBu", 0.2, 1.0)

n_torus_scatter = 10000
theta_ts = np.random.uniform(0, 2 * np.pi, n_torus_scatter)
phi_ts = np.random.uniform(0, 2 * np.pi, n_torus_scatter)
xts = (R + r * np.cos(phi_ts)) * np.cos(theta_ts)
yts = (R + r * np.cos(phi_ts)) * np.sin(theta_ts)
zts = r * np.sin(phi_ts)

fig = plt.figure(figsize=(6.5, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(xts, yts, zts, c=phi_ts, cmap=pubu_dark, s=4, alpha=0.9)
ax.view_init(elev=30, azim=-65)
ax.set_box_aspect([2 * (R + r), 2 * (R + r), 2 * r])
style_ax_with_axes(ax)
plt.tight_layout()
plt.savefig(
    f"{out_dir}/manifold_torus_axes_scatter.png", 
    dpi=300, 
    transparent=True, 
    bbox_inches='tight', 
    pad_inches=0.05
)
plt.close()
# -> pubu dark ok


# ---------------------------------------------------------------
# 6) Sfera CON assi, versione scatter (stessa logica di manifold_sphere.png
#    ma con gli assi visibili, cosi' si legge chiaramente che e' 3D).
#    Sample dedicato (non il v condiviso, n=1500) per avere piu' punti
#    senza toccare le altre figure che riusano v. juggled=(1,0,2)
#    sposta l'asse z a destra (provate tutte e 6 le permutazioni,
#    le altre lasciano z a sinistra o rendono le tacche illeggibili).
# ---------------------------------------------------------------
n_sphere_scatter = 5000
v_sphere_scatter = np.random.randn(n_sphere_scatter, 3)
v_sphere_scatter = v_sphere_scatter / np.linalg.norm(v_sphere_scatter, axis=1, keepdims=True)

fig = plt.figure(figsize=(6.5, 6))
ax = fig.add_subplot(111, projection="3d")
ax.scatter(v_sphere_scatter[:, 0], v_sphere_scatter[:, 1], v_sphere_scatter[:, 2],
           c=v_sphere_scatter[:, 2], cmap=pubu_dark, s=8, alpha=0.9)
ax.view_init(elev=20, azim=-30)
style_ax_with_axes(ax)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_sphere_axes_scatter.png", dpi=300, transparent=False)
plt.close()

# ---------------------------------------------------------------
# 7) Sfera CON assi, versione superficie continua (stesso stile del
#    Torus: plot_surface invece di scatter, si vede subito che e' 3D)
# ---------------------------------------------------------------
theta_s = np.linspace(0, np.pi, 60)
phi_s = np.linspace(0, 2 * np.pi, 60)
theta_s, phi_s = np.meshgrid(theta_s, phi_s)
xs = np.sin(theta_s) * np.cos(phi_s)
ys = np.sin(theta_s) * np.sin(phi_s)
zs = np.cos(theta_s)

fig = plt.figure(figsize=(6.5, 6))
ax = fig.add_subplot(111, projection="3d")
ax.plot_surface(xs, ys, zs, cmap="Blues", edgecolor="none", alpha=0.95, rcount=60, ccount=60)
ax.view_init(elev=20, azim=30)
ax.set_box_aspect([1, 1, 1])
style_ax_with_axes(ax)
ax.set_title("Sphere (surface)", fontsize=16)
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_sphere_axes_surface.png", dpi=200, transparent=False)
plt.close()

# ---------------------------------------------------------------
# 8) Swiss Roll colorato per bias LOCALE di ABID (stima locale per
# punto, prima dell'aggregazione a media, meno il vero d=2) invece
# che per la coordinata srotolata t. Stessa formula di abid() in
# ID_Estimators.R, riportata in numpy: per ogni punto, versori verso
# i k vicini, poi k^2/somma-quadrati-autovalori della loro Gram
# matrix. Mostra DOVE lo stimatore sbaglia (zone a spire compresse),
# non solo il bias medio finale -- diverging colormap centrata a 0.
# ---------------------------------------------------------------
k_local = 30
true_d_swiss = 2

nbrs = NearestNeighbors(n_neighbors=k_local + 1).fit(swiss)
_, idx_local = nbrs.kneighbors(swiss)
idx_local = idx_local[:, 1:]  # togli il punto stesso

def local_abid(X, idx, raw=False):
    n_pts = X.shape[0]
    out = np.full(n_pts, np.nan)
    for i in range(n_pts):
        neigh = X[idx[i]] - X[i]
        norms = np.linalg.norm(neigh, axis=1)
        valid = norms > 0
        neigh = neigh[valid] / norms[valid, None]
        k_act, d_act = neigh.shape
        if k_act <= d_act:
            ssq = np.sum(np.square(neigh @ neigh.T))
        else:
            ssq = np.sum(np.square(neigh.T @ neigh))
        out[i] = (k_act**2 - k_act) / (ssq - k_act) if raw else k_act**2 / ssq
    return out

abid_local = local_abid(swiss, idx_local, raw=False)
bias_local = abid_local - true_d_swiss

fig = plt.figure(figsize=(7, 6))
ax = fig.add_subplot(111, projection="3d")
vmax = np.abs(bias_local).max()
sc = ax.scatter(swiss[:, 0], swiss[:, 1], swiss[:, 2], c=bias_local, cmap="RdBu_r",
                 vmin=-vmax, vmax=vmax, s=10, alpha=0.9)
ax.view_init(elev=12, azim=-70)
style_ax(ax)
ax.set_title("Swiss Roll: bias locale ABID", fontsize=16)
cbar = plt.colorbar(sc, ax=ax, shrink=0.6, pad=0.02)
cbar.set_label("stima locale ABID − d vero")
plt.tight_layout()
plt.savefig(f"{out_dir}/manifold_swissroll_local_abid_bias.png", dpi=200, transparent=False)
plt.close()

print("Salvati in Images/: manifold_flat.png, manifold_swissroll.png, manifold_sphere.png, "
      "manifold_swissroll_axes.png, manifold_torus_axes.png, manifold_torus_axes_scatter.png, "
      "manifold_sphere_axes_scatter.png, manifold_sphere_axes_surface.png, "
      "manifold_swissroll_local_abid_bias.png")
