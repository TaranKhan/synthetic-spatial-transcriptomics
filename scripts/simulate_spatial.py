print("Running spatial simulation...")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from umap import UMAP
from sklearn.cluster import KMeans

# -----------------------
# 1. Create 50x50 grid
# -----------------------
size = 50
spots = size * size

x = np.repeat(np.arange(size), size)
y = np.tile(np.arange(size), size)

coords = pd.DataFrame({"x": x, "y": y})

# -----------------------
# 2. Define Spatial Zones
# -----------------------
center = np.array([size/2, size/2])
dist = np.sqrt((x-center[0])**2 + (y-center[1])**2)
dist_norm = (dist - dist.min()) / (dist.max() - dist.min())

zones = np.select(
    [
        dist_norm < 0.25,
        (dist_norm >= 0.25) & (dist_norm < 0.45),
        dist_norm >= 0.45
    ],
    [
        "tumor_core",
        "tumor_boundary",
        "immune_zone"
    ],
    default="unknown"
).astype(str)

coords["zone"] = zones
# -----------------------
# 3. Simulate gene expression
# -----------------------
n_genes = 200
expr = np.zeros((spots, n_genes))

tumor_genes = np.arange(0, 50)
immune_genes = np.arange(50, 100)
stromal_genes = np.arange(100, 150)
house_genes = np.arange(150, 200)

for i in range(spots):
    if coords.loc[i, "zone"] == "tumor_core":
        expr[i, tumor_genes] = np.random.normal(8, 1, 50)
        expr[i, immune_genes] = np.random.normal(2, 0.5, 50)
        expr[i, stromal_genes] = np.random.normal(4, 1, 50)

    elif coords.loc[i, "zone"] == "tumor_boundary":
        expr[i, tumor_genes] = np.random.normal(6, 1, 50)
        expr[i, immune_genes] = np.random.normal(4, 1, 50)
        expr[i, stromal_genes] = np.random.normal(7, 1, 50)

    else:
        expr[i, tumor_genes] = np.random.normal(3, 0.5, 50)
        expr[i, immune_genes] = np.random.normal(7, 1, 50)
        expr[i, stromal_genes] = np.random.normal(3, 0.5, 50)

    expr[i, house_genes] = np.random.normal(5, 0.5, 50)

gene_names = [f"Gene_{i}" for i in range(n_genes)]
expr_df = pd.DataFrame(expr, columns=gene_names)

# -----------------------
# 4. Save the data
# -----------------------
expr_df.to_csv("data/synthetic_expression.csv", index=False)
coords.to_csv("data/coords_and_zones.csv", index=False)

# -----------------------
# 5. UMAP + Clustering
# -----------------------
kmeans = KMeans(n_clusters=3, random_state=42)
coords["cluster"] = kmeans.fit_predict(expr_df)

umap = UMAP(n_neighbors=20, min_dist=0.3, random_state=42)
embedding = umap.fit_transform(expr_df)
coords["UMAP1"] = embedding[:, 0]
coords["UMAP2"] = embedding[:, 1]

# -----------------------
# 6. Plots
# -----------------------
plt.figure(figsize=(6,6))
sns.scatterplot(x=coords["x"], y=coords["y"], hue=coords["zone"], s=10)
plt.title("Synthetic Spatial Tissue Zones")
plt.savefig("figures/spatial_zones.png", dpi=300)
plt.close()

plt.figure(figsize=(7,6))
sns.scatterplot(x="UMAP1", y="UMAP2", hue="zone", data=coords, s=20)
plt.title("UMAP of Spatial Gene Expression")
plt.savefig("figures/umap.png", dpi=300)
plt.close()

plt.figure(figsize=(6,6))
plt.scatter(coords["x"], coords["y"], c=expr_df["Gene_10"], cmap="magma", s=10)
plt.title("Spatial Expression: Gene_10 (Tumor Marker)")
plt.savefig("figures/gene10_heatmap.png", dpi=300)
plt.close()

print("Simulation complete! Files saved in data/ and figures/")

print("Simulation complete!")
print("Files saved in:")
print(" - data/synthetic_expression.csv")
print(" - data/coords_and_zones.csv")
print(" - figures/")

# IMMUNE GENE HEATMAP (Gene_60)
plt.figure(figsize=(6,6))
plt.scatter(
    coords["x"], coords["y"],
    c=expr_df["Gene_60"],
    cmap="viridis",
    s=10
)
plt.title("Spatial Expression: Gene_60 (Immune Marker)")
plt.axis("off")
plt.savefig("figures/gene60_immune_heatmap.png", dpi=300)
plt.close()

# STROMAL GENE HEATMAP (Gene_120)
plt.figure(figsize=(6,6))
plt.scatter(
    coords["x"], coords["y"],
    c=expr_df["Gene_120"],
    cmap="coolwarm",
    s=10
)
plt.title("Spatial Expression: Gene_120 (Stromal Marker)")
plt.axis("off")
plt.savefig("figures/gene120_stromal_heatmap.png", dpi=300)
plt.close()

# HOUSEKEEPING GENE HEATMAP (Gene_170)
plt.figure(figsize=(6,6))
plt.scatter(
    coords["x"], coords["y"],
    c=expr_df["Gene_170"],
    cmap="plasma",
    s=10
)
plt.title("Spatial Expression: Gene_170 (Housekeeping Gene)")
plt.axis("off")
plt.savefig("figures/gene170_housekeeping_heatmap.png", dpi=300)
plt.close()


