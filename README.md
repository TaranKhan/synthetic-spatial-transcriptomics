# 🧬 Synthetic Spatial Transcriptomics — Tumor Microenvironment Simulation  
### A Python Project for Learning Spatial Omics, ML Clustering, and Biological Pattern Reconstruction

Spatial transcriptomics is one of the most exciting areas of modern genomics — but real datasets are often inaccessible, expensive, or protected.  
So in this project, I built a **fully synthetic spatial transcriptomics dataset** that mimics the architecture of a solid tumor and used machine learning to reconstruct the spatial biology purely from gene expression patterns.

This project demonstrates **data generation**, **ML clustering**, **UMAP visualization**, and **biological pattern interpretation** — entirely from scratch.

---

## 🎯 Project Goal

Simulate a biologically realistic tumor microenvironment and show how **machine learning (UMAP + KMeans)** can discover tumor regions, stromal boundaries, and immune infiltration zones *using only gene expression data*.

---

## 🏗️ What This Project Creates

✔ A synthetic **50×50 tissue grid** (2,500 spatial spots)  
✔ Three biologically-inspired regions:
- Tumor core — high tumor-gene expression  
- Boundary / stroma — high stromal-gene expression  
- Immune zone — high immune-gene expression  

✔ A 200-gene expression matrix with:
- tumor markers  
- immune markers  
- stromal markers  
- housekeeping genes  
- realistic Gaussian noise  

✔ ML outputs:
- KMeans clustering  
- UMAP embedding  
- Spatial heatmaps  
- A six-panel combined figure  

---

## 🖼️ Key Results

<img src="figures/spatial_combined_figure.png" width="100%">

**The model rediscovers all biological layers:**

- Tumor marker → bright center  
- Immune marker → outer immune ring  
- Stromal marker → boundary band  
- Housekeeping gene → uniform  
- Spatial zones → ground truth  
- UMAP → three clean clusters  

---

## 🧠 How the Dataset Was Simulated

### 1. **Spatial grid**
A 50×50 coordinate system → 2,500 spots.

### 2. **Biological regions (by distance from center)**

- Inner 25% → tumor core  
- Middle ring → stromal boundary  
- Outer region → immune infiltration  

### 3. **Gene modules**

| Module           | Genes        | Behavior                |
|------------------|--------------|--------------------------|
| Tumor markers    | Gene_0–49    | High in core            |
| Immune markers   | Gene_50–99   | High in periphery       |
| Stromal markers  | Gene_100–149 | Peak in boundary        |
| Housekeeping     | Gene_150–199 | Flat everywhere         |

### 4. **Noise + variability**
Gaussian noise creates natural biological variation.

### 5. **Machine learning**
- **KMeans (k=3)** clusters expression  
- **UMAP** reduces the gene matrix  
- Clusters align with spatial zones  

---

## 📂 Project Structure

```

synthetic-spatial-transcriptomics/
│
├── data/
│   ├── synthetic_expression.csv
│   └── coords_and_zones.csv
│
├── figures/
│   ├── spatial_zones.png
│   ├── umap.png
│   ├── gene10_heatmap.png
│   ├── gene60_immune_heatmap.png
│   ├── gene120_stromal_heatmap.png
│   ├── gene170_housekeeping_heatmap.png
│   └── spatial_combined_figure.png
│
├── scripts/
│   └── simulate_spatial.py
│
└── README.md

````

---

## ▶️ How to Run This Project

### **1. Create environment**

```bash
conda create -n spatial_env python=3.10 -y
conda activate spatial_env
````

### **2. Install libraries**

```bash
pip install numpy pandas matplotlib seaborn umap-learn scikit-learn scipy
```

### **3. Run the simulator**

```bash
python scripts/simulate_spatial.py
```

### **4. View results**

All plots will appear in the `figures/` folder.

---

## 🚀 Future Extensions

* Add hypoxia & necrosis gene modules
* Add ligand–receptor interactions
* Add spot-level spatial smoothing
* Simulate batch effects
* Build a Streamlit viewer
* Add multi-omics layers (RNA + protein)

---

## 👤 Author

**Taran Khan**
Synthetic spatial transcriptomics simulation project · 2025


