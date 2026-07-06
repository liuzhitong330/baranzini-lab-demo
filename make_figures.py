"""
Generate two figures from the MS knowledge subgraph:
1. Network diagram — heterogeneous graph (disease node + gene nodes + PPI edges)
2. Hub gene bar chart — top genes by degree centrality within the PPI subgraph
"""
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from pathlib import Path

OUT = Path(__file__).parent
G = nx.read_graphml(OUT / "ms_subgraph.graphml")

# ── Figure 1: Network diagram ──────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 6))

# Layout: disease node at center, genes radially, PPI edges between genes
disease_node = "Multiple Sclerosis"
gene_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "Gene"]

# Use spring layout on gene subgraph for natural PPI clustering
G_genes = G.subgraph(gene_nodes)
pos_genes = nx.spring_layout(G_genes, seed=42, k=2.2)
pos = {disease_node: np.array([0.0, 0.0])}
pos.update(pos_genes)

# Shrink gene positions outward from center
for g in gene_nodes:
    pos[g] = pos[g] * 2.8

# Draw PPI edges
ppi_edges = [(u, v) for u, v, d in G.edges(data=True)
             if d.get("edge_type") == "GeneInteractsGene"]
nx.draw_networkx_edges(G, pos, edgelist=ppi_edges, ax=ax,
                       edge_color="#aac4de", width=1.2, alpha=0.7)

# Draw disease-gene edges
dg_edges = [(u, v) for u, v, d in G.edges(data=True)
            if d.get("edge_type") == "DiseaseAssociatesGene"]
nx.draw_networkx_edges(G, pos, edgelist=dg_edges, ax=ax,
                       edge_color="#e8c5c5", width=0.5, alpha=0.35, style="dashed")

# Gene node size = OpenTargets score
ot_scores = {n: G.nodes[n].get("ot_score", 0.3) for n in gene_nodes}
node_sizes = [ot_scores[n] * 600 + 80 for n in gene_nodes]

nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes, ax=ax,
                       node_size=node_sizes, node_color="#4a90d9",
                       alpha=0.85, edgecolors="white", linewidths=0.6)

# Disease node
nx.draw_networkx_nodes(G, pos, nodelist=[disease_node], ax=ax,
                       node_size=800, node_color="#c0392b",
                       alpha=0.95, edgecolors="white", linewidths=1.2)

# Labels: only top-scored genes + disease
top_genes = sorted(gene_nodes, key=lambda n: ot_scores[n], reverse=True)[:12]
label_nodes = top_genes + [disease_node]
labels = {n: n for n in label_nodes}
nx.draw_networkx_labels(G, pos, labels=labels, ax=ax,
                        font_size=6.5, font_weight="bold", font_color="#111")

# Legend
patches = [
    mpatches.Patch(color="#c0392b", label="Disease (MS)"),
    mpatches.Patch(color="#4a90d9", label="Gene (size = OT score)"),
    plt.Line2D([0], [0], color="#aac4de", linewidth=1.5, label="PPI (STRING ≥0.7)"),
    plt.Line2D([0], [0], color="#e8c5c5", linewidth=1, linestyle="dashed",
               label="Disease–gene association"),
]
ax.legend(handles=patches, fontsize=7, frameon=True, loc="lower left",
          framealpha=0.9, edgecolor="#ddd")
ax.set_title("MS knowledge subgraph\nOpenTargets gene associations + STRING PPI",
             fontsize=9, fontweight="bold")
ax.axis("off")
fig.tight_layout()
fig.savefig(OUT / "network.svg", format="svg")
fig.savefig(OUT / "network_preview.png", format="png", dpi=130)
plt.close(fig)
print("Saved network.svg")

# ── Figure 2: Hub genes by PPI degree ─────────────────────────────────────────
degree = dict(G_genes.degree())
# Only genes with at least one PPI edge
connected = {g: d for g, d in degree.items() if d > 0}
top = sorted(connected, key=connected.get, reverse=True)[:15]
ot = [G.nodes[g].get("ot_score", 0) for g in top]

fig, ax = plt.subplots(figsize=(5.5, 4))
colors = ["#c0392b" if s > 0.5 else "#4a90d9" for s in ot]
bars = ax.barh(top[::-1], [connected[g] for g in top[::-1]],
               color=colors[::-1], edgecolor="white", linewidth=0.5)
ax.set_xlabel("PPI degree (STRING ≥ 0.7)", fontsize=9)
ax.set_title("Top hub genes in MS PPI subgraph\n(red = OT score > 0.5)", fontsize=9, fontweight="bold")
ax.tick_params(labelsize=8)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "hubs.svg", format="svg")
fig.savefig(OUT / "hubs_preview.png", format="png", dpi=130)
plt.close(fig)
print("Saved hubs.svg")
