"""
Build a small MS-focused heterogeneous knowledge subgraph from two real public sources:
  1. OpenTargets GraphQL API  — disease-gene associations for multiple sclerosis (EFO_0003885)
  2. STRING API               — protein-protein interactions among those genes

This mirrors (at small scale) how SPOKE integrates 41+ biomedical databases into a
heterogeneous graph. Output: de_genes.tsv, ppi_edges.tsv, ms_subgraph.graphml
"""
import requests, json, csv, time
from pathlib import Path

OUT = Path(__file__).parent

# ── 1. OpenTargets: top MS-associated genes ────────────────────────────────────
print("Querying OpenTargets for MS gene associations...")
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
QUERY = """
query MSGenes($efoId: String!, $size: Int!) {
  disease(efoId: $efoId) {
    name
    associatedTargets(page: {index: 0, size: $size}) {
      rows {
        target {
          approvedSymbol
          approvedName
          biotype
        }
        score
        datatypeScores {
          id
          score
        }
      }
    }
  }
}
"""
resp = requests.post(OT_URL,
    json={"query": QUERY, "variables": {"efoId": "MONDO_0005301", "size": 50}},
    timeout=30)
resp.raise_for_status()
data = resp.json()["data"]["disease"]
print(f"  Disease: {data['name']}")

rows = data["associatedTargets"]["rows"]
genes = []
with open(OUT / "ot_ms_genes.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene_symbol", "gene_name", "biotype", "ot_score",
                "genetic_score", "expression_score", "literature_score"])
    for r in rows:
        t = r["target"]
        scores = {s["id"]: round(s["score"], 4) for s in r["datatypeScores"]}
        w.writerow([
            t["approvedSymbol"], t["approvedName"], t["biotype"],
            round(r["score"], 4),
            scores.get("genetic_association", ""),
            scores.get("rna_expression", ""),
            scores.get("literature", ""),
        ])
        genes.append(t["approvedSymbol"])

print(f"  {len(genes)} genes written to ot_ms_genes.tsv")

# ── 2. STRING: PPI among the top 40 genes ─────────────────────────────────────
print("Querying STRING for protein-protein interactions...")
STRING_URL = "https://string-db.org/api/json/network"
gene_list = genes[:40]
params = {
    "identifiers": "%0d".join(gene_list),
    "species": 9606,
    "required_score": 700,   # high-confidence interactions only
    "caller_identity": "baranzini_demo_cathy_liu"
}
resp2 = requests.get(STRING_URL, params=params, timeout=30)
resp2.raise_for_status()
ppi = resp2.json()

with open(OUT / "string_ppi.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene_a", "gene_b", "combined_score"])
    for edge in ppi:
        w.writerow([edge["preferredName_A"], edge["preferredName_B"],
                    edge["score"]])

print(f"  {len(ppi)} high-confidence PPI edges written to string_ppi.tsv")

# ── 3. Build heterogeneous graph ───────────────────────────────────────────────
import networkx as nx

G = nx.Graph()

# Disease node
G.add_node("Multiple Sclerosis", node_type="Disease", label="Multiple Sclerosis")

# Gene nodes + Disease-Gene edges (from OpenTargets)
for r in rows[:40]:
    sym = r["target"]["approvedSymbol"]
    scores = {s["id"]: s["score"] for s in r["datatypeScores"]}
    G.add_node(sym, node_type="Gene",
               biotype=r["target"]["biotype"],
               ot_score=round(r["score"], 4))
    G.add_edge("Multiple Sclerosis", sym,
               edge_type="DiseaseAssociatesGene",
               score=round(r["score"], 4))

# Gene-Gene PPI edges (from STRING)
for edge in ppi:
    a, b = edge["preferredName_A"], edge["preferredName_B"]
    if G.has_node(a) and G.has_node(b):
        G.add_edge(a, b, edge_type="GeneInteractsGene",
                   combined_score=edge["score"])

nx.write_graphml(G, OUT / "ms_subgraph.graphml")

print(f"\nGraph summary:")
print(f"  Nodes: {G.number_of_nodes()} ({len([n for n,d in G.nodes(data=True) if d.get('node_type')=='Gene'])} genes + 1 disease)")
print(f"  Edges: {G.number_of_edges()} ({len([e for e in G.edges(data=True) if e[2].get('edge_type')=='DiseaseAssociatesGene'])} disease-gene, "
      f"{len([e for e in G.edges(data=True) if e[2].get('edge_type')=='GeneInteractsGene'])} PPI)")
print("Saved ms_subgraph.graphml")
