# Alzheimer's disease drug repurposing | Riluzole

A B.Tech Biotechnology computational study exploring how predicted human targets of riluzole overlap with an Alzheimer’s disease protein network.

## Findings

Four proteins from the 23-gene panel appeared among 100 human target predictions. APP had the highest degree in the connected network, with 12 neighbours.

| Protein | Prediction position | Model probability |
| --- | ---: | ---: |
| APP | 10 | 0.08195 |
| ACHE | 12 | 0.07711 |
| BCHE | 13 | 0.07711 |
| GRIN2B | 75 | 0.02545 |

The low probabilities make these exploratory leads. Network centrality describes connectivity. It cannot establish drug binding, enzyme inhibition or therapeutic benefit. This single-candidate analysis includes no wet-lab or clinical validation.

## Workflow

1. Compare the first 23 [Open Targets](https://platform.opentargets.org/) entries with approved [HGNC](https://www.genenames.org/) symbols and the STRING node list.
2. Build an undirected [STRING](https://string-db.org/) association network. Calculate degree, betweenness and closeness, then check sensitivity to stricter score thresholds.
3. Review [GO](go_enrichment.png) and [KEGG and Reactome](kegg_reactome.png) enrichment for biological context.
4. Compare the disease panel with archived [SwissTargetPrediction](https://www.swisstargetprediction.ch/) results for [riluzole](https://pubchem.ncbi.nlm.nih.gov/compound/5070). The prediction list is embedded in the script so the original web session is unnecessary.

## Reproduce the analysis

Download and extract the repository. From its root, run with Python 3.10 or newer using only the standard library.

~~~sh
python Riluzole_project.py .
~~~

The dot selects the current folder containing the four CSV and TSV exports. Preserve their original double extensions. The script runs AD_rank.py and regenerates both outputs.

- Open [AD_results.html](AD_results.html) locally in a browser for the full report.
- Import [Riluzole.graphml](Riluzole.graphml) into Cytoscape to explore the network.

The enrichment images are archived observations. Running the script does not repeat external database searches.
