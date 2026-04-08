# Glucose & Glutamine in Human Metabolism — Network & FBA Analysis

A computational study of glucose and glutamine within the Recon3D genome-scale human metabolic model, combining graph-theoretic network analysis with constraint-based flux balance analysis (FBA).

---

## Research Question

> To what extent does network-based analysis reflect the functional impact of glucose and glutamine availability observed through flux balance analysis?

---

## Overview

This project investigates the structural and functional roles of glucose and glutamine in human cellular metabolism using two complementary computational approaches:

- **Network Analysis** — the Recon3D metabolic network is modeled as a directed bipartite graph (metabolites and reactions as nodes), and centrality metrics are used to characterize the topological importance of glucose and glutamine.
- **Flux Balance Analysis (FBA)** — constraint-based optimization is used to simulate biomass production under four nutrient availability conditions: glucose only, glutamine only, both, and neither.

---

## Repository Structure

```
├── src/
│   ├── flux_balance_analysis.jl   # FBA simulations under different nutrient conditions
│   └── network_analysis.jl        # Graph construction, centrality, and visualization
├── data/
│   └── Recon3D.xml                # Genome-scale human metabolic model (SBML format)
├── results/                       # CSV outputs from centrality and FBA analyses
├── images/                        # Network visualizations and plots
├── docs/
│   ├── project-report.docx        # Full written report
│   └── project-presentation.pptx # Project presentation slides
├── Project.toml                   # Julia package dependencies
├── Manifest.toml                  # Exact dependency versions
└── README.md
```

---

## Key Findings

### Network Analysis
- The metabolic network contains **16,435 nodes** and **40,425 edges**
- Global hubs are dominated by ubiquitous metabolites (protons, water, ATP) — not glucose or glutamine
- **Glutamine** has higher degree centrality (104) than glucose (20) in the intracellular compartment
- Both metabolites show low betweenness centrality, indicating they function as major nutrient inputs rather than structural bottlenecks
- Removing glucose and glutamine increases connected components from 10 to 15, but the network remains largely intact — demonstrating metabolic robustness
- **Glutamine's local subgraph** (225 nodes, 627 edges) is significantly denser than glucose's (104 nodes, 168 edges), reflecting its dual role as a carbon and nitrogen donor

### Flux Balance Analysis
- Biomass production remained constant (368.01) across all four nutrient conditions, revealing the model's high internal redundancy
- Glucose and glutamine are actively consumed when available, confirming they are preferred fuels — but the model can sustain growth without them by rerouting through alternative internal pathways
- Growth is not controlled by a single metabolic switch; it emerges from the robustness of the network as a whole

---

## Limitations

FBA is a steady-state method — it captures metabolic potential at a single moment but cannot model dynamic adaptation, regulatory signaling, or the lag phase cells experience when switching fuel sources. The consistent biomass output across all conditions also suggests Recon3D contains structural shortcuts that allow the model to bypass nutritional constraints that would be essential in a living cell.

---

## Tech Stack

- **Julia**
- **COBREXA** — constraint-based metabolic modeling
- **JuMP + GLPK** — linear programming / FBA optimization
- **Graphs.jl + GraphPlot** — network construction and visualization
- **AbstractFBCModels / SBMLFBCModels** — SBML model parsing
- **DataFrames + CSV** — results export
- **Plots + StatsPlots + Cairo** — plotting

---

## How to Run

### Prerequisites

1. Install [Julia](https://julialang.org/downloads/) (1.9 or later recommended)
2. Clone this repository:
   ```bash
   git clone https://github.com/your-username/your-repo-name.git
   cd your-repo-name
   ```

3. Install dependencies:
   ```julia
   using Pkg
   Pkg.instantiate()
   ```

### Running the Scripts

Make sure the `data/Recon3D.xml` file is present, then run:

```julia
include("src/network_analysis.jl")
include("src/flux_balance_analysis.jl")
```

Results (CSV files) will be saved to the `results/` directory, and plots will be saved as PNG files in the `images/` directory.

---

## Data Source

The **Recon3D** model is a comprehensive genome-scale reconstruction of human metabolism, available from the [BiGG Models database](http://bigg.ucsd.edu/models/Recon3D).

---

## Report

A full written report covering the methodology, results, and conclusions is available in [`docs/project-report.docx`](./docs/project-report.docx).
