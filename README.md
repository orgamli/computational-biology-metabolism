# Glucose & Glutamine in Human Metabolism — Network & FBA Analysis

A computational study of glucose and glutamine within the Recon3D genome-scale human metabolic model, combining graph-theoretic network analysis with constraint-based flux balance analysis (FBA).

---

## Research Question

> To what extent does network-based analysis reflect the functional impact of glucose and glutamine availability observed through flux balance analysis?

---

## Overview

This project investigates the structural and functional roles of glucose and glutamine in human cellular metabolism using two complementary computational approaches:

- **Network Analysis** — the Recon3D metabolic network is modeled as a directed bipartite graph (metabolites and reactions as nodes), and centrality metrics are used to characterize the topological importance of glucose and glutamine.
- **Flux Balance Analysis (FBA)** — constraint-based optimization simulates biomass production under four nutrient availability conditions: glucose only, glutamine only, both, and neither.

---

## Repository Structure

```
├── main.jl                        # Pipeline entry point — run this to execute both stages
├── src/
│   ├── utils.jl                   # Shared model loading and path constants
│   ├── network_analysis.jl        # module NetworkAnalysis — graph construction, centrality, visualization
│   └── flux_balance_analysis.jl   # module FluxBalanceAnalysis — FBA simulations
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

## Installation

### Prerequisites

1. Install [Julia](https://julialang.org/downloads/) (1.9 or later)
2. Clone this repository:
   ```bash
   git clone https://github.com/your-username/your-repo-name.git
   cd your-repo-name
   ```
3. Install dependencies by launching Julia in the project directory and running:
   ```julia
   using Pkg
   Pkg.activate(".")
   Pkg.instantiate()
   ```

> **Note:** The `data/Recon3D.xml` SBML model must be present before running either script. Download it from the [BiGG Models database](http://bigg.ucsd.edu/models/Recon3D) and place it in the `data/` directory.

---

## How to Run

Run the full pipeline from the project root directory:

```bash
julia --project main.jl
```

This runs both stages in order:
1. **Network analysis** — graph construction, centrality metrics, visualizations
2. **Flux balance analysis** — biomass simulation under four nutrient conditions

Network results are passed into the FBA stage, which prints structural context (glucose vs glutamine degree and subgraph density) alongside the flux results.

You can also run each module independently from the Julia REPL:

```julia
using Pkg
Pkg.activate(".")

include("src/utils.jl")
include("src/network_analysis.jl")
include("src/flux_balance_analysis.jl")

model = load_metabolic_model(MODEL_PATH)
na_results  = NetworkAnalysis.run(model)       # stage 1
fba_results = FluxBalanceAnalysis.run(model, na_results)  # stage 2
```

### Expected Output

**Network analysis** writes to `results/` and `images/`:
```
results/top_20_metabolites_degree.csv
results/top_20_metabolites_betweenness.csv
results/glucose_glutamine_analysis.csv
results/metabolite_centrality.csv
results/glucose_subgraph_centrality.csv
results/glutamine_subgraph_centrality.csv
results/metabolites_disconnected_from_giant.csv
images/degree_distribution.png
images/network_with_glucose_glutamine.png
images/network_without_glucose_glutamine.png
images/glucose_directed_subgraph_depth2.png
images/glutamine_directed_subgraph_depth2.png
images/glucose_glutamine_directed_subgraph_depth2.png
images/network_metrics_comparison.png
```

**FBA** prints a condition-by-condition summary and writes:
```
results/growth_results.csv
```

Example console output from FBA:
```
=== STRICT BIOMASS FBA — Four Nutrient Conditions ===

── NONE ──
  Biomass:                 368.01
  GLC exchange flux:       0.0
  GLN exchange flux:       0.0
  Active uptake exchanges: 6

── GLC+GLN ──
  Biomass:                 368.01
  GLC exchange flux:       -10.0
  GLN exchange flux:       -10.0
  Active uptake exchanges: 8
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
- Biomass production remains constant (~368) across all four nutrient conditions, revealing the model's high internal redundancy
- Glucose and glutamine are actively consumed when available, confirming they are preferred fuels — but the model sustains growth without them by rerouting through alternative internal pathways
- Growth is not controlled by a single metabolic switch; it emerges from the robustness of the network as a whole

---

## Limitations

FBA is a steady-state method — it captures metabolic potential at a single moment but cannot model dynamic adaptation, regulatory signaling, or the lag phase cells experience when switching fuel sources. The consistent biomass output across all conditions also suggests Recon3D contains structural shortcuts that allow the model to bypass nutritional constraints that would be essential in a living cell.

---

## Tech Stack

| Library | Purpose |
|---|---|
| **Julia** | Primary language |
| **COBREXA** | Constraint-based metabolic modeling and FBA |
| **JuMP + GLPK** | Linear programming solver |
| **Graphs.jl + GraphPlot** | Network construction and visualization |
| **AbstractFBCModels / SBMLFBCModels** | SBML model parsing |
| **DataFrames + CSV** | Results export |
| **Plots + StatsPlots + Cairo** | Plotting and image rendering |

---

## Data Source

The **Recon3D** model is a comprehensive genome-scale reconstruction of human metabolism, available from the [BiGG Models database](http://bigg.ucsd.edu/models/Recon3D).
