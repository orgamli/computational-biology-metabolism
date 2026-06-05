module NetworkAnalysis

# Constructs a directed bipartite graph from the Recon3D genome-scale model,
# computes centrality metrics, and produces visualizations that characterize
# the topological roles of glucose and glutamine within the human metabolic network.

using COBREXA
using SBMLFBCModels
using AbstractFBCModels
using AbstractFBCModels.CanonicalModel
using Graphs
using Statistics
using DataFrames
using CSV
using Plots
using StatsPlots
using Cairo
using GraphPlot
using Compose
using Colors

export run, NetworkResults

# ── Configuration ─────────────────────────────────────────────────────────────

const RESULTS_DIR    = "results"
const IMAGES_DIR     = "images"
const SUBGRAPH_DEPTH = 2
const TOP_N          = 20

const GLUCOSE_IDS   = Set(["M_glc__D_c", "M_glc__D_e"])
const GLUTAMINE_IDS = Set(["M_gln__L_c", "M_gln__L_e"])
const TARGET_IDS    = union(GLUCOSE_IDS, GLUTAMINE_IDS)

# ── Result Type ───────────────────────────────────────────────────────────────

"""
Holds the outputs of the network analysis stage, passed to downstream modules.
"""
struct NetworkResults
    centrality_df            :: DataFrame   # all metabolites with degree + betweenness
    disconnected_metabolites :: Vector{String}  # metabolites losing giant-component membership
    glc_subgraph_stats       :: DataFrame   # one-row summary for glucose neighborhood
    gln_subgraph_stats       :: DataFrame   # one-row summary for glutamine neighborhood
end

# ── Graph Construction ────────────────────────────────────────────────────────

"""
Build a directed bipartite graph from a CanonicalModel.

Nodes are all metabolites and reactions. Edges encode stoichiometry:
  - substrate → reaction  (negative stoichiometric coefficient)
  - reaction  → product   (positive stoichiometric coefficient)

Returns (graph, node_ids, node_index).
"""
function build_bipartite_graph(model::CanonicalModel.Model)
    met_ids    = collect(keys(model.metabolites))
    rxn_ids    = collect(keys(model.reactions))
    node_ids   = vcat(met_ids, rxn_ids)
    node_index = Dict(id => i for (i, id) in enumerate(node_ids))

    g = DiGraph(length(node_ids))

    for (rid, rxn) in model.reactions
        r_idx = node_index[rid]
        for (mid, coeff) in rxn.stoichiometry
            m_idx = node_index[mid]
            if coeff < 0
                add_edge!(g, m_idx, r_idx)   # substrate → reaction
            elseif coeff > 0
                add_edge!(g, r_idx, m_idx)   # reaction → product
            end
        end
    end

    println("Graph built: ", nv(g), " nodes, ", ne(g), " edges")
    return g, node_ids, node_index
end

# ── Centrality Analysis ───────────────────────────────────────────────────────

"""
Compute degree and betweenness centrality for all metabolite nodes.
Returns a DataFrame sorted by betweenness descending.
"""
function compute_centrality_metrics(
    g::DiGraph,
    met_ids::Vector{String},
    node_index::Dict{String, Int}
)::DataFrame
    deg = degree(g)
    println("Computing betweenness centrality (may take several minutes)…")
    bc = betweenness_centrality(g)

    df = DataFrame(
        metabolite  = met_ids,
        node_index  = [node_index[m] for m in met_ids],
        degree      = [deg[node_index[m]] for m in met_ids],
        betweenness = [bc[node_index[m]]  for m in met_ids],
    )
    sort!(df, :betweenness, rev=true)
    return df
end

"""
Print degree and betweenness centrality for a set of target metabolite IDs.
"""
function report_target_centrality(df::DataFrame, target_ids)
    println("\nCentrality of target metabolites:")
    for m in target_ids
        rows = df[df.metabolite .== m, :]
        if isempty(rows)
            println("  ", m, " — not found")
        else
            rank = findfirst(df.metabolite .== m)
            println("  ", m,
                    " | degree = ",      rows.degree[1],
                    " | betweenness = ", round(rows.betweenness[1], digits=6),
                    " | rank = ",        rank)
        end
    end
end

# ── Subgraph Extraction ───────────────────────────────────────────────────────

"""
Collect all node indices within `depth` hops of any seed node using BFS.
Traverses both in- and out-neighbors to capture the full neighborhood.
"""
function collect_neighborhood(
    g::DiGraph,
    seed_indices::Vector{Int},
    depth::Int
)::Vector{Int}
    visited  = Set(seed_indices)
    frontier = seed_indices

    for _ in 1:depth
        next = Int[]
        for v in frontier
            for n in Iterators.flatten((inneighbors(g, v), outneighbors(g, v)))
                if n ∉ visited
                    push!(visited, n)
                    push!(next, n)
                end
            end
        end
        frontier = next
    end

    return collect(visited)
end

"""
Build a depth-bounded directed subgraph around a set of target metabolite IDs.
Returns (subgraph, subgraph_node_indices).
"""
function extract_metabolite_subgraph(
    g::DiGraph,
    node_ids::Vector{String},
    node_index::Dict{String, Int},
    target_metabolite_ids::Set{String},
    depth::Int
)
    seed_indices = [node_index[m] for m in target_metabolite_ids if haskey(node_index, m)]
    neighborhood = collect_neighborhood(g, seed_indices, depth)
    return induced_subgraph(g, neighborhood)
end

# ── Centrality Summary ────────────────────────────────────────────────────────

"""
Compute a one-row summary DataFrame of centrality statistics for a directed subgraph.
"""
function summarize_subgraph_centrality(g::DiGraph)::DataFrame
    DataFrame(
        indegree_mean    = mean(indegree(g)),
        indegree_max     = maximum(indegree(g)),
        outdegree_mean   = mean(outdegree(g)),
        outdegree_max    = maximum(outdegree(g)),
        betweenness_mean = mean(betweenness_centrality(g)),
        betweenness_max  = maximum(betweenness_centrality(g)),
        closeness_mean   = mean(closeness_centrality(g)),
        closeness_max    = maximum(closeness_centrality(g)),
        nodes            = nv(g),
        edges            = ne(g),
    )
end

# ── Robustness Analysis ───────────────────────────────────────────────────────

"""
Analyze how removing target metabolites changes network connectivity.
Reports connected component counts and returns metabolites that drop out
of the giant component after the targets are removed.
"""
function analyze_robustness(
    ug::Graph,
    node_ids::Vector{String},
    target_ids::Set{String},
    reduced_graph::Graph,
    reduced_nodes::Vector{Int}
)::Vector{String}
    cc_with    = connected_components(ug)
    cc_without = connected_components(reduced_graph)

    println("\nNetwork robustness (connected components):")
    println("  With targets:    ", length(cc_with),
            " components, largest = ", maximum(length.(cc_with)))
    println("  Without targets: ", length(cc_without),
            " components, largest = ", maximum(length.(cc_without)))

    giant_sub_nodes  = cc_without[argmax(length.(cc_without))]
    giant_orig_nodes = Set(reduced_nodes[giant_sub_nodes])

    keep_indices = [v for v in 1:nv(ug) if !(node_ids[v] in target_ids)]
    disconnected = [
        node_ids[v]
        for v in keep_indices
        if v ∉ giant_orig_nodes && startswith(node_ids[v], "M_")
    ]

    println("  Metabolites disconnected from giant component: ", length(disconnected))
    return disconnected
end

# ── Visualizations ────────────────────────────────────────────────────────────

"""
Save a log-scale degree distribution histogram with a mean-degree reference line.
"""
function plot_degree_distribution(df::DataFrame, output_path::String)
    avg = mean(df.degree)
    p = histogram(
        df.degree;
        bins       = 100,
        yscale     = :log10,
        label      = "Metabolites",
        fillcolor  = :skyblue,
        fillalpha  = 0.6,
        linecolor  = :white,
        linewidth  = 0.5,
        title      = "Metabolic Network Degree Distribution",
        xlabel     = "Degree (Number of Connections)",
        ylabel     = "Count (Log Scale)",
        grid       = :y,
        framestyle = :box,
        size       = (800, 500),
    )
    vline!([avg]; line=(:red, :dash, 2), label="Average Degree")
    println("  Average degree: ", round(avg, digits=2))
    savefig(p, output_path)
    println("Saved: ", output_path)
end

"""
Save a full-network visualization with target metabolites highlighted in orange.
Returns the undirected version of the graph for downstream use.
"""
function plot_full_network(
    g::DiGraph,
    node_ids::Vector{String},
    target_ids::Set{String},
    output_path::String
)::Graph
    ug = Graph(g)
    node_colors = [
        id in target_ids ? colorant"orange" : colorant"lightgray"
        for id in node_ids
    ]
    p = gplot(
        ug;
        nodefillc     = node_colors,
        nodelabel     = nothing,
        nodesize      = 3,
        edgelinewidth = 0.5,
        edgestrokec   = colorant"gray70",
    )
    draw(PNG(output_path, 1400px, 1400px), p)
    println("Saved: ", output_path)
    return ug
end

"""
Remove target nodes from the network, save the resulting visualization, and
return the reduced graph with its original-index node mapping.
"""
function plot_network_without_targets(
    ug::Graph,
    node_ids::Vector{String},
    target_ids::Set{String},
    output_path::String
)
    keep_indices = [v for v in 1:nv(ug) if !(node_ids[v] in target_ids)]
    reduced_graph, reduced_nodes = induced_subgraph(ug, keep_indices)

    p = gplot(
        reduced_graph;
        nodefillc     = colorant"lightgray",
        nodelabel     = nothing,
        nodesize      = 3,
        edgelinewidth = 0.5,
        edgestrokec   = colorant"gray70",
    )
    draw(PNG(output_path, 1400px, 1400px), p)
    println("Saved: ", output_path)
    return reduced_graph, reduced_nodes
end

"""
Save a directed subgraph visualization for a single nutrient, highlighting
its seed metabolites in the given color.
"""
function plot_nutrient_subgraph(
    subgraph::DiGraph,
    subgraph_nodes::Vector{Int},
    node_ids::Vector{String},
    target_ids::Set{String},
    highlight_color::Colorant,
    output_path::String
)
    colors = [
        node_ids[v] in target_ids ? highlight_color : colorant"lightgray"
        for v in subgraph_nodes
    ]
    p = gplot(
        subgraph;
        nodefillc       = colors,
        nodelabel       = nothing,
        nodesize        = 5,
        edgelinewidth   = 1.0,
        edgestrokec     = colorant"gray60",
        arrowlengthfrac = 0.04,
        layout          = spring_layout,
    )
    draw(PNG(output_path, 1200px, 1200px), p)
    println("Saved: ", output_path)
end

"""
Save a combined directed subgraph with glucose (orange), glutamine (green),
and shared neighbors (skyblue) color-coded separately. Only seed metabolites
are labeled.
"""
function plot_combined_subgraph(
    subgraph::DiGraph,
    subgraph_nodes::Vector{Int},
    node_ids::Vector{String},
    glucose_ids::Set{String},
    glutamine_ids::Set{String},
    output_path::String
)
    all_targets = union(glucose_ids, glutamine_ids)

    colors = map(subgraph_nodes) do v
        name = node_ids[v]
        name in glucose_ids   ? colorant"orange" :
        name in glutamine_ids ? colorant"green"  : colorant"skyblue"
    end

    labels = [node_ids[v] in all_targets ? node_ids[v] : "" for v in subgraph_nodes]

    p = gplot(
        subgraph;
        nodefillc        = colors,
        nodelabel        = labels,
        nodesize         = 4,
        nodelabelsize    = 6,
        edgestrokec      = colorant"gray70",
        arrowlengthfrac  = 0.02,
        background_color = colorant"white",
    )
    draw(PNG(output_path, 1200px, 1200px), p)
    println("Saved: ", output_path)
end

"""
Save a grouped bar chart comparing average degree, betweenness, and closeness
between glucose and glutamine subgraphs on a log scale.
"""
function plot_metric_comparison(
    glc_stats::DataFrame,
    gln_stats::DataFrame,
    output_path::String
)
    metrics = ["Avg Degree", "Avg Betweenness", "Avg Closeness"]
    glucose_vals = [
        (glc_stats.indegree_mean[1] + glc_stats.outdegree_mean[1]) / 2,
        glc_stats.betweenness_mean[1],
        glc_stats.closeness_mean[1],
    ]
    glutamine_vals = [
        (gln_stats.indegree_mean[1] + gln_stats.outdegree_mean[1]) / 2,
        gln_stats.betweenness_mean[1],
        gln_stats.closeness_mean[1],
    ]

    groupedbar(
        metrics,
        hcat(glucose_vals, glutamine_vals);
        label        = ["Glucose" "Glutamine"],
        bar_position = :dodge,
        bar_width    = 0.7,
        color        = [:orange :steelblue],
        title        = "Comparison of Network Metrics",
        ylabel       = "Value",
        yscale       = :log10,
        size         = (900, 500),
    )
    savefig(output_path)
    println("Saved: ", output_path)
end

# ── Public Interface ──────────────────────────────────────────────────────────

"""
    run(model) -> NetworkResults

Execute the full network analysis pipeline on a pre-loaded CanonicalModel.
Writes CSV tables to `results/` and PNG visualizations to `images/`.
Returns a `NetworkResults` struct for use by downstream modules.
"""
function run(model::CanonicalModel.Model)::NetworkResults
    g, node_ids, node_index = build_bipartite_graph(model)
    met_ids = collect(keys(model.metabolites))

    # ── Centrality ────────────────────────────────────────────────────────────
    centrality_df = compute_centrality_metrics(g, met_ids, node_index)
    report_target_centrality(centrality_df, TARGET_IDS)

    glc_row = centrality_df[centrality_df.metabolite .== "M_glc__D_c", :]
    gln_row = centrality_df[centrality_df.metabolite .== "M_gln__L_c", :]
    if !isempty(glc_row) && !isempty(gln_row) && glc_row.betweenness[1] > 0
        ratio = gln_row.betweenness[1] / glc_row.betweenness[1]
        println("\nGlutamine is ", round(ratio, digits=5),
                "× more central (betweenness) than glucose.")
    end

    CSV.write(joinpath(RESULTS_DIR, "top_20_metabolites_degree.csv"),
              first(sort(centrality_df, :degree, rev=true), TOP_N))
    CSV.write(joinpath(RESULTS_DIR, "top_20_metabolites_betweenness.csv"),
              first(centrality_df, TOP_N))
    CSV.write(joinpath(RESULTS_DIR, "glucose_glutamine_analysis.csv"),
              centrality_df[in.(centrality_df.metabolite, Ref(TARGET_IDS)), :])
    CSV.write(joinpath(RESULTS_DIR, "metabolite_centrality.csv"), centrality_df)

    # ── Degree distribution ───────────────────────────────────────────────────
    plot_degree_distribution(
        centrality_df,
        joinpath(IMAGES_DIR, "degree_distribution.png")
    )

    # ── Full-network visualizations ───────────────────────────────────────────
    undirected_graph = plot_full_network(
        g, node_ids, TARGET_IDS,
        joinpath(IMAGES_DIR, "network_with_glucose_glutamine.png")
    )

    reduced_graph, reduced_nodes = plot_network_without_targets(
        undirected_graph, node_ids, TARGET_IDS,
        joinpath(IMAGES_DIR, "network_without_glucose_glutamine.png")
    )

    # ── Robustness ────────────────────────────────────────────────────────────
    disconnected = analyze_robustness(
        undirected_graph, node_ids, TARGET_IDS, reduced_graph, reduced_nodes
    )
    CSV.write(joinpath(RESULTS_DIR, "metabolites_disconnected_from_giant.csv"),
              DataFrame(metabolite=disconnected))

    # ── Glucose subgraph ──────────────────────────────────────────────────────
    println("\nBuilding glucose subgraph (depth ", SUBGRAPH_DEPTH, ")…")
    glc_subgraph, glc_nodes = extract_metabolite_subgraph(
        g, node_ids, node_index, GLUCOSE_IDS, SUBGRAPH_DEPTH
    )
    println("  Nodes: ", nv(glc_subgraph), ", Edges: ", ne(glc_subgraph))

    plot_nutrient_subgraph(
        glc_subgraph, glc_nodes, node_ids, GLUCOSE_IDS,
        colorant"red",
        joinpath(IMAGES_DIR, "glucose_directed_subgraph_depth2.png")
    )

    glc_stats = summarize_subgraph_centrality(glc_subgraph)
    CSV.write(joinpath(RESULTS_DIR, "glucose_subgraph_centrality.csv"), glc_stats)

    # ── Glutamine subgraph ────────────────────────────────────────────────────
    println("\nBuilding glutamine subgraph (depth ", SUBGRAPH_DEPTH, ")…")
    gln_subgraph, gln_nodes = extract_metabolite_subgraph(
        g, node_ids, node_index, GLUTAMINE_IDS, SUBGRAPH_DEPTH
    )
    println("  Nodes: ", nv(gln_subgraph), ", Edges: ", ne(gln_subgraph))

    plot_nutrient_subgraph(
        gln_subgraph, gln_nodes, node_ids, GLUTAMINE_IDS,
        colorant"blue",
        joinpath(IMAGES_DIR, "glutamine_directed_subgraph_depth2.png")
    )

    gln_stats = summarize_subgraph_centrality(gln_subgraph)
    CSV.write(joinpath(RESULTS_DIR, "glutamine_subgraph_centrality.csv"), gln_stats)

    # ── Metric comparison chart ───────────────────────────────────────────────
    plot_metric_comparison(
        glc_stats, gln_stats,
        joinpath(IMAGES_DIR, "network_metrics_comparison.png")
    )

    # ── Combined subgraph ─────────────────────────────────────────────────────
    println("\nBuilding combined glucose + glutamine subgraph (depth ", SUBGRAPH_DEPTH, ")…")
    combined_subgraph, combined_nodes = extract_metabolite_subgraph(
        g, node_ids, node_index, TARGET_IDS, SUBGRAPH_DEPTH
    )
    println("  Nodes: ", nv(combined_subgraph), ", Edges: ", ne(combined_subgraph))

    plot_combined_subgraph(
        combined_subgraph, combined_nodes, node_ids, GLUCOSE_IDS, GLUTAMINE_IDS,
        joinpath(IMAGES_DIR, "glucose_glutamine_directed_subgraph_depth2.png")
    )

    println("\nNetwork analysis complete.")
    return NetworkResults(centrality_df, disconnected, glc_stats, gln_stats)
end

end # module NetworkAnalysis
