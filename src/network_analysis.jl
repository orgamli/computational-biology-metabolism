# Network Analysis of Recon3D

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

# 1) Load SBML model
sbml = load_model("data/Recon3D.xml")

# 2) Convert to CanonicalModel (structural representation)
model = convert(CanonicalModel.Model, sbml)

println("Reactions: ", length(model.reactions))
println("Metabolites: ", length(model.metabolites))

# Build bipartite metabolic graph

# Node list: metabolites + reactions
met_ids = collect(keys(model.metabolites))
rxn_ids = collect(keys(model.reactions))

node_ids = vcat(met_ids, rxn_ids)
node_index = Dict(id => i for (i, id) in enumerate(node_ids))

# Directed graph
g = DiGraph(length(node_ids))

# Add edges based on stoichiometry
for (rid, rxn) in model.reactions
    r_idx = node_index[rid]
    for (mid, coeff) in rxn.stoichiometry
        m_idx = node_index[mid]
        if coeff < 0
            add_edge!(g, m_idx, r_idx)  # substrate → reaction
        elseif coeff > 0
            add_edge!(g, r_idx, m_idx)  # reaction → product
        end
    end
end

println("Graph built.")
println("Nodes: ", nv(g))
println("Edges: ", ne(g))


# Degree centrality

# Degree of each node
deg = degree(g)

# Build a DataFrame for metabolites only

met_df = DataFrame(
    metabolite = met_ids,
    node_index = [node_index[m] for m in met_ids],
    degree = [deg[node_index[m]] for m in met_ids]
)

# Sort by degree
sort!(met_df, :degree, rev = true)

println("Top 20 metabolites by degree:")
first(met_df, 20)
top_20_degree = first(sort(met_df, :degree, rev=true), 20)
CSV.write("results/top_20_metabolites_degree.csv", top_20_degree)


# Focus on glucose and glutamine
targets = [
    "M_glc__D_c",
    "M_glc__D_e",
    "M_gln__L_c",
    "M_gln__L_e"
]

println("Glucose / Glutamine centrality:")

for m in targets
    if m in met_df.metabolite
        row = met_df[met_df.metabolite .== m, :]
        println(m, " | degree = ", row.degree[1],
                " | rank = ", findfirst(met_df.metabolite .== m))
    else
        println(m, " not found in metabolites")
    end
end


# Betweenness centrality

println("Computing betweenness centrality")

bc = betweenness_centrality(g)

met_df.betweenness = [bc[node_index[m]] for m in met_ids]

sort!(met_df, :betweenness, rev = true)
# Top 20 metabolites by betweenness
println("Top 20 metabolites by betweenness:")
first(met_df, 20)

top_20_betweenness = first(sort(met_df, :betweenness, rev=true), 20)
CSV.write("results/top_20_metabolites_betweenness.csv", top_20_betweenness)

# Glucose / Glutamine betweenness
println("Glucose / Glutamine betweenness:")

for m in targets
    if m in met_df.metabolite
        row = met_df[met_df.metabolite .== m, :]
        println(m,
            " | betweenness = ", row.betweenness[1],
            " | rank = ", findfirst(met_df.metabolite .== m))
    end
end

targets_df = met_df[in.(met_df.metabolite, Ref(targets)), :]

targets_df.rank = [findfirst(met_df.metabolite .== m) for m in targets_df.metabolite]


gln_betweenness = targets_df[targets_df.metabolite .== "M_gln__L_c", :betweenness][1]
glc_betweenness = targets_df[targets_df.metabolite .== "M_glc__D_c", :betweenness][1]
ratio = gln_betweenness / glc_betweenness

println("\n" * "="^30)
println("Glutamine is ", round(ratio, digits=5), " times more 'central' than Glucose.")
CSV.write("results/glucose_glutamine_analysis.csv", targets_df) # Metrics of glucose and glutamine
CSV.write("results/metabolite_centrality.csv", met_df)
println("Centrality table saved to metabolite_centrality.csv")

# Degree histogram
p = histogram(
    met_df.degree,
    bins = 100,
    yscale = :log10,
    label = "Metabolites",
    
    # Colors and fonts
    fillcolor = :skyblue,
    fillalpha = 0.6,
    linecolor = :white,
    linewidth = 0.5,
    
    # Titles
    title = "Metabolic Network Degree Distribution",
    xlabel = "Degree (Number of Connections)",
    ylabel = "Count (Log Scale)",
    
    # General view
    grid = :y,
    framestyle = :box,
    size = (800, 500),
)

# Average line (red)
avg_deg = sum(met_df.degree) / length(met_df.degree)
vline!([avg_deg], line=(:red, :dash, 2), label="Average Degree")

avg_degree = mean(met_df.degree)

println("The average degree (red line value) is: ", avg_degree)
display(p)
savefig("improved_degree_distribution.png")

# Graph visualization

# Convert directed metabolic graph to undirected - visually more asthetic
gU = Graph(g)

glucose_ids = Set(["M_glc__D_c", "M_glc__D_e"])
glutamine_ids = Set(["M_gln__L_c", "M_gln__L_e"])
target_ids = union(glucose_ids, glutamine_ids)
node_colors_A = Vector{Colorant}(undef, nv(gU))

# Coloring glucose and glutamine nodes
for v in 1:nv(gU)
    if node_ids[v] in target_ids
        node_colors_A[v] = colorant"orange"
    else
        node_colors_A[v] = colorant"lightgray"
    end
end

# GRAPH A: Full network with glucose & glutamine highlighted
pA = gplot(
    gU,
    nodefillc = node_colors_A,
    nodelabel = nothing,
    nodesize = 3,
    edgelinewidth = 0.5,
    edgestrokec = colorant"gray70",
)

draw(PNG("network_with_glucose_glutamine.png", 1400px, 1400px), pA)
println("Saved network_with_glucose_glutamine.png")

# Removing glucose and glutamine nodes
remove_nodes = [
    v for v in 1:nv(gU)
    if node_ids[v] in target_ids
]

keep_nodes = setdiff(1:nv(gU), remove_nodes)
gU_no, gU_no_nodes = induced_subgraph(gU, keep_nodes)

# GRAPH B: Full network without glucose & glutamine
pB = gplot(
    gU_no,
    nodefillc = colorant"lightgray",
    nodelabel = nothing,
    nodesize = 3,
    edgelinewidth = 0.5,
    edgestrokec = colorant"gray70",
)

draw(PNG("network_without_glucose_glutamine.png", 1400px, 1400px), pB)
println("Saved network_without_glucose_glutamine.png")

# Calculating connected components
cc_with    = connected_components(gU)
cc_without = connected_components(gU_no)

println("With glucose & glutamine:")
println("  Number of components: ", length(cc_with))
println("  Largest component size: ", maximum(length.(cc_with)))
println()
println("Without glucose & glutamine:")
println("  Number of components: ", length(cc_without))
println("  Largest component size: ", maximum(length.(cc_without)))


# Compute connected components (without glucose/glutamine)
ccs = connected_components(gU_no)

# Find index of the giant component
giant_idx = argmax(length.(ccs))
giant_nodes_sub = ccs[giant_idx]

# Map subgraph indices back to original graph indices
giant_nodes_orig = gU_no_nodes[giant_nodes_sub]
giant_set = Set(giant_nodes_orig)

# Nodes removed from the giant component
dropped_nodes = setdiff(keep_nodes, giant_set)

# Keep only metabolites (exclude reactions)
dropped_metabolites = [
    node_ids[v] for v in dropped_nodes
    if startswith(node_ids[v], "M_")
]

# Summary
println("Total dropped metabolites: ", length(dropped_metabolites))

# Preview first few
println("Example metabolites:")
println(dropped_metabolites[1:min(end, 20)])

# Save to CSV
CSV.write(    "results/metabolites_disconnected_from_giant.csv",
    DataFrame(metabolite = dropped_metabolites))

# Subgraph visualization around glucose and glutamine

glucose_ids = Set(["M_glc__D_c", "M_glc__D_e"])
glutamine_ids = Set(["M_gln__L_c", "M_gln__L_e"])

# Glucose subgraph

glucose_nodes = [
    v for v in 1:nv(g)
    if node_ids[v] in glucose_ids
]
println("Glucose nodes: ", glucose_nodes)

# Collecting 1st degree neighbors
sub_nodes_glc = Set(glucose_nodes)

for v in glucose_nodes
    for n in outneighbors(g, v)
        push!(sub_nodes_glc, n)
    end
    for n in inneighbors(g, v)
        push!(sub_nodes_glc, n)
    end
end

# Collecting 2nd degree neighbors
level1 = collect(sub_nodes_glc)

for v in level1
    for n in outneighbors(g, v)
        push!(sub_nodes_glc, n)
    end
    for n in inneighbors(g, v)
        push!(sub_nodes_glc, n)
    end
end

sub_nodes_glc = collect(sub_nodes_glc)
g_glc_dir, g_glc_nodes = induced_subgraph(g, sub_nodes_glc)
# Graph size (edges) and order (nodes)
println("Glucose subgraph nodes: ", nv(g_glc_dir))
println("Glucose subgraph edges: ", ne(g_glc_dir))

# Glucose node Coloring
node_colors_glc = Vector{Colorant}(undef, nv(g_glc_dir))

for (i, v) in enumerate(g_glc_nodes)
    if node_ids[v] in glucose_ids
        node_colors_glc[i] = colorant"red"
    else
        node_colors_glc[i] = colorant"lightgray"
    end
end

p_glc_dir = gplot(
    g_glc_dir,
    nodefillc = node_colors_glc,
    nodelabel = nothing,
    nodesize = 5,
    edgelinewidth = 1.0,
    edgestrokec = colorant"gray60",
    arrowlengthfrac = 0.04,
    layout = spring_layout
)

draw(PNG("glucose_directed_subgraph_depth2.png", 1200px, 1200px), p_glc_dir)
println("Saved glucose_directed_subgraph_depth2.png")

# Glutamine subgraph

glutamine_nodes = [
    v for v in 1:nv(g)
    if node_ids[v] in glutamine_ids
]
println("Glutamine nodes: ", glutamine_nodes)

# 1st degree neighbors
sub_nodes_gln = Set(glutamine_nodes)

for v in glutamine_nodes
    for n in outneighbors(g, v)
        push!(sub_nodes_gln, n)
    end
    for n in inneighbors(g, v)
        push!(sub_nodes_gln, n)
    end
end

# 2nd degree neighbors
level1 = collect(sub_nodes_gln)

for v in level1
    for n in outneighbors(g, v)
        push!(sub_nodes_gln, n)
    end
    for n in inneighbors(g, v)
        push!(sub_nodes_gln, n)
    end
end

sub_nodes_gln = collect(sub_nodes_gln)
g_gln_dir, g_gln_nodes = induced_subgraph(g, sub_nodes_gln)
# Graph size and order
println("Directed subgraph nodes: ", nv(g_gln_dir))
println("Directed subgraph edges: ", ne(g_gln_dir))

# Glucose node Coloring
node_colors_gln = Vector{Colorant}(undef, nv(g_gln_dir))

for (i, v) in enumerate(g_gln_nodes)
    if node_ids[v] in glutamine_ids
        node_colors_gln[i] = colorant"blue"     # glutamine
    else
        node_colors_gln[i] = colorant"lightgray"
    end
end

p_gln_dir = gplot(
    g_gln_dir,
    nodefillc = node_colors_gln,
    nodelabel = nothing,
    nodesize = 5,
    edgelinewidth = 1.0,
    edgestrokec = colorant"gray60",
    arrowlengthfrac = 0.04,   # directed edges
    layout = spring_layout
)

draw(PNG("glutamine_directed_subgraph_depth2.png", 1200px, 1200px), p_gln_dir)
println("Saved glutamine_directed_subgraph_depth2.png")

# Comparison between metrics of Glutamine and Glucose subgraphs
function centrality_summary(g::SimpleDiGraph)
    DataFrame(
        indegree_mean = mean(indegree(g)),
        indegree_max  = maximum(indegree(g)),
        outdegree_mean = mean(outdegree(g)),
        outdegree_max  = maximum(outdegree(g)),
        betweenness_mean = mean(betweenness_centrality(g)),
        betweenness_max  = maximum(betweenness_centrality(g)),
        closeness_mean = mean(closeness_centrality(g)),
        closeness_max  = maximum(closeness_centrality(g)),
        nodes = nv(g),
        edges = ne(g)
    )
end

glu_stats = centrality_summary(g_glc_dir)
CSV.write("results/glucose_subgraph_centrality.csv", glu_stats)

gln_stats = centrality_summary(g_gln_dir)
CSV.write("results/glutamine_subgraph_centrality.csv", gln_stats)

# Bar chart comparison
metrics = ["Avg Degree", "Avg Betweenness", "Avg Closeness"]

# Computing glucose metrics
glu_avg_degree = (glu_stats.indegree_mean[1] + glu_stats.outdegree_mean[1]) / 2
glu_avg_betweenness = glu_stats.betweenness_mean[1]
glu_avg_closeness = glu_stats.closeness_mean[1]

glucose_vals = [
    glu_avg_degree,
    glu_avg_betweenness,
    glu_avg_closeness
]
# Computing glutamine metrics
gln_avg_degree = (gln_stats.indegree_mean[1] + gln_stats.outdegree_mean[1]) / 2
gln_avg_betweenness = gln_stats.betweenness_mean[1]
gln_avg_closeness = gln_stats.closeness_mean[1]

glutamine_vals = [
    gln_avg_degree,
    gln_avg_betweenness,
    gln_avg_closeness
]

values_matrix = hcat(
    glucose_vals,
    glutamine_vals
)

groupedbar(
    metrics,
    values_matrix,
    label = ["Glucose" "Glutamine"],
    bar_position = :dodge,
    bar_width = 0.7,
    color = [:orange :steelblue],
    title = "Comparison of Network Metrics",
    ylabel = "Value",
    yscale = :log10,
    size = (900, 500)
)
savefig("network_metrics_comparison.png")
println("Saved network_metrics_comparison.png")

# General subgraph with glucose and glutamine
# Center node indices
center_nodes = Int[]
for m in target_ids
    if haskey(node_index, m)
        push!(center_nodes, node_index[m])
    end
end

for v in center_nodes
    println("  ", node_ids[v])
end

# Collect nodes up to depth 2
sub_nodes = Set(center_nodes)

for v in center_nodes
    # depth 1
    neigh1 = union(inneighbors(g, v), outneighbors(g, v))
    for n1 in neigh1
        push!(sub_nodes, n1)

        # depth 2
        neigh2 = union(inneighbors(g, n1), outneighbors(g, n1))
        for n2 in neigh2
            push!(sub_nodes, n2)
        end
    end
end

sub_nodes = collect(sub_nodes)

# Build subgraph
sg, sg_nodes = induced_subgraph(g, sub_nodes)

println("Subgraph nodes: ", nv(sg))
println("Subgraph edges: ", ne(sg))

# Verify glucose & glutamine presence
println("Target metabolites in subgraph:")
for v in sg_nodes
    if node_ids[v] in target_ids
        println("  ", node_ids[v])
    end
end

# Node coloring
node_colors = Vector{Colorant}(undef, length(sg_nodes))

for (i, v) in enumerate(sg_nodes)
    name = node_ids[v]
    if name in glucose_ids
        node_colors[i] = colorant"orange"
    elseif name in glutamine_ids
        node_colors[i] = colorant"green"
    else
        node_colors[i] = colorant"skyblue"
    end
end

# Label glucose and glutamine only
labels = [
    node_ids[v] in target_ids ? node_ids[v] : ""
    for v in sg_nodes
]

p = gplot(
    sg,
    nodefillc = node_colors,
    nodelabel = labels,
    nodesize = 4,
    nodelabelsize = 6,
    edgestrokec = colorant"gray70",
    arrowlengthfrac = 0.02,
    background_color = colorant"white"
)

draw(PNG("glucose_glutamine_directed_subgraph_depth2.png", 1200px, 1200px), p)
println("Saved glucose_glutamine_directed_subgraph_depth2.png")