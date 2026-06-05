module FluxBalanceAnalysis

# Simulates biomass production in the Recon3D genome-scale metabolic model
# under four nutrient conditions (NONE / GLC / GLN / GLC+GLN) using a
# strict minimal medium with GLPK as the linear programming solver.
#
# Accepts a NetworkResults value from the network_analysis module and prints
# key structural findings as context before reporting flux results.

using COBREXA
using SBMLFBCModels
using AbstractFBCModels
using AbstractFBCModels.CanonicalModel
using GLPK
using DataFrames
using CSV

export run, FBAResults

# ── Configuration ─────────────────────────────────────────────────────────────

const RESULTS_DIR    = "results"
const FLUX_THRESHOLD = 1e-9

const GLC_EXCHANGE = "R_EX_glc__D_e"
const GLN_EXCHANGE = "R_EX_gln__L_e"
const BIOMASS_RXN  = "R_BIOMASS_reaction"

# Minimal aerobic base medium: always open, regardless of experimental condition.
const BASE_MEDIUM = [
    "R_EX_o2_e",
    "R_EX_h2o_e",
    "R_EX_na1_e",
    "R_EX_k_e",
    "R_EX_cl_e",
    "R_EX_pi_e",
]

# Each tuple: (condition label, glucose lower bound, glutamine lower bound).
# A negative lower bound allows uptake; 0.0 blocks it.
const CONDITIONS = [
    ("NONE",    0.0,   0.0),
    ("GLC",    -10.0,  0.0),
    ("GLN",     0.0,  -10.0),
    ("GLC+GLN", -10.0, -10.0),
]

# ── Result Type ───────────────────────────────────────────────────────────────

"""
Holds the outputs of the FBA stage.
`condition_results` is a vector of NamedTuples, one per experimental condition.
"""
struct FBAResults
    condition_results :: Vector
end

# ── Model Manipulation Helpers ────────────────────────────────────────────────

"""
Set a single reaction as the sole FBA objective (all others zeroed).
Throws if the reaction ID is absent from the model.
"""
function set_objective!(model::CanonicalModel.Model, objective_rxn::String)
    for (_, rxn) in model.reactions
        rxn.objective_coefficient = 0.0
    end
    haskey(model.reactions, objective_rxn) ||
        error("Objective reaction not found: ", objective_rxn)
    model.reactions[objective_rxn].objective_coefficient = 1.0
end

"""
Close all exchange uptake fluxes by setting lb = 0 for any R_EX_ with lb < 0.
"""
function close_all_exchange_uptake!(model::CanonicalModel.Model)
    for (rid, rxn) in model.reactions
        if startswith(String(rid), "R_EX_") && rxn.lower_bound < 0
            rxn.lower_bound = 0.0
        end
    end
end

"""
Open the minimal aerobic base medium with generous bounds for essential ions and O₂.
"""
function open_base_medium!(model::CanonicalModel.Model)
    for rid in BASE_MEDIUM
        if haskey(model.reactions, rid)
            model.reactions[rid].lower_bound = -1000.0
            model.reactions[rid].upper_bound =  1000.0
        end
    end
end

"""
Set the exchange lower bound for one nutrient. Logs a warning if the reaction is absent.
"""
function set_exchange_bound!(model::CanonicalModel.Model, rxn_id::String, lb::Float64)
    if haskey(model.reactions, rxn_id)
        model.reactions[rxn_id].lower_bound = lb
        model.reactions[rxn_id].upper_bound = 1000.0
    else
        @warn "Exchange reaction not found: $rxn_id"
    end
end

# ── FBA Execution ─────────────────────────────────────────────────────────────

"""
Run FBA on a deep copy of `base_model` under one strict nutrient condition.

Sets up a minimal medium (BASE_MEDIUM only) and then opens glucose and/or
glutamine according to `glc_lb` / `gln_lb`. Negative values allow uptake.

Returns a NamedTuple with:
  - `condition`:        condition label string
  - `biomass`:          FBA objective value
  - `glc_flux`:         glucose exchange flux
  - `gln_flux`:         glutamine exchange flux
  - `uptake_exchanges`: [(reaction_id, flux)] sorted most-negative first
"""
function run_strict_condition(
    base_model::CanonicalModel.Model,
    condition_label::String,
    glc_lb::Float64,
    gln_lb::Float64
)
    m = deepcopy(base_model)
    set_objective!(m, BIOMASS_RXN)
    close_all_exchange_uptake!(m)
    open_base_medium!(m)
    set_exchange_bound!(m, GLC_EXCHANGE, glc_lb)
    set_exchange_bound!(m, GLN_EXCHANGE, gln_lb)

    result = flux_balance_analysis(m; optimizer=GLPK.Optimizer)

    glc_flux = get(result[:fluxes], Symbol(GLC_EXCHANGE), NaN)
    gln_flux = get(result[:fluxes], Symbol(GLN_EXCHANGE), NaN)

    uptake_exchanges = sort!(
        [(String(rid), v)
         for (rid, v) in pairs(result[:fluxes])
         if startswith(String(rid), "R_EX_") && v < -FLUX_THRESHOLD],
        by=x -> x[2]
    )

    return (
        condition        = condition_label,
        biomass          = result[:objective],
        glc_flux         = glc_flux,
        gln_flux         = gln_flux,
        uptake_exchanges = uptake_exchanges,
    )
end

# ── Output ────────────────────────────────────────────────────────────────────

"""
Print key structural metrics from the network analysis stage as context,
linking the topological findings to the functional FBA conditions being tested.
"""
function print_network_context(nr)
    println("\n  Structural context from network analysis:")
    df = nr.centrality_df

    for (label, id) in [("Glucose   (M_glc__D_c)", "M_glc__D_c"),
                         ("Glutamine (M_gln__L_c)", "M_gln__L_c")]
        rows = df[df.metabolite .== id, :]
        if !isempty(rows)
            println("    ", label,
                    " | degree = ",      rows.degree[1],
                    " | betweenness = ", round(rows.betweenness[1], digits=6))
        end
    end

    println("    Glucose subgraph:   ",
            nr.glc_subgraph_stats.nodes[1], " nodes, ",
            nr.glc_subgraph_stats.edges[1], " edges")
    println("    Glutamine subgraph: ",
            nr.gln_subgraph_stats.nodes[1], " nodes, ",
            nr.gln_subgraph_stats.edges[1], " edges")
    println("    Metabolites disconnected when both removed: ",
            length(nr.disconnected_metabolites))
end

"""
Print a formatted summary for one FBA condition result to stdout.
"""
function print_condition_result(r)
    println("\n── ", r.condition, " ──")
    println("  Biomass:                 ", r.biomass)
    println("  GLC exchange flux:       ", r.glc_flux)
    println("  GLN exchange flux:       ", r.gln_flux)
    println("  Active uptake exchanges: ", length(r.uptake_exchanges))
    if !isempty(r.uptake_exchanges)
        println("  Top 10:")
        for (rid, v) in r.uptake_exchanges[1:min(10, end)]
            println("    ", rid, " => ", round(v, digits=6))
        end
    end
end

"""
Write a summary table of all FBA condition results to a CSV file.
Each row is one condition; `uptake_count` is the number of active uptake exchanges.
"""
function save_results(results::Vector, output_path::String)
    df = DataFrame(
        condition    = [r.condition  for r in results],
        biomass      = [r.biomass    for r in results],
        glc_flux     = [r.glc_flux   for r in results],
        gln_flux     = [r.gln_flux   for r in results],
        uptake_count = [length(r.uptake_exchanges) for r in results],
    )
    CSV.write(output_path, df)
    println("Results saved to: ", output_path)
end

# ── Public Interface ──────────────────────────────────────────────────────────

"""
    run(model, network_results) -> FBAResults

Execute the full FBA pipeline on a pre-loaded CanonicalModel.

`network_results` is the `NetworkResults` value returned by `NetworkAnalysis.run`.
Key structural findings are printed as context before the flux simulations begin.
Writes a summary CSV to `results/growth_results.csv`.
"""
function run(model::CanonicalModel.Model, network_results)::FBAResults
    print_network_context(network_results)

    println("\n=== STRICT BIOMASS FBA — Four Nutrient Conditions ===")
    results = [
        run_strict_condition(model, label, glc_lb, gln_lb)
        for (label, glc_lb, gln_lb) in CONDITIONS
    ]

    for r in results
        print_condition_result(r)
    end

    save_results(results, joinpath(RESULTS_DIR, "growth_results.csv"))
    println("\nFlux balance analysis complete.")
    return FBAResults(results)
end

end # module FluxBalanceAnalysis
