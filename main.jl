# Pipeline entry point for the Recon3D glucose/glutamine analysis.
#
# Execution order:
#   1. Load the metabolic model once (shared between both stages)
#   2. Network analysis  — graph construction, centrality, visualizations
#   3. Flux balance analysis — biomass simulation under four nutrient conditions
#
# Usage (from the project root directory):
#   julia --project main.jl

# Set working directory to the project root so relative paths (data/, results/)
# resolve correctly regardless of where Julia was launched from.
cd(@__DIR__)

include("src/utils.jl")                  # load_metabolic_model, path constants
include("src/network_analysis.jl")       # module NetworkAnalysis
include("src/flux_balance_analysis.jl")  # module FluxBalanceAnalysis

function main()::Int
    println("═"^60)
    println("Recon3D Metabolic Analysis Pipeline")
    println("═"^60)

    ensure_output_dirs()

    # ── Load model (shared between both stages) ────────────────────────────────
    model = try
        load_metabolic_model(MODEL_PATH)
    catch e
        @error "Failed to load metabolic model — cannot proceed" exception = (e, catch_backtrace())
        return 1
    end

    # ── Stage 1: Network Analysis ──────────────────────────────────────────────
    println("\n", "─"^60)
    println("STAGE 1: Network Analysis")
    println("─"^60)

    network_results = try
        NetworkAnalysis.run(model)
    catch e
        @error "Network analysis failed — aborting pipeline before FBA" exception = (e, catch_backtrace())
        return 1
    end

    # ── Stage 2: Flux Balance Analysis ────────────────────────────────────────
    println("\n", "─"^60)
    println("STAGE 2: Flux Balance Analysis")
    println("─"^60)

    try
        FluxBalanceAnalysis.run(model, network_results)
    catch e
        @error "Flux balance analysis failed" exception = (e, catch_backtrace())
        return 1
    end

    # ── Summary ───────────────────────────────────────────────────────────────
    println("\n", "═"^60)
    println("Pipeline complete.")
    println("  CSV results: $(RESULTS_DIR)/")
    println("  PNG images:  $(IMAGES_DIR)/")
    println("═"^60)
    return 0
end

exit(main())
