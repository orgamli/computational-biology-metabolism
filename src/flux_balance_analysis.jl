using COBREXA
using SBMLFBCModels
using SBMLToolkit
using AbstractFBCModels
using AbstractFBCModels.CanonicalModel
using GLPK
using JuMP
using DataFrames
using CSV

# Load SBML
sbml = load_model("data/Recon3D.xml")
println("SBML type: ", typeof(sbml))

# Convert to CanonicalModel (mutable)
model = convert(CanonicalModel.Model, sbml)
println("CanonicalModel type: ", typeof(model))

println("Number of reactions: ", length(model.reactions))
println("Number of metabolites: ", length(model.metabolites))

# Print current bounds for glucose & glutamine
if haskey(model.reactions, "R_EX_glc__D_e")
    r = model.reactions["R_EX_glc__D_e"]
    println("Glucose bounds: lb=", r.lower_bound, " ub=", r.upper_bound)
end
if haskey(model.reactions, "R_EX_gln__L_e")
    r = model.reactions["R_EX_gln__L_e"]
    println("Glutamine bounds: lb=", r.lower_bound, " ub=", r.upper_bound)
end

# Modify bounds (uptake allowed)
if haskey(model.reactions, "R_EX_glc__D_e")
    model.reactions["R_EX_glc__D_e"].lower_bound = -10.0
end
if haskey(model.reactions, "R_EX_gln__L_e")
    model.reactions["R_EX_gln__L_e"].lower_bound = -10.0
end
if haskey(model.reactions, "R_EX_o2_e")
    model.reactions["R_EX_o2_e"].lower_bound = -1000.0
end

# RUN FBA 
res = flux_balance_analysis(model, optimizer = GLPK.Optimizer)
println("Objective value: ", res[:objective])

# Exchange fluxes
println("Glucose EX flux: ", res[:fluxes][:R_EX_glc__D_e])
println("Glutamine EX flux: ", res[:fluxes][:R_EX_gln__L_e])

# Glutamine only
model.reactions["R_EX_glc__D_e"].lower_bound = 0.0
model.reactions["R_EX_gln__L_e"].lower_bound = -10.0
res_gln = flux_balance_analysis(model, optimizer = GLPK.Optimizer)
println("GLN only objective: ", res_gln[:objective])

# Glucose only
model.reactions["R_EX_glc__D_e"].lower_bound = -10.0
model.reactions["R_EX_gln__L_e"].lower_bound = 0.0
res_glc = flux_balance_analysis(model, optimizer = GLPK.Optimizer)
println("GLC only objective: ", res_glc[:objective])

# Neither
model.reactions["R_EX_glc__D_e"].lower_bound = 0.0
model.reactions["R_EX_gln__L_e"].lower_bound = 0.0
res_none = flux_balance_analysis(model, optimizer = GLPK.Optimizer)
println("No GLC / No GLN objective: ", res_none[:objective])

# Find active exchange fluxes (nonzero) in the "no GLC/no GLN" condition
fluxes = res_none[:fluxes]

active_ex = [(String(k), v) for (k, v) in pairs(fluxes)
             if startswith(String(k), "R_EX_") && abs(v) > 1e-6]

println("Active exchange reactions count: ", length(active_ex))
println("First 30 active exchange fluxes:")
for (rid, v) in active_ex[1:min(end, 30)]
    println(rid, " => ", v)
end

# Make a clean copy
m = deepcopy(model)
# Close uptake for all exchange reactions (set lb = 0 if it was negative)
for (rid, rxn) in m.reactions
    if startswith(rid, "R_EX_") && rxn.lower_bound < 0
        rxn.lower_bound = 0.0
    end
end

# (Optional) keep oxygen uptake open if you want aerobic growth
if haskey(m.reactions, "R_EX_o2_e")
    m.reactions["R_EX_o2_e"].lower_bound = -1000.0
end

# Now run FBA on the strictly-closed medium
res_closed = flux_balance_analysis(m, optimizer = GLPK.Optimizer)

println("Objective with ALL EX uptake closed: ", res_closed[:objective])

# Check if any EX flux remains nonzero
active_ex_closed = [(String(k), v) for (k, v) in pairs(res_closed[:fluxes])
                    if startswith(String(k), "R_EX_") && abs(v) > 1e-6]
println("Active EX fluxes after closing uptake: ", length(active_ex_closed))


# STRICT MEDIUM EXPERIMENTS
function run_strict(glc_lb, gln_lb; keep_o2=true)
    m = deepcopy(model)

    # 1) Close uptake for ALL exchange reactions: set lb = 0
    for (rid, rxn) in m.reactions
        if startswith(rid, "R_EX_")
            rxn.lower_bound = 0.0
        end
    end

    # keep O2 uptake open for aerobic growth
    if keep_o2 && haskey(m.reactions, "R_EX_o2_e")
        m.reactions["R_EX_o2_e"].lower_bound = -1000.0
    end

    # Apply the condition bounds
    m.reactions["R_EX_glc__D_e"].lower_bound = glc_lb
    m.reactions["R_EX_gln__L_e"].lower_bound = gln_lb

    # Solve
    res = flux_balance_analysis(m, optimizer = GLPK.Optimizer)

    # Collect *uptake* exchanges actually used (negative flux)
    uptake_ex = [(String(k), v) for (k, v) in pairs(res[:fluxes])
                 if startswith(String(k), "R_EX_") && v < -1e-6]
    sort!(uptake_ex, by = x -> x[2])  # most negative first

    return res, uptake_ex
end

conds = [
    ("NONE", 0.0, 0.0),
    ("GLC only", -10.0, 0.0),
    ("GLN only", 0.0, -10.0),
    ("GLC+GLN", -10.0, -10.0)
]

for (name, glc, gln) in conds
    res, uptake_ex = run_strict(glc, gln)
    println("\n=== ", name, " ===")
    println("Objective: ", res[:objective])
    println("GLC EX flux: ", res[:fluxes][:R_EX_glc__D_e])
    println("GLN EX flux: ", res[:fluxes][:R_EX_gln__L_e])
    println("Uptake EX count: ", length(uptake_ex))
    println("Top uptake EX (up to 10):")
    for (rid, v) in uptake_ex[1:min(end, 10)]
        println("  ", rid, " => ", v)
    end
end



# NEW BIOMASS GOAL
# Find all reactions that look like biomass reactions
biomass_rxns = [
    rid for (rid, rxn) in model.reactions
    if occursin("BIOMASS", uppercase(rid))
]

println("Biomass-related reactions found: ", length(biomass_rxns))
println(biomass_rxns)

for (rid, rxn) in model.reactions
    if rxn.objective_coefficient != 0.0
        println(rid, " => ", rxn.objective_coefficient)
    end
end

# Reset all objective coefficients
for (_, rxn) in model.reactions
    rxn.objective_coefficient = 0.0
end

GLC = "R_EX_glc__D_e"
GLN = "R_EX_gln__L_e"

function run_condition(glc_lb, gln_lb)
    m = deepcopy(model)

    # close uptake by default
    m.reactions[GLC].lower_bound = glc_lb
    m.reactions[GLN].lower_bound = gln_lb

    res = flux_balance_analysis(m, optimizer = GLPK.Optimizer)

    obj = res[:objective]
    glc_flux = res[:fluxes][GLC]
    gln_flux = res[:fluxes][GLN]

    return obj, glc_flux, gln_flux
end

# New biomass objective
# Set biomass objective to BIOMASS_reaction 
function set_objective!(m, obj_rxn::String)
    for (_, rxn) in m.reactions
        rxn.objective_coefficient = 0.0
    end
    m.reactions[obj_rxn].objective_coefficient = 1.0
end

# Close uptake for all exchange reactions
function close_all_ex_uptake!(m)
    ex_ids = [
    rid for (rid, _) in m.reactions
    if startswith(String(rid), "R_EX_")
]
    for rid in ex_ids
        # close uptake only: lb = max(lb, 0.0)
        rxn = m.reactions[rid]
        rxn.lower_bound = max(rxn.lower_bound, 0.0)
    end
    return ex_ids
end

# Open a minimal "base medium" 
function open_base_medium!(m)
    base_open = [
        "R_EX_o2_e",
        "R_EX_h2o_e",
        "R_EX_na1_e",
        "R_EX_k_e",
        "R_EX_cl_e",
        "R_EX_pi_e"
    ]
    for rid in base_open
        if haskey(m.reactions, rid)
            m.reactions[rid].lower_bound = -1000.0
            m.reactions[rid].upper_bound = 1000.0
        end
    end
end

# Run one strict condition
GLC = "R_EX_glc__D_e"
GLN = "R_EX_gln__L_e"
BIOMASS = "R_BIOMASS_reaction"

function run_strict_condition(glc_lb, gln_lb)
    m = deepcopy(model)

    set_objective!(m, BIOMASS)
    close_all_ex_uptake!(m)
    open_base_medium!(m)

    # Open only the nutrients under study
    if haskey(m.reactions, GLC)
        m.reactions[GLC].lower_bound = glc_lb
        m.reactions[GLC].upper_bound = 1000.0
    end
    if haskey(m.reactions, GLN)
        m.reactions[GLN].lower_bound = gln_lb
        m.reactions[GLN].upper_bound = 1000.0
    end

    res = flux_balance_analysis(m, optimizer = GLPK.Optimizer)

    obj = res[:objective]
    glc_flux = haskey(res[:fluxes], GLC) ? res[:fluxes][GLC] : NaN
    gln_flux = haskey(res[:fluxes], GLN) ? res[:fluxes][GLN] : NaN

    # Count how many EX reactions still have uptake (negative flux)
    uptake_ex = [
        (rid, v) for (rid, v) in res[:fluxes]
        if startswith(String(rid), "R_EX_") && v < -1e-9
    ]

    return obj, glc_flux, gln_flux, uptake_ex
end

# Run the 4 conditions
conditions = [
    ("NONE", 0.0, 0.0),
    ("GLC only", -10.0, 0.0),
    ("GLN only", 0.0, -10.0),
    ("GLC + GLN", -10.0, -10.0)
]

println("\n=== STRICT BIOMASS FBA RESULTS ===")
for (name, glc_lb, gln_lb) in conditions
    obj, glc_flux, gln_flux, uptake_ex = run_strict_condition(glc_lb, gln_lb)

    println("\n--- ", name, " ---")
    println("Objective (biomass): ", obj)
    println("GLC EX flux: ", glc_flux)
    println("GLN EX flux: ", gln_flux)
    println("Uptake EX count: ", length(uptake_ex))

    if !isempty(uptake_ex)
        println("Top uptake EX (up to 10):")
        for (rid, v) in uptake_ex[1:min(end, 10)]
            println("  ", rid, " => ", v)
        end
    end
end
