# Shared utilities — loaded directly into the calling scope via include().
# Not a module. Included by main.jl before the analysis modules are loaded.

using COBREXA
using SBMLFBCModels
using AbstractFBCModels
using AbstractFBCModels.CanonicalModel

const MODEL_PATH  = "data/Recon3D.xml"
const RESULTS_DIR = "results"
const IMAGES_DIR  = "images"

"""
Load the Recon3D SBML file at `path` and return it as a mutable CanonicalModel.
Throws a descriptive error if the file does not exist.
"""
function load_metabolic_model(path::String)::CanonicalModel.Model
    isfile(path) || error(
        "Model file not found: $path\n" *
        "Download Recon3D.xml from http://bigg.ucsd.edu/models/Recon3D and place it in data/."
    )
    println("Loading model from: ", path)
    sbml  = load_model(path)
    model = convert(CanonicalModel.Model, sbml)
    println("  Reactions:   ", length(model.reactions))
    println("  Metabolites: ", length(model.metabolites))
    return model
end

"""
Create the results and images output directories if they do not already exist.
"""
function ensure_output_dirs()
    mkpath(RESULTS_DIR)
    mkpath(IMAGES_DIR)
end
