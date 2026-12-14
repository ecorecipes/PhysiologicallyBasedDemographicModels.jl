#!/usr/bin/env bash
# Build the Documenter.jl HTML site.
#
# Usage:
#   bash scripts/build_docs.sh                 # HTML only (default)
#   PBDM_BUILD_PDF=true  bash scripts/build_docs.sh   # also build a PDF
#   PBDM_RERENDER=true   bash scripts/build_docs.sh   # re-run quarto render
#                                                     # for each vignette
#
# Output: docs/build/  (open docs/build/index.html in a browser)
set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -f docs/Manifest.toml ]; then
  julia --project=docs -e '
    using Pkg
    Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/ecorecipes/EcorecipesRegistry.git"))
    Pkg.develop(Pkg.PackageSpec(path="."))
    Pkg.add(["StructuredPopulationCore", "Documenter"])
    Pkg.instantiate()'
fi

julia --project=docs docs/make.jl
echo
echo "Docs built: docs/build/index.html"
