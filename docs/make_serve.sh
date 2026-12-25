#!/bin/bash
# Build and preview the static site on localhost.
set -eu
cd "$(dirname "${BASH_SOURCE[0]}")/.."
julia --project=docs docs/make.jl
cd docs
npm run docs:preview
