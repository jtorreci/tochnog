# Introduction

Tochnog GNU is a free finite-element program for mechanical, thermal, groundwater and coupled field analyses.

## About this manual

The user manual has two parts. Part I is a narrative guide to running the program, constructing an input file and understanding the analysis methods. Part II is the keyword reference, ordered by topic. Both parts are generated from the Markdown sources in `ProjectDocs/manual-user/`.

This manual documents the currently implemented GNU records, aliases and extensions. It adapts applicable material from the original Tochnog manual, but the program source is authoritative when the old description and current behavior differ. Feature pages also identify known differences from Tochnog Professional, the separate commercial version; availability of a Professional feature must not be assumed from this manual's structure.

## How to begin

1. Read [Basic information](book/basic_information.md) to run a calculation and understand the principal files and analysis families.
2. Read [Input file](input_file.md) for the two-part file structure and runnable examples of ranges, definitions, arithmetic, conditional blocks, counters and control indices.
3. Read [Conventions](conventions.md) for indices, values, degrees of freedom, units, signs and element node order.
4. Work through [Tutorial: elastic block](tutorial_elastic_block.md).
5. Use the [Glossary](glossary.md) and the [keyword reference](README.md) when constructing or reviewing a model.

## Documentation conventions

Record names, file names and degree-of-freedom labels appear in code font. Complete examples use `tochnog` fences and can be run as written. Fragments use plain fences. Known compatibility differences are listed on each feature page and indexed in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
