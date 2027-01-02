# Optifold

Current version: v0.1.0

This is the official documentation for Optifold, a product by ExAnte Labs (https://exantelabs.org/). Optifold aims to innovate the world of protein folding by finding ways to reduce time and computational cost (GPU) while maintaining accuracy for under-resourced labs.

## Optifold Coverage

We would like to introduce our first research tool, Optifold Coverage! This tool focuses on the coverage of protein structure comparisons; it helps researchers understand how much of a structure is represented in a comparison, rather than relying on an "overall similarity score." An initial version of the Python code is available in this repo.

Therefore, Optifold Coverage identifies near-identical proteins to prevent wasted time and computational cost on duplicate predictions. This tool is based on local C-alpha distance checks, inspired by Mariani et al. (2013) (https://doi.org/10.1093/bioinformatics/btt473). The tool is also inspired by FoldMason (https://doi.org/10.1126/science.ads6733); however, it uses a different formula.

If you have any questions or concerns, or would like to collaborate, please contact us at cmhionis@gmail.com.
