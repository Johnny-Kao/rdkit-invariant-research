# RDKit invariant research

Independent public research, not an upstream fork. RD-12 investigates whether the tautomer scoring prefilter is conservative with respect to aromaticity changes during enumeration.

Baseline: RDKit Release_2026_09_3 (2b54009e0b381fa12447402412dd0701d16f8138). The probe calls the native optimized and complete scorers and compares native default and explicit-score canonicalization. The experimental patch changes four connectivity SMARTS, not the scoring SMARTS. Tests are separate from the patch. The NCI first_5K data is bundled with RDKit. Baseline must reproduce a targeted canonical difference, fixed must pass targeted score and canonical parity. Corpus differences are reported separately; any remaining differences must be investigated rather than silently treated as passed. Timing covers scoring and prefiltering, not the entire canonicalization pipeline. This is exploratory research, not an upstream-ready fix.

Upstream: https://github.com/rdkit/rdkit
