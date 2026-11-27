# RD-12 upstream-style candidate

Base: rdkit/rdkit at 0618b7055a6a42522b84d1acb1fd9f19f20b2ada.

- `01-fix.patch`: change only five conservative connectivity patterns and their explanatory contract in the implementation/header. No change to actual scoring SMARTS, weights, enumeration, interfaces or dependencies.
- `02-regression.patch`: append one bounded Catch2 test to the existing tautomer test file. Six valid inputs, checks optimized/full score agreement and default/in-place canonicalization against explicit full scoring. No new test target, fixtures, dependencies or research identifiers in production code.

Apply the two patches in that order. The CI review uses the exact regression patch on unmodified upstream first (must fail by assertion), then applies the fix patch and checks the existing tests and corpus parity. Research scripts and benchmark data stay in this repository and are not part of the candidate upstream diff. This is a review candidate, not an upstream PR or a staging fork.

Known scope: release native A/B passed on 4,991 parsed NCI molecules and 28,299 forms. Master candidate validation is separate. Canonical outputs can change for affected inputs; release scheduling is for maintainers. Full CI, cross-platform coverage, and repeated end-to-end resource benchmarking remain separate gates.
