# Working on b616

For library API or version questions, use the Context7 MCP tools when available. Resolve the library name, then query the matching documentation. For base R, consult the help shipped with the R version used for checking. Record the source and R version when an API choice affects numerical results.

Start with README.md and development/PLAN.md. Keep a method's interface, reference tests, examples, and rationale together in a review. Regenerate man/ and NAMESPACE from the roxygen2 comments when changing public functions.
