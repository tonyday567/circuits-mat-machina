# circuits-mat-machina

Machine observation for `circuits-mat`: inward study of contraction,
indexing, and dense linear-algebra cost. Stays disconnected from the core
library so measurement dependencies do not burden the published build.

## run

```bash
cabal run circuits-mat-machina
```

## deps

- `circuits-meter` — measurement primitives
- `circuits`, `circuits-mat`, `circuits-diff` — substrate and mat layer
- `numhask-array`, `numhask` — array baseline and numeric vocabulary
