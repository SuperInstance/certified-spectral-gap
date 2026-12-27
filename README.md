# certified-spectral-gap

**Thesis.** A spectral gap you cannot check is an opinion. This crate returns certificates: a Ritz pair (θ,v) with residual r=‖Av−θv‖, guaranteeing (symmetric residual theorem) an eigenvalue in [θ−r, θ+r] — re-verifiable by anyone with matvecs via `EigenCertificate::verify`, no trust in the solver. For graphs: enclosed λ₂ of the normalized Laplacian, Cheeger bounds h∈[λ₂/2, √(2λ₂)], and `certified_connected=false` when the enclosure contains 0 — "cannot certify" is a first-class answer.

## Theory
- Power iteration on (shift·I−A), Gershgorin shift, deflation of the known Laplacian null vector D^{1/2}1, deterministic start.
- Cheeger (normalized Laplacian): h²/2 ≤ λ₂ ≤ 2h, applied to the *enclosed* λ₂ interval, so bounds inherit the certificate.
- Gershgorin whole-spectrum enclosure included.

## Worked example (measured, ProArt + Thor identical)
```
Cycle C20: lambda2 enclosed in [0.04894348370484633, 0.04894348370484654], exact 1-cos(2pi/20)=0.048943; Cheeger h in [0.0245, 0.3129]; certified_connected=true. K8 lambda2=8/7 enclosed; disconnected graph not certified.
```
Tests: cycle C₂₀ λ₂=1−cos(2π/20) enclosed; K₈ λ₂=8/7 enclosed + certified connected; disconnected graph not certified.

## Limitations
Dense matrices, power iteration (slow when λ₂≈λ₃ — residual honestly reports the resulting width); no sparse/Lanczos yet; certificate proves an eigenvalue in the interval, and deflation+iteration identifies it as λ₂ — the identification step is documented, not hidden.

## Uniqueness
SCOUTING.md second lane (crates.io verified 2026-12-27): no external cheeger/graph-laplacian certificate crate; float eigensolvers give numbers, not certificates.

## Synergy
Certificates-and-honesty programme (SCOUTING #5 mixing certificates is the direct sequel: λ₂ enclosure → t_mix bound). Siblings in multivalued-logic README.

## Not this? Look next

- Need the spectrum of a *Cayley graph from permutation generators*, with exact closed forms? Use [spectral-cayley](https://github.com/SuperInstance/spectral-cayley). This crate certifies λ₂ of a general graph's normalized Laplacian with a residual enclosure; it knows no group structure.
- Need diffusion/heat flow or sheaf Laplacians (L=δᵀδ, stalks)? Use [coboundary-core](https://github.com/SuperInstance/coboundary-core); here the output is a certificate (`EigenCertificate::verify` by matvec), not a flow.
- Need large sparse eigensolving? Dense power iteration only; slow when λ₂≈λ₃ and the residual honestly widens. `certified_connected=false` means "cannot certify", not "disconnected" — do not invert it.

## Goes with

Recipe: adjacency `&[Vec<f64>]` → `spectral_gap_certificate(adj, iters)` → enclosed λ₂ → Cheeger bounds h∈[λ₂/2, √(2λ₂)] → mixing-time reasoning; hand the enclosure to [conservation-core](https://github.com/SuperInstance/conservation-core) diffusion to price how fast a conserved budget mixes. Anyone can re-verify with matvecs only — that is the handoff format.

## Help improve / expand

- Sparse/Lanczos path preserving the residual-certificate contract: done when C₂₀/K₈ enclosures still contain the exact λ₂ and `verify` needs no solver trust.
- Mixing-time certificate from the λ₂ enclosure (t_mix bound): state constants, test on cycle/complete graphs against known values.
- Report any graph where the enclosure excludes the true λ₂ — that falsifies the certificate claim.

MIT. Zero dependencies.
