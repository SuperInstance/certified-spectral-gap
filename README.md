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

MIT. Zero dependencies.
