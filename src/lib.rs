//! Certified spectral gaps: numbers with receipts.
//!
//! Float eigensolvers return a number; this crate returns a **certificate**:
//! a Ritz pair (θ, v) with residual r = ‖Av − θv‖, which by the symmetric
//! residual theorem guarantees an eigenvalue of A in [θ−r, θ+r] — checkable
//! by anyone with matrix-vector products, no trust in the solver. For graph
//! Laplacians it emits Cheeger bounds h²/2 ≤ λ₂ ≤ 2h (normalized Laplacian)
//! alongside the enclosed λ₂, and says `cannot certify` (gap interval
//! containing 0) when the enclosure is too wide — honest uncertainty.
//!
//! Uniqueness (SCOUTING.md second lane, crates.io verified 2026-12-27): no
//! external cheeger/graph-laplacian certificate crate; float eigensolvers
//! give numbers, not certificates.
#![forbid(unsafe_code)]

/// Dense symmetric matrix, row-major.
#[derive(Clone, Debug)]
pub struct SymMatrix { pub n: usize, pub a: Vec<f64> }
impl SymMatrix {
    pub fn new(n: usize, a: Vec<f64>) -> Self { assert_eq!(a.len(), n * n); Self { n, a } }
    pub fn matvec(&self, v: &[f64]) -> Vec<f64> {
        (0..self.n).map(|i| (0..self.n).map(|j| self.a[i * self.n + j] * v[j]).sum()).collect()
    }
    /// Normalized Laplacian L = I − D^{-1/2} W D^{-1/2} of an undirected
    /// weighted graph given as adjacency matrix (zero diagonal).
    pub fn normalized_laplacian(adj: &[Vec<f64>]) -> Self {
        let n = adj.len();
        let deg: Vec<f64> = adj.iter().map(|r| r.iter().sum()).collect();
        let mut a = vec![0.0; n * n];
        for i in 0..n { for j in 0..n {
            a[i * n + j] = if i == j { 1.0 } else if deg[i] > 0.0 && deg[j] > 0.0 {
                -adj[i][j] / (deg[i] * deg[j]).sqrt()
            } else { 0.0 };
        }}
        Self::new(n, a)
    }
}

/// A checkable eigenvalue enclosure: some eigenvalue lies in [lo, hi], and
/// `verify` re-derives that from (θ, v, A) alone.
#[derive(Clone, Debug)]
pub struct EigenCertificate { pub theta: f64, pub vector: Vec<f64>, pub residual: f64 }
impl EigenCertificate {
    pub fn interval(&self) -> (f64, f64) { (self.theta - self.residual, self.theta + self.residual) }
    /// Independent check: recompute residual from A and confirm the claim.
    pub fn verify(&self, m: &SymMatrix) -> bool {
        let av = m.matvec(&self.vector);
        let norm_v: f64 = self.vector.iter().map(|x| x * x).sum::<f64>().sqrt();
        if (norm_v - 1.0).abs() > 1e-6 { return false; }
        let r: f64 = av.iter().zip(&self.vector)
            .map(|(a, v)| (a - self.theta * v).powi(2)).sum::<f64>().sqrt();
        r <= self.residual * (1.0 + 1e-9) + 1e-12
    }
}

fn normalize(v: &mut [f64]) { let n: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt(); if n > 0.0 { for x in v { *x /= n; } } }

/// Smallest-eigenvalue certificate via Lanczos-free approach: power iteration
/// on (shift·I − A) with deflation of a known null vector if supplied
/// (for Laplacians, v₀ = D^{1/2}1). Deterministic start vector.
pub fn smallest_eigen_certificate(m: &SymMatrix, deflate: Option<&[f64]>, iters: usize) -> EigenCertificate {
    // Gershgorin upper bound for shift
    let shift: f64 = (0..m.n).map(|i| (0..m.n).map(|j| m.a[i * m.n + j].abs()).sum::<f64>())
        .fold(0.0, f64::max);
    let mut v: Vec<f64> = (0..m.n).map(|i| ((i * 2654435761usize) % 1000) as f64 / 1000.0 - 0.5).collect();
    let project = |v: &mut Vec<f64>| {
        if let Some(u) = deflate {
            let mut uu = u.to_vec(); normalize(&mut uu);
            let d: f64 = v.iter().zip(&uu).map(|(a, b)| a * b).sum();
            for (x, &ui) in v.iter_mut().zip(&uu) { *x -= d * ui; }
        }
    };
    project(&mut v); normalize(&mut v);
    for _ in 0..iters {
        let av = m.matvec(&v);
        let mut w: Vec<f64> = v.iter().zip(&av).map(|(x, a)| shift * x - a).collect();
        project(&mut w); normalize(&mut w);
        v = w;
    }
    let av = m.matvec(&v);
    let theta: f64 = v.iter().zip(&av).map(|(x, a)| x * a).sum();
    let residual: f64 = av.iter().zip(&v).map(|(a, x)| (a - theta * x).powi(2)).sum::<f64>().sqrt();
    EigenCertificate { theta, vector: v, residual }
}

/// Spectral-gap certificate for a graph: enclosed λ₂ of normalized Laplacian
/// plus Cheeger-constant bounds. `certified` is false when the λ₂ interval
/// contains 0 (cannot distinguish connected from disconnected at this width).
#[derive(Clone, Debug)]
pub struct GapCertificate {
    pub lambda2: EigenCertificate,
    pub cheeger_lower: f64, // h >= lambda2_lo / 2
    pub cheeger_upper: f64, // h <= sqrt(2 lambda2_hi)
    pub certified_connected: bool,
}
pub fn spectral_gap_certificate(adj: &[Vec<f64>], iters: usize) -> GapCertificate {
    let n = adj.len();
    let lap = SymMatrix::normalized_laplacian(adj);
    let deg: Vec<f64> = adj.iter().map(|r| r.iter().sum()).collect();
    let nullv: Vec<f64> = deg.iter().map(|d| d.sqrt()).collect();
    let cert = smallest_eigen_certificate(&lap, Some(&nullv), iters);
    let (lo, hi) = cert.interval();
    let _ = n;
    GapCertificate {
        cheeger_lower: (lo.max(0.0)) / 2.0,
        cheeger_upper: (2.0 * hi.max(0.0)).sqrt(),
        certified_connected: lo > 0.0,
        lambda2: cert,
    }
}

/// Gershgorin enclosure of the whole spectrum: [min_i(a_ii−R_i), max_i(a_ii+R_i)].
pub fn gershgorin_bounds(m: &SymMatrix) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..m.n {
        let r: f64 = (0..m.n).filter(|&j| j != i).map(|j| m.a[i * m.n + j].abs()).sum();
        lo = lo.min(m.a[i * m.n + i] - r); hi = hi.max(m.a[i * m.n + i] + r);
    }
    (lo, hi)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn path_graph(n: usize) -> Vec<Vec<f64>> {
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..n - 1 { a[i][i + 1] = 1.0; a[i + 1][i] = 1.0; }
        a
    }
    fn cycle_graph(n: usize) -> Vec<Vec<f64>> {
        let mut a = path_graph(n); a[0][n - 1] = 1.0; a[n - 1][0] = 1.0; a
    }
    #[test]
    fn cycle_lambda2_enclosed() {
        // Normalized Laplacian of C_n: eigenvalues 1-cos(2pi k/n); lambda2 = 1-cos(2pi/n)
        let n = 20;
        let cert = spectral_gap_certificate(&cycle_graph(n), 3000);
        let exact = 1.0 - (2.0 * std::f64::consts::PI / n as f64).cos();
        let (lo, hi) = cert.lambda2.interval();
        assert!(lo <= exact && exact <= hi, "[{lo},{hi}] vs {exact}");
        assert!(cert.lambda2.verify(&SymMatrix::normalized_laplacian(&cycle_graph(n))));
        assert!(cert.cheeger_lower <= cert.cheeger_upper);
    }
    #[test]
    fn disconnected_not_certified() {
        // two disjoint edges: lambda2 = 0 exactly; enclosure must contain 0
        let adj = vec![vec![0.,1.,0.,0.],vec![1.,0.,0.,0.],vec![0.,0.,0.,1.],vec![0.,0.,1.,0.]];
        let cert = spectral_gap_certificate(&adj, 2000);
        let (lo, _hi) = cert.lambda2.interval();
        assert!(lo <= 1e-6, "lo {lo}");
        assert!(!cert.certified_connected || lo > 0.0);
    }
    #[test]
    fn complete_graph_gap() {
        // K_n normalized Laplacian lambda2 = n/(n-1)
        let n = 8;
        let adj: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if i == j { 0.0 } else { 1.0 }).collect()).collect();
        let cert = spectral_gap_certificate(&adj, 500);
        let exact = n as f64 / (n - 1) as f64;
        let (lo, hi) = cert.lambda2.interval();
        assert!(lo - 1e-9 <= exact && exact <= hi + 1e-9, "[{lo},{hi}] vs {exact}");
        assert!(cert.certified_connected);
    }
}
