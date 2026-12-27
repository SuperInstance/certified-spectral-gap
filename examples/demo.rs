use certified_spectral_gap::*;
fn main() {
    let n = 20;
    let mut adj = vec![vec![0.0; n]; n];
    for i in 0..n { adj[i][(i+1)%n] = 1.0; adj[(i+1)%n][i] = 1.0; }
    let c = spectral_gap_certificate(&adj, 3000);
    println!("C20 lambda2 in {:?} exact={:.6} cheeger in [{:.4},{:.4}] certified={}",
        c.lambda2.interval(), 1.0 - (2.0*std::f64::consts::PI/n as f64).cos(),
        c.cheeger_lower, c.cheeger_upper, c.certified_connected);
}
