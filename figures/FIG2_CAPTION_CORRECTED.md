**Fig 2. Geometry-coupled feedforward–feedback control with explicit
observation contracts.** The cell-cycle program defines reference trajectories
and feedforward terms, while the biophysical plant evolves \(V\) and physical
\(\Delta pH\) through a shared protonic flux. The explicit
\(G_{sp}\rightarrow G_\infty\) pathway shows that the morphology state combines
reference feedforward with cascade correction. The five imposed axes
\(u_R,u_L,u_D,u_S,u_K\) represent respiratory-capacity loss, proton leak,
current administered exposure or proximal target engagement, selector bias,
and controller-gain scheduling. The symbol \(\sigma\) denotes only their common
diagonal, \(u_R=u_L=u_D=u_S=u_K=\sigma\), and is not an experimental dose.
\(W\) and \(\rho\) are latent states with model-defined scales that require
anchored state-space inference. The complete preregistered 3D morphology vector
is the confirmatory endpoint; \(G_{\mathrm{obs}}\) is an optional frozen scalar
proxy, and one scalar cannot identify the four geometry maps
\(a(G),v(G),c(G),\ell(G)\). The regularized controller ratio
\(\eta_P=\hat P/(P_{sp}+\varepsilon_V)\) is distinct from
\(h=P/(V+\varepsilon_V)\), a descriptive PMF-to-voltage magnitude ratio whose
unregularized limit is \(\Delta p/\Delta\psi=P/V\) and that is neither power nor
respiratory capacity.
