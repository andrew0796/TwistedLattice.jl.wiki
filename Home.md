Welcome to the TwistedLattice.jl wiki!

Here I will have documentation on how to use the code and maybe some background on how it all works

# Background
This code is for $SU(N)$ Yang-Mills lattice gauge theory calculations. The basic variables of a lattice are the $SU(N)$-valued links $U_\mu(n)$ defined as pointing from site $n$ to $n+\hat{\mu}$. Here we take the lattice to be a four torus, so that each coordinate is periodic, $x_\mu\equiv x_\mu+L_\mu$. We are using twisted boundary conditions in the following sense. First, we will change our notation to let $\tilde U_\mu (n)$ represent links, for a reason which will become clear in a moment. Going around a cycle of the torus, we expect that the fields should be physically the same, ie related by a gauge transformation. To that end, define transition functions $\Omega_\mu(n)$ such that
```math
\tilde{U}_\mu(n+L_\nu\hat{\nu})=\Omega_\nu(n)\tilde{U}_\mu(n)\Omega_\nu^{-1}(n+\hat{\mu})
```
In order for the transition functions to be consistent, we must have $\tilde U_\mu(n+L_\nu\hat{\nu}+L_\rho\hat{\rho})$ be the same whether we apply the transition function in the $\nu$ direction or the $\rho$ direction first. The most general way of enforcing this, in a theory with only adjoints, is via a relaxed co-cycle condition
```math
\Omega_\mu(n+L_\nu\hat{\nu})\Omega_\nu(n)=e^{2\pi i n_{\mu\nu}/N}\Omega_\nu(n+L_\mu\hat{\mu})\Omega_\mu(n),
```
where $n_{\mu\nu}\equiv -n_{\nu\mu}\bmod{N}$ is an antisymmetric matrix of twists. The links used in this package though **do not** use transition functions, and are instead related by a redefinition
```math
\tilde{U}_\mu(n)=\begin{cases} U_\mu(n) & n_\mu\neq L_\mu \\ U_\mu(n)\Omega_\mu^\dagger(n) & n_\mu=L_\mu\end{cases}
```
where $U_\mu(n)$ are **defined** to be periodic, and any Wilson loop containing the plaquette $(n_\mu,n_\nu)=(L_\mu,L_\nu)$ must be accompanied by a factor $e^{-2\pi in_{\mu\nu}/N}$. In practice, the code actually moves the location of the twist (which is perfectly fine and doesn't affect the physics) to be at $(n_\mu,n_\nu)=(1,1)$, which just makes for slightly neater code.

For more specifics on the implementation (as well as an interesting use of this package!) see appendix C of the paper [2504.06344](https://arxiv.org/abs/2504.06344). For more background on the lattice see eg [David Tong's notes](https://www.damtp.cam.ac.uk/user/tong/gaugetheory/4lattice.pdf) or lattice textbooks like [Gattringer and Lang](https://link.springer.com/book/10.1007/978-3-642-01850-3).

## Minimization Procedures
### Actions
The minimization procedure seeks to minimize an action, which is here either the Wilson action or an improved action given in [hep-lat/9309009](https://arxiv.org/abs/hep-lat/9309009), but the general principle is the same. The part of the action depending on a link $U_\mu(n)$ may be written as
```math
S = -\Re\operatorname{Tr}\left(U_\mu(n)M_\mu(n)\right)
```
where $M_\mu(n)$ is the "staple" for $U_\mu(n)$ and is defined in terms of the surrounding links and the twists in a way that depends on the specific action.