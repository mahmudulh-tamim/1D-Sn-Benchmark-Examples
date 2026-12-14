# Discrete ordinates in a slab

Consider a slab of width 1 cm with a uniform isotropic source. At its left face a particle with positive direction cosine enters the slab, while one with negative direction cosine leaves it. At the right face the roles are reversed. A vacuum boundary therefore prescribes only half of the angular data.

## Reproducing the two calculations

From the repository root, using a C++17 compiler, run

```sh
cd examples/no_scattering
c++ -std=c++17 -O2 make_input.cpp -o make_input
./make_input
c++ -std=c++17 -O2 solution.cpp ../../solver/transport.cpp -o solution
./solution
```

Repeat in `examples/with_scattering`. The generators specify 20 equal cells, a total cross section of 1 per cm and a source of 3. The two scattering cross sections are zero and $\log 2$ per cm. Both external faces have zero incident flux. The original two practice programs are in `legacy/practice_problem`.

`mesh.txt` contains one positive width per cell, ordered from left to right. `input.txt` contains five values in order, namely $\Sigma_t,\Sigma_s,Q,\psi_L,\psi_R$. The last two are prescribed angular fluxes entering through the two boundaries. `solution.cpp` reads these files and writes the cell means of the scalar flux to `Output_scalar_flux.txt`. Use `./solution --trace` for the incident and outgoing values of each cell and direction.

## Balance equation

Let $x\in(0,X)$ and $\mu\in[-1,1]$ be the cosine of the angle between a particle trajectory and the positive $x$ axis. Assume steady transport, one energy group, azimuthal symmetry and isotropic scattering. With the azimuthal integral included in $\psi$, the governing equations are

$$
\mu\partial_x\psi+\Sigma_t\psi=q,\qquad
q=\tfrac12(Q+\Sigma_s\phi),\qquad
\phi=\int_{-1}^1\psi\,d\mu .
$$

The factor $1/2$ distributes the isotropic source over an interval of length 2. The sixteen Gauss–Legendre weights sum to 2. The positive half of the table is stored once in `solver/transport.cpp`.

Integrating over cell $i$ along a fixed direction gives

$$
|\mu|(\psi_{\rm out}-\psi_{\rm in})
+\Sigma_t\Delta x_i\bar\psi_i=q_i\Delta x_i .
$$

The diamond-difference approximation sets $\bar\psi_i=(\psi_{\rm in}+\psi_{\rm out})/2$. Substituting $\psi_{\rm out}=2\bar\psi_i-\psi_{\rm in}$ yields

$$
\bar\psi_i=\frac{q_i+2|\mu|\psi_{\rm in}/\Delta x_i}
{\Sigma_t+2|\mu|/\Delta x_i}.
$$

For $\Delta x_i=0.5$, $|\mu|=0.5$, $\Sigma_t=1$, $q_i=1.5$ and zero inflow, the mean is 0.5 and the outgoing value is 1. The streaming and collision terms are 0.5 and 0.25, giving the prescribed integrated source of 0.75. When $\Sigma_t\Delta x_i>2|\mu|$, a purely absorbing cell can produce a negative outgoing value. Mesh refinement is a useful diagnostic.

## Source iteration

At step $n+1$ the scattering source uses only $\phi^{(n)}$. Every direction is swept from its incoming face. Angular integration then gives the next scalar flux. With zero scattering one sweep suffices. Otherwise the stopping test is

$$
\max_i|\phi_i^{(n+1)}-\phi_i^{(n)}|
\leq \epsilon_a+\epsilon_r\max_i|\phi_i^{(n+1)}|.
$$

`Options` specifies both tolerances and a maximum iteration count. The solver reports net leakage and the defect $\sum_i\Delta x_i[Q-(\Sigma_t-\Sigma_s)\phi_i]-J_{\rm net}$. A failed iteration returns `converged=false`.

## Independent checks

From the root, run

```sh
c++ -std=c++17 -Wall -Wextra -pedantic tests/check.cpp solver/transport.cpp -o tests/check
./tests/check
```

For incoming angular flux 3 at both boundaries, $Q=3$, $\Sigma_t=1$ and $\Sigma_s=0.5$, the exact constant solution is $\psi=3$ and $\phi=6$. The test also compares the first scattering iteration with the zero-scattering solution, checks symmetry and rejects a zero-width cell.

The default examples required 1 and 28 sweeps, respectively. The first cell means were 1.385578599 and 2.354972041. These values provide regression checks for the supplied discretization.
