# LumpedMatReaction

!syntax description /Kernels/LumpedMatReaction

## Overview

This kernel is the mass lumped version of the MOOSE [MatReaction.md].
It adds a linear reaction term $-L\,v$ to the equation of the kernel variable $u$.
$L$ is the material property given by [!param](/Kernels/LumpedMatReaction/reaction_rate).
The variable $v$ is the kernel variable $u$, or the variable given by [!param](/Kernels/LumpedMatReaction/v).

The consistent [MatReaction.md] gives the residual

\begin{equation}
R_i = -L \sum_j \left(\psi_i, \psi_j\right) v_j .
\end{equation}

This kernel gives the lumped residual at node $i$

\begin{equation}
R_i = -L \, \left(\psi_i, 1\right) v_i ,
\end{equation}

where $\psi_i$ is the test function of node $i$ and $v_i$ is the nodal value of $v$.
The Jacobian is lumped in the same way, so it is diagonal.

## Use with mass lumping

Use this kernel when the time derivative terms of the same equation are lumped.
These are [MassLumpedTimeDerivative.md] and [ScaledCoupledTimeDerivative.md] with [!param](/Kernels/ScaledCoupledTimeDerivative/lumping) set to `true`.
A reaction term that uses the consistent mass matrix in the same equation gives a different mass treatment for each term.
In the [ver-1jb.md] case, this mismatch gives a non-uniform profile, with a dip of about 10% at the boundary nodes and an overshoot at the next nodes.
The reaction terms of this case are the decay of the mobile species and the decay already contained in the time derivative of the trapped species.
Lumping both terms gives the same flat profile as the consistent formulation.

## Limitations

- The variable and the coupled variable $v$ must be first-order Lagrange variables.
  The kernel stops with an error for other variables.
- The reaction rate must be a non-AD material property that does not depend on variables.
  The Jacobian has no derivative of $L$, and the kernel does not check this.
  A rate that depends on variables gives a wrong Jacobian, and Newton converges slowly.
- The coupled variable $v$ must be defined on all blocks of the kernel.

!syntax parameters /Kernels/LumpedMatReaction

!syntax inputs /Kernels/LumpedMatReaction

!syntax children /Kernels/LumpedMatReaction
