# ScaledCoupledTimeDerivative

!syntax description /Kernels/ScaledCoupledTimeDerivative

## Overview

This class inherits from [CoupledTimeDerivative.md] and simply scales the
residual and Jacobian by the user provided `factor`. It is also used for the
dimensionless trapping formulation, where `factor` is set to a concentration
reference ratio. The default value for `factor` is 1.

## Mass lumping id=mass-lumping

By default, this kernel uses the consistent mass matrix.
The residual of the primary variable $u$ at node $i$ is then

\begin{equation}
R_i = f \, \left(\psi_i, \frac{\partial v_h}{\partial t}\right) = f \sum_j \left(\psi_i, \psi_j\right) \left.\frac{\partial v}{\partial t}\right|_j ,
\end{equation}

where $f$ is [!param](/Kernels/ScaledCoupledTimeDerivative/factor), $\psi_i$ is the test function of node $i$, $v_h$ is the finite element approximation of the coupled variable $v$, and $\left.\partial v/\partial t\right|_j$ is the time derivative of the nodal value of $v$ at node $j$.
Each node is then coupled to its neighbors through $\left(\psi_i, \psi_j\right)$.

Set [!param](/Kernels/ScaledCoupledTimeDerivative/lumping) to `true` to lump the mass matrix.
The residual at node $i$ is then

\begin{equation}
R_i = f \, \left(\psi_i, 1\right) \left.\frac{\partial v}{\partial t}\right|_i .
\end{equation}

Each node depends only on its own time derivative.
The Jacobian is lumped in the same way, so the block that couples $u$ to $v$ is diagonal.
Both mass matrices conserve the total inventory, because the sum of the test functions $\psi_i$ is 1 everywhere.
The lumped mass matrix is diagonal, and its diagonal entries are positive.
For a sharp front, it can keep the mobile concentration non-negative (as in [ver-1d.md]), where the consistent mass matrix can give negative values.
This is the reason to lump.
However, it is important to note that lumping also moves the error to the point values: the value at a boundary node can be less accurate.

For a consistent lumped formulation, lump the time derivative of the primary variable too.
Use [MassLumpedTimeDerivative.md] for this.
Setting `lumping = true` in the MOOSE [TimeDerivative.md] only lumps the Jacobian.
It does not change the residual, so it does not change the converged solution.

Lumping requires first-order Lagrange variables for the primary variable and for $v$.
The kernel errors for other variables.

!alert note
The trapped species of the [TrappingNodalKernel.md] is a nodal variable.
Its own time derivative, [TimeDerivativeNodalKernel.md], is lumped by definition.
Lumping the coupled time derivative in the mobile species equation makes the mobile and trapped species use the same mass matrix.

!syntax parameters /Kernels/ScaledCoupledTimeDerivative

!syntax inputs /Kernels/ScaledCoupledTimeDerivative

!syntax children /Kernels/ScaledCoupledTimeDerivative
