# Scalar Elliptic PDE Solver

## Table of Contents

1. [The `mesh.solve` method](#1-the-meshsolve-method)
2. [Basic example: the Poisson equation](#2-basic-example-the-poisson-equation)

## 1. The `mesh.solve` method

The `mesh.solve` method provides a convenient way to solve scalar elliptic PDEs of the form

$$-\operatorname{div}\left(a\nabla u\right)+\mathbf{b}\cdot\nabla u+cu=f\qquad \text{in } \Omega,$$

$$-\operatorname{div}$$


with various boundary conditions.

The syntax is

```matlab
u = mesh.solve(a, b, c, f, bc_list);
```

The inputs `a`, `b`, `c`, and `f` are interpreted as P0 fields over the domain.

### Boundary conditions

Boundary conditions are specified using cell arrays.

#### Dirichlet boundary condition

```matlab
bc = {I, 'dir', g};
```

This condition prescribes

$$
u=g.
$$

#### Neumann boundary condition

```matlab
bc = {I, 'neu', g};
```

#### Robin boundary condition

```matlab
bc = {I, 'rob', g, h};
```

Here, `I` contains the indices of the boundary edges on which the condition is applied.

Boundary data such as `g` and `h` can be provided as:

- expressions involving `x` and `y`;
- function handles with two input variables;
- P0 functions;
- P1 functions;
- P0 boundary functions.

## 2. Basic example: the Poisson equation

Consider the Poisson problem on the unit square

$$
\Omega=(0,1)^2:
$$

$$
\begin{cases}
-\Delta u=f & \text{in } \Omega,\\
u=0 & \text{on } \partial\Omega.
\end{cases}
$$

First, create the domain and its mesh:

```matlab
domain = Domain('square');
mesh = Mesh(domain, 0.05);
```

The following information is displayed during mesh construction:

```text
building mesh
building mesh properties
done
```

We choose

$$
a=1,\qquad
\mathbf{b}=0,\qquad
c=0,\qquad
f=1.
$$

We then impose a homogeneous Dirichlet boundary condition on all four sides of the square:

```matlab
bc = {1:4, 'dir', 0};
u = mesh.solve(1, 0, 0, 1, bc);
```

The resulting solution `u` is a P1 function. See `doc_functions.mlx` for more information about finite-element functions.

The solution can be displayed as a surface:

```matlab
mesh.surf(u);
```

![Solution of the Poisson equation](doc_scalar_elliptic_PDEs_media/figure_0.png)

### Nonhomogeneous Dirichlet condition

Now consider the Poisson problem with a nonhomogeneous Dirichlet boundary condition:

$$
\begin{cases}
-\Delta u=0 & \text{in } \Omega,\\
u=g & \text{on } \partial\Omega.
\end{cases}
$$

We set

$$
g(x,y)=\sin(2\pi x).
$$

The problem is solved with:

```matlab
bc = {1:4, 'dir', 'sin(2*pi*x)'};
u = mesh.solve(1, 0, 0, 0, bc);
mesh.image(u);
```

![Solution with a nonhomogeneous Dirichlet condition](doc_scalar_elliptic_PDEs_media/figure_1.png)