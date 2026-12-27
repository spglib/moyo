# Enumerating Klassengleiche subgroups

This page explains the problem that [`affine_quotient.rs`](../moyo/src/subgroup/affine_quotient.rs) solves and how the code solves it.
It assumes that you know space groups, their translation subgroups, and cosets.

In short: for each rotation of a space group, pick one translation so that the picked operations still form a group on a coarser lattice.
The code finds every way to do so.

## The problem

Let $G$ be a space group with point group $P$ and translation subgroup $T$, and let $L$ be a sublattice of $T$.
We want every subgroup $H$ of $G$ that keeps all rotations in $P$ but only the translations in $L$.
Such an $H$ is a Klassengleiche subgroup of $G$, and its index is $[T:L]$.

The input gives $G$ as one operation $(W_i, w_i)$ for each rotation $W_i$ in $P$.
For each $W_i$, $H$ contains the operations $(W_i, w_i + n_i)$ with one $n_i \in T$ that is unique modulo $L$.
So $H$ is a choice of one of the $[T:L]$ values of $n_i$ for each rotation.
Most choices are not groups: the product of two chosen operations must again be a chosen one, up to a translation in $L$.

### Example: a screw axis

Take $P2_1$ with the screw axis along $b$.
Its twofold operations translate by $\frac{1}{2}b, \frac{3}{2}b, \frac{5}{2}b, \dots$, and applying one of them twice translates by $b, 3b, 5b, \dots$.
This square is a pure translation, so it must lie in $L$.

- If $L$ doubles $b$, no odd multiple of $b$ lies in $L$. There is no subgroup.
- If $L$ triples $b$, of the three choices $\frac{1}{2}b$, $\frac{3}{2}b$, and $\frac{5}{2}b$ only $\frac{3}{2}b$ works, because its square is $3b$. There is one subgroup, which is $P2_1$ again with $b' = 3b$.

## Making the problem finite

$G$ and $H$ are infinite, but the choice above only matters modulo $L$.
When every rotation in $P$ maps $L$ to itself, the quotient $G/L$ is a finite group with $\lvert P \rvert [T:L]$ elements.
When some rotation does not, no $H$ exists and `AffineQuotient::new` returns an error.

The subgroup $H$ corresponds to the subgroup $K = H/L$ of $G/L$, and the two conditions on $H$ become conditions on $K$:

- $H$ has only the translations in $L$: $K \cap T/L = \lbrace 1 \rbrace$.
- $H$ keeps all rotations in $P$: $K \cdot T/L = G/L$, that is, every element of $G/L$ is a product of an element of $K$ and an element of $T/L$.

**Definition.** Let $N$ be a normal subgroup of a group $Q$.
A subgroup $K$ of $Q$ is a _complement_ to $N$ in $Q$ if $K \cap N = \lbrace 1 \rbrace$ and $K N = Q$.
Equivalently, $K$ contains exactly one element of each coset of $N$.

Here $Q = G/L$ and $N = T/L$.
Two elements of $G/L$ are in the same coset of $T/L$ exactly when they have the same rotation, so a complement is a subgroup with exactly one element for each rotation.
The problem is now to find all complements to $T/L$ in the finite group $G/L$.

## What the code does

1. `AffineQuotient::new` lists the elements $(W_i, w_i + n)$ of $G/L$ for all rotations and all $n$ in $T/L$. It writes them in the basis of $L$, where two operations are the same element if their translations differ by integers. It then builds the multiplication table. After this step an element is just an index, and the search uses no floating-point numbers.
1. `enumerate_complements` finds the complements, as described in the next section.
1. `enumerate_klassengleiche_subgroups` groups the complements into conjugacy classes under $G$, and `make_subgroup` turns the indices back into operations.

| Symbol                              | In `AffineQuotient`                                                  |
| ----------------------------------- | -------------------------------------------------------------------- |
| $G/L$                               | `group`                                                              |
| Rotation $W_i$ of an element        | `point_indices[element]`, which is $i$                               |
| Operation of an element             | `operations` (basis of $L$) and `parent_operations` (basis of $T$)   |
| Basis of $L$                        | columns of `transformation`                                          |
| $[T:L]$                             | `sublattice_index`                                                   |
| $\lvert P \rvert$                   | `point_order`                                                        |

## Searching for complements

There are $[T:L]^{\lvert P \rvert - 1}$ choices, which is $8^{47}$ for $Fm\bar{3}m$ at index 8, so trying them all is hopeless.
Listing all subgroups of $G/L$ and keeping the complements is also slow, because most subgroups are not complements.

`enumerate_complements` instead goes through the rotations one by one.
It keeps a set of partial complements, which are subgroups of $G/L$ with at most one element for each rotation, starting from the trivial subgroup.
For each rotation $W_i$ and each partial complement:

- If the partial complement already has an element for $W_i$, keep it as it is.
- Otherwise, try each of the $[T:L]$ elements for $W_i$ and generate the subgroup that contains it. Discard the result if it has two elements for the same rotation, because adding more elements cannot repair that.

After the last rotation, every partial complement has one element for each rotation, so it is a complement.
No complement $K$ is missed: at every step the element of $K$ for $W_i$ is among those tried, and what it generates stays inside $K$, so it never has two elements for one rotation.

### Example: a fourfold axis

Take $P4$ and let $L$ double both $a$ and $b$, so that $[T:L] = 4$.
With three rotations $R$, $R^2$, and $R^3$ besides the identity, there are $4^3 = 64$ choices.
However, the element for $R$ generates the elements for $R^2$ and $R^3$, so only its four possible values matter.
Each of them gives a complement.

The four complements form two conjugacy classes of two.
In one class the fourfold axis passes through a lattice point of $T$, and in the other through the center of its square cell.
