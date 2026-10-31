# Conservative face-flow velocity reconstruction

Build the lowest-order Raviart–Thomas (RT0) velocity on each tetrahedron from
one owner-outward volume flow per unique face. For cell volume V, outward face
flows q_i and opposing vertices p_i, use u(x) = sum_i q_i (x-p_i)/(3V).
Accept only finite, caller-supplied or already-projected face flows whose local
imbalance satisfies explicit absolute and relative limits. Keep the exact mesh
and topology association, preserve one value per shared face, provide bounded
cell/barycentric sampling and report the actual divergence and tolerance.
Reject wrong lengths, overflow, invalid barycentric samples, cancellation and
unbalanced cells. Do not change the projection or its data.

Test constant and nonzero-divergence affine RT0 fields, both cell windings,
interior normal-continuity from both cells, boundary flow integrals, projected
nontrivial fields, rejection and disconnected components. An independent dense
interpolation audit should reconstruct each cell from its four face constraints
and compare velocities at multiple points rather than reuse the basis formula.
This is a kinematic reconstruction: an exactly divergence-free RT0 field is
piecewise constant, with discontinuous tangential velocity. It does not solve
momentum, supply pressure or wall shear, enforce no-slip, provide moving-wall
FSI or establish anatomical or clinical accuracy.

For the independent two-point-per-cell dense reconstruction, fix maximum
velocity difference at 1e-10 m/s, face-flow difference at 1e-14 m³/s,
normal/area reconstruction difference at 1e-11 (SI values) and divergence
difference at 1e-7 s⁻¹. Require finite values, all input cell balances within
the recorded tolerance and nontrivial projection. Retain inputs, source hashes,
process results and the separate audit; limit each process to 120 s, 2 GiB RSS
and 256 MiB output, with 2 GiB free disk headroom.
