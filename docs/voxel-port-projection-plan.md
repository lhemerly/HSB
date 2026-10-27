# Projected port-resolution diagnostic plan

Before changing the pressure boundary formulation, quantify the directional
surface geometry and mapped node sampling separately. For every declared port,
sum each source triangle's unsigned area and the absolute components of its
oriented area vector; the latter are unsigned projected areas on the three
coordinate planes. Separately count admitted ghost-to-interior axis links by
axis and multiply each count by grid spacing squared. The ratio of this sample
proxy to source projected area is descriptive only: the pressure algorithm
has no established port quadrature, a nonplanar or self-overlapping projection
can count area more than once, and area agreement cannot establish CFD accuracy.
A zero projected component produces no ratio. Do not change mapper admission,
minimum coverage, or eligibility for anatomical pressure simulation.

Implement a bounded reusable diagnostic with explicit supplied SI face area
vectors and labels, accepted pressure nodes, dimensions and spacing. Reject
invalid or nonfinite vectors, duplicates, unknown port IDs, non-axis or wrapped
nodes, invalid dimensions and resource excess; preserve cancellation. Test an
axis-aligned surface, an oblique surface with known projected components,
zero components, multiple ports, duplicate and invalid inputs, and scale
behavior. Independently compare source metrics with vectorized triangle cross
products from the archived NPZ and exact face-ID/label identity against the
previous 192³ run and mapping audit. Report per-port sample counts, projected
areas, proxies and dimensionless area/spacing²; do not turn diagnostic ratios
into an acceptance threshold after seeing the source data.

For this development study use the already assumed 0.01 metre per source unit,
which remains unverified, and preserve its square for areas. Require all source,
face-label, input mapping, executable and script hashes; the earlier link
intersection check remains sampled. No additional simulation of the source case
is authorized by these checks. Bound each process to 180 s, 2 GiB RSS, 6 GiB
address space, 100 MiB/file, and total campaign output to 1 GiB.
