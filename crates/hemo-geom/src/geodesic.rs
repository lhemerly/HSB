//! Bounded distances along admitted tetrahedral edges, in metres.
//! These are graph distances and geometric descriptors, not continuum geodesics,
//! centerlines, wall normals, or a flow solution. No field or boundary trace enters.
use crate::volume::TetrahedralMesh;
use hemo_core::{Error, Result};
use nalgebra::{Matrix3, Vector3};
use zeroize::Zeroize;

const NONE: u32 = u32::MAX;

#[derive(Debug, Clone, Copy)]
pub struct GraphLimits {
    pub maximum_vertices: usize,
    pub maximum_edge_candidates: usize,
    pub maximum_directed_edges: usize,
}
impl Default for GraphLimits {
    fn default() -> Self {
        Self {
            maximum_vertices: 250_000,
            maximum_edge_candidates: 9_000_000,
            maximum_directed_edges: 6_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct QueryLimits {
    pub maximum_sources: usize,
    pub maximum_edge_visits: usize,
}
impl Default for QueryLimits {
    fn default() -> Self {
        Self {
            maximum_sources: 250_000,
            maximum_edge_visits: 6_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct QuotientLimits {
    pub maximum_edge_candidates: usize,
    pub maximum_directed_edges: usize,
}
impl Default for QuotientLimits {
    fn default() -> Self {
        Self {
            maximum_edge_candidates: 3_000_000,
            maximum_directed_edges: 1_000_000,
        }
    }
}

/// Immutable CSR graph; each undirected tetrahedral edge occurs twice.
/// Neighbours in each row are strictly ordered by unchanged volume vertex ID.
#[derive(Debug)]
pub struct VolumeEdgeGraph {
    positions: Vec<[f64; 3]>,
    offsets: Vec<usize>,
    neighbours: Vec<u32>,
    lengths: Vec<f64>,
}

/// A query remains bound by its borrow to the graph that produced it.
#[derive(Debug)]
pub struct GeodesicPaths<'a> {
    graph: &'a VolumeEdgeGraph,
    seeds: Vec<u32>,
    distances: Vec<f64>,
    sources: Vec<u32>,
    predecessors: Vec<u32>,
    reached: usize,
    edge_visits: usize,
    maximum_queue: usize,
}

fn check(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

impl VolumeEdgeGraph {
    pub fn new(
        mesh: &TetrahedralMesh,
        limits: GraphLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check(&cancelled)?;
        if limits.maximum_vertices == 0
            || limits.maximum_edge_candidates == 0
            || limits.maximum_directed_edges == 0
        {
            return Err(Error::InvalidInput("volume edge graph limits"));
        }
        let n = mesh.vertices_m().len();
        let candidates = mesh
            .cells()
            .len()
            .checked_mul(6)
            .ok_or(Error::ResourceLimit("volume edge candidates"))?;
        if n > limits.maximum_vertices
            || n >= NONE as usize
            || candidates > limits.maximum_edge_candidates
        {
            return Err(Error::ResourceLimit("volume edge graph size"));
        }
        let mut pairs = Vec::with_capacity(candidates);
        for (index, cell) in mesh.cells().iter().enumerate() {
            if index % 4096 == 0 {
                check(&cancelled)?;
            }
            for i in 0..4 {
                for j in i + 1..4 {
                    pairs.push([cell[i].min(cell[j]), cell[i].max(cell[j])]);
                }
            }
        }
        // Cancellation is checked around this bounded, indivisible sort.
        pairs.sort_unstable();
        pairs.dedup();
        check(&cancelled)?;
        let directed = pairs
            .len()
            .checked_mul(2)
            .filter(|&count| count <= limits.maximum_directed_edges)
            .ok_or(Error::ResourceLimit("volume directed edges"))?;
        let positions = mesh.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
        let mut graph = Self {
            positions,
            offsets: vec![0; n + 1],
            neighbours: vec![0; directed],
            lengths: vec![0.; directed],
        };
        for &[a, b] in &pairs {
            graph.offsets[a as usize + 1] += 1;
            graph.offsets[b as usize + 1] += 1;
        }
        for i in 0..n {
            graph.offsets[i + 1] += graph.offsets[i];
        }
        let mut cursor = graph.offsets[..n].to_vec();
        for (index, &[a, b]) in pairs.iter().enumerate() {
            if index % 4096 == 0 {
                check(&cancelled)?;
            }
            let length = (mesh.vertices_m()[a as usize] - mesh.vertices_m()[b as usize]).norm();
            if !length.is_finite() || length <= 0. {
                return Err(Error::Numerical("volume edge length"));
            }
            for (from, to) in [(a, b), (b, a)] {
                let slot = cursor[from as usize];
                graph.neighbours[slot] = to;
                graph.lengths[slot] = length;
                cursor[from as usize] += 1;
            }
        }
        pairs.zeroize();
        cursor.zeroize();
        check(&cancelled)?;
        Ok(graph)
    }

    pub fn vertex_count(&self) -> usize {
        self.positions.len()
    }
    pub fn positions_m(&self) -> &[[f64; 3]] {
        &self.positions
    }
    pub fn row_offsets(&self) -> &[usize] {
        &self.offsets
    }
    pub fn neighbour_vertices(&self) -> &[u32] {
        &self.neighbours
    }
    pub fn edge_lengths_m(&self) -> &[f64] {
        &self.lengths
    }

    /// Multi-source Dijkstra. Equal floating-point distances choose the lowest
    /// source vertex ID, independently of input seed ordering. Unreached nodes
    /// retain infinity/NONE internally and are exposed through optional accessors.
    /// The indexed queue contains at most one entry per volume vertex.
    pub fn shortest_paths(
        &self,
        seeds: &[u32],
        limits: QueryLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<GeodesicPaths<'_>> {
        check(&cancelled)?;
        if limits.maximum_sources == 0 || limits.maximum_edge_visits == 0 {
            return Err(Error::InvalidInput("geodesic query limits"));
        }
        if seeds.len() > limits.maximum_sources || seeds.len() > self.vertex_count() {
            return Err(Error::ResourceLimit("geodesic source count"));
        }
        if seeds.is_empty() || seeds.iter().any(|&i| i as usize >= self.vertex_count()) {
            return Err(Error::InvalidInput("geodesic source vertices"));
        }
        let mut seeds = seeds.to_vec();
        seeds.sort_unstable();
        if seeds.windows(2).any(|pair| pair[0] == pair[1]) {
            return Err(Error::InvalidInput("duplicate geodesic source"));
        }
        let n = self.vertex_count();
        let mut paths = GeodesicPaths {
            graph: self,
            seeds,
            distances: vec![f64::INFINITY; n],
            sources: vec![NONE; n],
            predecessors: vec![NONE; n],
            reached: 0,
            edge_visits: 0,
            maximum_queue: 0,
        };
        let mut queue = IndexedQueue::new(n);
        let mut settled = vec![false; n];
        for &seed in &paths.seeds {
            paths.distances[seed as usize] = 0.;
            paths.sources[seed as usize] = seed;
            queue.decrease(seed, &paths.distances, &paths.sources);
        }
        while !queue.heap.is_empty() {
            if paths.reached.is_multiple_of(1024) {
                check(&cancelled)?;
            }
            paths.maximum_queue = paths.maximum_queue.max(queue.heap.len());
            let node = queue.pop(&paths.distances, &paths.sources) as usize;
            settled[node] = true;
            paths.reached += 1;
            for edge in self.offsets[node]..self.offsets[node + 1] {
                if paths.edge_visits == limits.maximum_edge_visits {
                    return Err(Error::ResourceLimit("geodesic edge visits"));
                }
                paths.edge_visits += 1;
                if paths.edge_visits.is_multiple_of(4096) {
                    check(&cancelled)?;
                }
                let to = self.neighbours[edge] as usize;
                if settled[to] {
                    continue;
                }
                let candidate = paths.distances[node] + self.lengths[edge];
                if !candidate.is_finite() || candidate <= paths.distances[node] {
                    return Err(Error::Numerical("geodesic distance resolution"));
                }
                if candidate < paths.distances[to]
                    || (candidate == paths.distances[to] && paths.sources[node] < paths.sources[to])
                {
                    paths.distances[to] = candidate;
                    paths.sources[to] = paths.sources[node];
                    paths.predecessors[to] = node as u32;
                    queue.decrease(to as u32, &paths.distances, &paths.sources);
                }
            }
        }
        check(&cancelled)?;
        Ok(paths)
    }
}

impl GeodesicPaths<'_> {
    pub fn source_vertices(&self) -> &[u32] {
        &self.seeds
    }
    pub fn reachable_vertices(&self) -> usize {
        self.reached
    }
    pub fn edge_visits(&self) -> usize {
        self.edge_visits
    }
    pub fn maximum_queue_vertices(&self) -> usize {
        self.maximum_queue
    }
    pub fn distance_m(&self, vertex: usize) -> Result<Option<f64>> {
        let value = *self
            .distances
            .get(vertex)
            .ok_or(Error::InvalidInput("geodesic vertex"))?;
        Ok(value.is_finite().then_some(value))
    }
    pub fn nearest_source(&self, vertex: usize) -> Result<Option<u32>> {
        let value = *self
            .sources
            .get(vertex)
            .ok_or(Error::InvalidInput("geodesic vertex"))?;
        Ok((value != NONE).then_some(value))
    }
    /// None for source vertices and for unreached vertices.
    pub fn predecessor(&self, vertex: usize) -> Result<Option<u32>> {
        let value = *self
            .predecessors
            .get(vertex)
            .ok_or(Error::InvalidInput("geodesic vertex"))?;
        Ok((value != NONE).then_some(value))
    }

    /// Symmetric directed quotient edges indexed by `source_vertices()` slots.
    /// Every component must have a seed; no unreachable region is silently dropped.
    pub fn quotient_edges(
        &self,
        limits: QuotientLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[u32; 2]>> {
        check(&cancelled)?;
        if limits.maximum_edge_candidates == 0 || limits.maximum_directed_edges == 0 {
            return Err(Error::InvalidInput("geodesic quotient limits"));
        }
        if self.reached != self.graph.vertex_count() {
            return Err(Error::InvalidInput(
                "geodesic quotient has unreached vertices",
            ));
        }
        let mut slots = vec![NONE; self.graph.vertex_count()];
        for (slot, &seed) in self.seeds.iter().enumerate() {
            slots[seed as usize] = slot as u32;
        }
        let mut pairs = Vec::new();
        for node in 0..self.graph.vertex_count() {
            if node % 1024 == 0 {
                check(&cancelled)?;
            }
            let a = slots[self.sources[node] as usize];
            for edge in self.graph.offsets[node]..self.graph.offsets[node + 1] {
                if edge % 4096 == 0 {
                    check(&cancelled)?;
                }
                let to = self.graph.neighbours[edge] as usize;
                if to <= node {
                    continue;
                }
                let b = slots[self.sources[to] as usize];
                if a != b {
                    if pairs.len() == limits.maximum_edge_candidates {
                        return Err(Error::ResourceLimit("geodesic quotient candidates"));
                    }
                    pairs.push([a.min(b), a.max(b)]);
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        check(&cancelled)?;
        let output = pairs
            .len()
            .checked_mul(2)
            .filter(|&n| n <= limits.maximum_directed_edges)
            .ok_or(Error::ResourceLimit("geodesic quotient output"))?;
        pairs.reserve(output - pairs.len());
        for index in 0..output / 2 {
            pairs.push([pairs[index][1], pairs[index][0]]);
        }
        pairs.sort_unstable();
        slots.zeroize();
        check(&cancelled)?;
        Ok(pairs)
    }

    /// Unit-edge-weighted least-squares gradient at supplied volume vertices.
    /// The result is dimensionless (metres/metre), may be zero at a cut locus,
    /// and is not a flow direction or an anatomical wall normal.
    pub fn local_gradients(
        &self,
        selected: &[u32],
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        check(&cancelled)?;
        if selected.is_empty()
            || selected.len() > self.graph.vertex_count()
            || selected
                .iter()
                .any(|&v| v as usize >= self.graph.vertex_count())
        {
            return Err(Error::InvalidInput("geodesic gradient vertices"));
        }
        let mut sorted = selected.to_vec();
        sorted.sort_unstable();
        if sorted.windows(2).any(|p| p[0] == p[1]) {
            return Err(Error::InvalidInput("duplicate geodesic gradient vertex"));
        }
        sorted.zeroize();
        let mut result = Vec::with_capacity(selected.len());
        for (index, &vertex) in selected.iter().enumerate() {
            if index % 1024 == 0 {
                check(&cancelled)?;
            }
            let node = vertex as usize;
            if !self.distances[node].is_finite() {
                return Err(Error::InvalidInput("geodesic gradient at unreached vertex"));
            }
            let mut matrix = Matrix3::zeros();
            let mut rhs = Vector3::zeros();
            let p = Vector3::from(self.graph.positions[node]);
            for edge in self.graph.offsets[node]..self.graph.offsets[node + 1] {
                if edge % 4096 == 0 {
                    check(&cancelled)?;
                }
                let to = self.graph.neighbours[edge] as usize;
                let unit = (Vector3::from(self.graph.positions[to]) - p) / self.graph.lengths[edge];
                let slope = (self.distances[to] - self.distances[node]) / self.graph.lengths[edge];
                matrix += unit * unit.transpose();
                rhs += unit * slope;
            }
            let gradient = matrix
                .lu()
                .solve(&rhs)
                .ok_or(Error::Numerical("geodesic gradient rank"))?;
            if gradient.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("geodesic gradient finite range"));
            }
            result.push([gradient.x, gradient.y, gradient.z]);
        }
        check(&cancelled)?;
        Ok(result)
    }
}

/// Decrease-key heap with exactly one slot per pending vertex.
struct IndexedQueue {
    heap: Vec<u32>,
    position: Vec<usize>,
}
impl IndexedQueue {
    fn new(vertices: usize) -> Self {
        Self {
            heap: Vec::with_capacity(vertices),
            position: vec![usize::MAX; vertices],
        }
    }
    fn less(a: u32, b: u32, distance: &[f64], source: &[u32]) -> bool {
        distance[a as usize]
            .total_cmp(&distance[b as usize])
            .then(source[a as usize].cmp(&source[b as usize]))
            .then(a.cmp(&b))
            .is_lt()
    }
    fn swap(&mut self, a: usize, b: usize) {
        self.heap.swap(a, b);
        self.position[self.heap[a] as usize] = a;
        self.position[self.heap[b] as usize] = b;
    }
    fn decrease(&mut self, vertex: u32, distance: &[f64], source: &[u32]) {
        let mut index = self.position[vertex as usize];
        if index == usize::MAX {
            index = self.heap.len();
            self.heap.push(vertex);
            self.position[vertex as usize] = index;
        }
        while index > 0 {
            let parent = (index - 1) / 2;
            if !Self::less(self.heap[index], self.heap[parent], distance, source) {
                break;
            }
            self.swap(index, parent);
            index = parent;
        }
    }
    fn pop(&mut self, distance: &[f64], source: &[u32]) -> u32 {
        let result = self.heap[0];
        let last = self.heap.pop().expect("nonempty indexed queue");
        self.position[result as usize] = usize::MAX;
        if !self.heap.is_empty() {
            self.heap[0] = last;
            self.position[last as usize] = 0;
            let mut index = 0;
            loop {
                let left = 2 * index + 1;
                if left >= self.heap.len() {
                    break;
                }
                let right = left + 1;
                let child = if right < self.heap.len()
                    && Self::less(self.heap[right], self.heap[left], distance, source)
                {
                    right
                } else {
                    left
                };
                if !Self::less(self.heap[child], self.heap[index], distance, source) {
                    break;
                }
                self.swap(index, child);
                index = child;
            }
        }
        result
    }
}
impl Drop for IndexedQueue {
    fn drop(&mut self) {
        self.heap.zeroize();
        self.position.zeroize();
    }
}
impl Drop for VolumeEdgeGraph {
    fn drop(&mut self) {
        self.positions.zeroize();
        self.offsets.zeroize();
        self.neighbours.zeroize();
        self.lengths.zeroize();
    }
}
impl Drop for GeodesicPaths<'_> {
    fn drop(&mut self) {
        self.seeds.zeroize();
        self.distances.zeroize();
        self.sources.zeroize();
        self.predecessors.zeroize();
    }
}
