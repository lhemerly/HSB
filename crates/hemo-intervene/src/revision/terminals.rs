use super::*;

/// Private-session identity, independent of branch splits and local cap IDs.
/// Never included in the scientific case projection.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub struct TerminalId(Uuid);

#[derive(Debug, Clone, Copy, Serialize)]
pub struct AnatomicalTerminal {
    pub id: TerminalId,
    pub branch_id: u32,
    pub at_end: bool,
    /// Sealed by resection; must receive a zero-flux boundary at either end.
    pub sealed: bool,
}
impl AnatomicalTerminal {
    pub(super) fn new(branch_id: u32, at_end: bool, sealed: bool) -> Self {
        Self {
            id: TerminalId(Uuid::new_v4()),
            branch_id,
            at_end,
            sealed,
        }
    }
}
pub(super) fn root_terminals(graph: &CenterlineGraph) -> BTreeMap<(u32, bool), AnatomicalTerminal> {
    let mut degrees = BTreeMap::<usize, usize>::new();
    for b in graph.branches() {
        for n in [b.nodes[0], *b.nodes.last().expect("branch endpoint")] {
            *degrees.entry(n).or_default() += 1;
        }
    }
    let mut result = BTreeMap::new();
    for b in graph.branches() {
        for (end, n) in [
            (false, b.nodes[0]),
            (true, *b.nodes.last().expect("branch endpoint")),
        ] {
            if degrees[&n] == 1 {
                let terminal = AnatomicalTerminal::new(b.id, end, false);
                result.insert((b.id, end), terminal);
            }
        }
    }
    result
}
impl AnatomyRevision {
    pub fn terminals(&self) -> impl ExactSizeIterator<Item = &AnatomicalTerminal> {
        self.terminals.values()
    }
    pub fn terminal(&self, branch_id: u32, at_end: bool) -> Result<&AnatomicalTerminal> {
        self.terminals
            .get(&(branch_id, at_end))
            .ok_or(Error::InvalidInput(
                "source port is not an anatomical terminal",
            ))
    }
    /// None means the source terminal is absent, even if its branch ID now
    /// belongs to a trimmed piece with a newly sealed endpoint.
    pub fn retained_terminal_from(
        &self,
        source: &Self,
        branch_id: u32,
        at_end: bool,
    ) -> Result<Option<u32>> {
        if self.root_id != source.root_id {
            return Err(Error::InvalidInput(
                "terminal ancestry belongs to another root",
            ));
        }
        let id = source.terminal(branch_id, at_end)?.id;
        Ok(self
            .terminals
            .values()
            .find(|t| t.id == id)
            .map(|t| t.branch_id))
    }
}
