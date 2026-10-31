use super::*;
use hemo_intervene::revision::{RevisionId, TerminalId};

/// Keeps removed original-port conditions private to the owning twin. Sealed
/// cut terminals always use Closed and need no archive entries.
#[derive(Clone)]
pub(crate) struct TerminalArchive {
    root: RevisionId,
    circuit: bool,
    entries: BTreeMap<TerminalId, TerminalCondition>,
}
impl TerminalArchive {
    pub(crate) fn new(
        anatomy: &AnatomyRevision,
        configuration: &NetworkConfiguration,
    ) -> Result<Self> {
        Self {
            root: anatomy.root_id(),
            circuit: configuration.boundaries.circuit.is_some(),
            entries: BTreeMap::new(),
        }
        .updated(anatomy, configuration)
    }
    pub(crate) fn updated(
        &self,
        anatomy: &AnatomyRevision,
        configuration: &NetworkConfiguration,
    ) -> Result<Self> {
        if anatomy.root_id() != self.root {
            return Err(Error::InvalidInput(
                "terminal archive belongs to another root",
            ));
        }
        let mut current = BTreeMap::new();
        for (port, condition) in &configuration.boundaries.entries {
            let terminal = anatomy.terminal(port.branch_id, port.end == VesselEnd::End)?;
            if terminal.sealed {
                if !matches!(condition, TerminalCondition::Closed) {
                    return Err(Error::InvalidInput("resection terminal must remain sealed"));
                }
            } else {
                current.insert(terminal.id, condition.clone());
            }
        }
        if configuration.boundaries.entries.len() != anatomy.terminals().len() {
            return Err(Error::InvalidInput("missing terminal boundary"));
        }
        let circuit = configuration.boundaries.circuit.is_some();
        if circuit != self.circuit && self.entries.keys().any(|id| !current.contains_key(id)) {
            return Err(Error::InvalidInput(
                "select a revision with all original terminals before changing circulation mode",
            ));
        }
        let mut entries = self.entries.clone();
        entries.extend(current);
        Ok(Self {
            root: self.root,
            circuit,
            entries,
        })
    }
    pub(crate) fn for_revision(
        &self,
        configuration: &NetworkConfiguration,
        target: &AnatomyRevision,
    ) -> Result<NetworkConfiguration> {
        if target.root_id() != self.root {
            return Err(Error::InvalidInput(
                "terminal archive belongs to another root",
            ));
        }
        let mut entries = BTreeMap::new();
        for terminal in target.terminals() {
            let condition = if terminal.sealed {
                TerminalCondition::Closed
            } else {
                self.entries
                    .get(&terminal.id)
                    .cloned()
                    .ok_or(Error::InvalidInput("missing saved terminal condition"))?
            };
            let port = BranchPort {
                branch_id: terminal.branch_id,
                end: if terminal.at_end {
                    VesselEnd::End
                } else {
                    VesselEnd::Start
                },
            };
            if entries.insert(port, condition).is_some() {
                return Err(Error::InvalidInput("terminal remapping collision"));
            }
        }
        Ok(NetworkConfiguration {
            boundaries: BoundaryConditions {
                entries,
                circuit: configuration.boundaries.circuit.clone(),
            },
            assembly: configuration.assembly,
        })
    }
}
