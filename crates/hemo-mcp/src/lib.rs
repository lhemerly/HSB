//! Owned local MCP tools over bounded JSON-RPC/stdio. Numerical/lifecycle modules
//! have no dependency on this protocol adapter or its async runtime.
pub mod catalog;
pub mod heart_store;
pub mod inputs;
pub mod protocol;
pub mod service;
pub mod stdio;
