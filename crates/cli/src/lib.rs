//! The lifex program's code, as a library so that its tests can call it: the run's settings
//! (`config`), the fixes (`fixes`), the inputs (`input`), the run folder (`runfolder`, `rundata`),
//! the commands (`fit`, `extra_cmd`, `predict`, `run`, `check`, `diagnose`), MDMx's commands
//! (`job`, `dev`) and MortCast (`mortcast_cmd`).

pub mod check;
pub mod config;
pub mod dev;
pub mod diagnose;
pub mod extra_cmd;
pub mod fit;
pub mod fixes;
pub mod input;
pub mod job;
pub mod mortcast_cmd;
pub mod predict;
pub mod run;
pub mod rundata;
pub mod runfolder;
pub mod version;
