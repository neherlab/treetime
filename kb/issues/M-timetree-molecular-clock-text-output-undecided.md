# Timetree molecular-clock text output lacks a replacement decision

TreeTime v0 writes `molecular_clock.txt`; v1 writes a structured clock-model JSON document. No approved decision establishes that the JSON output preserves the text file's information and workflow interoperability or intentionally replaces its public contract.

> [!IMPORTANT]
> **Decision required.** Provide the text output or accept the JSON replacement after checking downstream uses. v0 writes the rate and R² and, with valid covariance, the rate standard deviation and squared `chisq` (`packages/legacy/treetime/treetime/utils.py#L24-L34`). v1 stores `r_val`, `chisq` and optional `rate_std` for an estimated rate, but no regression statistics for a fixed rate (`packages/treetime/src/clock/clock_model.rs#L256-L269`).
