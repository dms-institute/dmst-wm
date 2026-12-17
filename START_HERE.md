# Start here: DMST World Model

This repo holds the math and physics world models for Dynamical Motif Systems Theory (DMST) and Relational Causal Density (RCD): the `DMST_WM` and `Physics_WM` models, the RCD specification, the papers built on them, Lean 4 proofs and simulation scripts.

## Read in

1. [README.md](README.md): the papers listed by layer, from core definitions to physics applications.
2. [papers/rcd-v0.2-definition.md](papers/rcd-v0.2-definition.md): the core, domain-agnostic definition of RCD.
3. [RCD_SPEC.md](RCD_SPEC.md): the running record of results that have been derived.
4. [DERIVATION_TARGETS.md](DERIVATION_TARGETS.md): what still has to be derived, in order, each with a pass test.
5. [papers/rcd-v0.2-causal-set-gravity.md](papers/rcd-v0.2-causal-set-gravity.md): the primary physics preprint draft.

## Settled vs open

- **Settled:** results recorded in `RCD_SPEC.md`, and the Lean theorems in `scripts/iterated_dynamics/` (zero `sorry`, zero custom axioms).
- **Open:** every item in `DERIVATION_TARGETS.md`. A target stays open until a result meets its stated pass test. Working notes marked exploratory are not claims.

## Setup

Simulation and check scripts are Python under `scripts/` (`rcd_v0_2/`, `hasse_qg_matter/`, `iterated_dynamics/`, ...); each folder's README gives its commands. The Lean files in `scripts/iterated_dynamics/` build with Lean 4 and Mathlib. World-model records are checked with the `wmfs` tool from [world-model](https://git.dmsinstitute.org/DMSI/world-model).

## Good first tasks

1. Reproduce one benchmark from `papers/rcd-v0.2-causal-set-gravity.md` with the scripts in `scripts/rcd_v0_2/` and report whether your numbers match.
2. Take the next open item in `DERIVATION_TARGETS.md` and attempt it against its pass test. A counterexample or failed test is a result too.
3. Check a derivation in `RCD_SPEC.md` by hand and report any gap.
4. Pick a task from the [Emergent Spacetime project](https://dmsinstitute.org/research/emergent-spacetime/) and submit through [open-research](https://git.dmsinstitute.org/DMSI/open-research).

## How to propose changes

1. Create a branch from `main` and keep each change to one claim or one target.
2. For a new result, state which target it addresses, include the script or proof, and show the pass test output.
3. Open a pull request against `main` on [DMSI Git](https://git.dmsinstitute.org/DMSI). Results that reach a target move into `RCD_SPEC.md`.

## Who to ask

David (DMSI). Open an issue on DMSI Git for questions, or mention it in your pull request.
