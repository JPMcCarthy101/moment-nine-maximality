# Reproducing the exact computations

## Scope

The active programs and data in `supplement/` are the unchanged computational version `moment-nine-2026.12.08-r4`. They support the finite assertions used by manuscript version `moment-nine-2026.12.09-r5`. The mathematical interpretation, complete parameter ranges and dependency order are documented in [coverage.md](coverage.md) and [mathematical_code_correspondence.md](mathematical_code_correspondence.md).

The checks were generated and executed by AI under the prompting and direction of J.P. McCarthy. They are evidence for specified calculations under the implemented constructions; they are not independent human verification of the full theorem. The contributor's involvement is prompting, direction and editorial feedback, not personal proof verification. No Lean proof is supplied.

## Environment and command

The retained r4 execution used Python **3.12.16**, NumPy **2.3.5**, Linux 6.18.64 and x86-64. `requirements.lock.txt` pins the tested NumPy version. The inherited `supplement/requirements.txt` records the broader compatibility constraint, which is not an assertion that every compatible environment has been tested. Python 3.12.16 is the reference interpreter for reproducing the recorded environment.

From the repository root:

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.lock.txt
python tools/verify_integrity.py
python tools/editorial_checks.py
python supplement/reproduce.py --output-dir verification/new_run
```

For PowerShell on Windows, create the environment with `py -3.12 -m venv .venv` and activate it with `.venv\Scripts\Activate.ps1`. The source and data do not require a network service during verification. Installation of dependencies is separate.

`tools/verify_integrity.py` checks the prepared files against the declared identity records. `tools/editorial_checks.py` repeats the separately recorded notation and scaling checks in the repository layout. These helpers do not change the preserved proof programs or replace the full twelve-stage driver.

The output directory can be changed to preserve several executions. A new run should not target a historical record directory. `verification/new_run` is a suggested disposable local output directory; release evidence belongs in a separately identified execution directory.

Assertions must be enabled: do not use `python -O` and do not set `PYTHONOPTIMIZE`. The driver rejects disabled assertions. It sets the following environment values for its subprocesses:

| Variable | Value |
|---|---|
| `PYTHONDONTWRITEBYTECODE` | `1` |
| `OPENBLAS_NUM_THREADS` | `1` |
| `OMP_NUM_THREADS` | `1` |
| `PYTHONHASHSEED` | `0` |

Only Python and NumPy are required for the computational driver. No search for numerical weights, optimisation solver or external algebra service is part of verification. The supplied integer data select the combinations that the programs reconstruct and check.

## Mandatory stages

The complete driver executes these stages in order:

| Stage | Principal role |
|---|---|
| `coverage` | Check required data keys and finite parameter coverage. |
| `verify` | Reconstruct the seventh- and eighth-degree polynomial, rank and positive-form assertions, including exceptional parameters. |
| `direct_check` | Compare selected literal tensor contractions with the reconstructed formulas. |
| `worked_example` | Check the explicit seventh-degree polynomial identity. |
| `direct_nine` | Check a complex-valued four-leg measurement against its literal tensor sum. |
| `higher_moments` | Check the 106 degree-nine single-orbit/character-order cases in the ancillary statement. |
| `nine_collisions` | Check the full collision-form matrices for every integer $14\leq N\leq36$. |
| `four_legs` | Check the full four-leg forms for $N=11,12,13$. |
| `nine_characters` | Check all specified small-parameter character forms, including the final six-point closure combinations. |
| `audit_additional` | Check counting, boundary fractions, root enclosures, basis interfaces and endpoint contractions. |
| `audit_revision` | Check the worked quotient example, exceptional dimensions and projection interfaces. |
| `six_point_example` | Reconstruct the detailed $N=6,j=1$ lower matrix, both error bounds and all 33 pivots for the recorded strict lower bound. |

The exact assertions are defined by the programs and the mathematical-to-code correspondence. The interface audits are targeted additional checks, not a fully independent second implementation of every calculation. In particular, the six-point worked calculation shares the principal matrix constructors.

## Reading a run

Each output directory contains:

- `execution.json`: version, source/data identity, environment, commands, working directories, times, exit codes, available resource measurements and log hashes;
- `source_data_manifest.json`: the core input-file mapping and its combined identity;
- one `.log` file for each stage: the complete captured output.

A complete successful run has `success: true`, twelve stages with `status: "completed"` and `exit_code: 0`, and log bytes matching every recorded `log_sha256`. An interrupted or failed stage is not a completed result. The driver also verifies that the input-file hashes are unchanged after all stages.

Times, working-directory paths and resource measurements describe the particular execution. They are not expected to match between machines. Where a platform does not provide the resource measurement used by the original runner, that absence is recorded rather than replaced by an estimate.

## Core identity and repository identity

The core source/data identity is

```text
4fbd4ab448247070b429896a28f9ca67097d31f9dbd34fd2f6bd040f208be734
```

The manifest covers all Python, JSON and text files directly under `supplement/`, together with the root `VERSION` file: twenty-five files in the preserved version. Each value is the SHA-256 digest of one file's exact bytes. The combined identity is SHA-256 of the UTF-8 compact, sorted-key JSON representation of that path-to-digest mapping:

```python
canonical = json.dumps(files, sort_keys=True, separators=(",", ":")).encode("utf-8")
identity = hashlib.sha256(canonical).hexdigest()
```

The `files` mapping, rather than the enclosing manifest object, is hashed. Paths are relative to the computational root. This rule allows the unmodified computational package to move into the repository without changing its identity.

The repository's `.gitattributes` preserves exact file bytes rather than performing checkout line-ending conversion, including on Windows. After an intentional change to repository documentation or tooling, regenerate its payload manifest using `python tools/verify_integrity.py --write`; the helper still rejects any change to the preserved computational file set or identity.

The core identity does not cover the README, editorial documentation, repository helpers, CI configuration or manuscript source. The initial repository preparation was labelled `1.0.0-rc.1`; `REPOSITORY_VERSION` identifies the prepared release version 1.0.0. Its commit and release/package manifests identify these surrounding files. Those records must remain distinct from the core mathematical input identity. `MANUSCRIPT_VERSION` identifies the editorial version; changing it does not rename the computation.

## Three distinct evidence sets

| Record set | What it establishes |
|---|---|
| `records/historical-r4/` | The original complete run from 11:39:14 to 11:44:22 UTC on 8 December 2026: original logs and source/data manifest, with an explicitly derived `summary.json`. The summary is not the original execution receipt. |
| `records/editorial-r5/` | The separate 9 December editorial checks of notation, scaling and inherited identities, together with the curated documentation. These are not a second complete proof-driver run. |
| `records/repository-preparation/` | Fresh checks performed on the prepared repository layout, identified by their own source hashes, commands and receipts. Consult the supplied records for their actual completion status and environment. |

**The fresh repository-preparation run completed all twelve stages successfully on 9 December 2026**, from 07:17:54 to 07:22:45 UTC. Its measured stage times total **291.486 seconds** and the largest recorded child-process resident set is **343980 KiB** (335.9 MiB). Its `verification/execution.json`, complete stage logs, exact input archive and file manifest are in `records/repository-preparation/`. The preserved input snapshot predates the final reporting text and integrity-helper guards; its original contents are evidence of the actual run, not the current instructions. The final package records all post-run file changes. None changes the computational programs or data.

The original r4 stage times total **307.382 seconds**; the largest measured child-process resident set was **340976 KiB** (approximately **333 MiB**). Runtime and memory on another system can differ.

## Hosted workflow

The workflow at `.github/workflows/verify.yml` has completed its [first successful hosted execution](https://github.com/JPMcCarthy101/moment-nine-maximality/actions/runs/48297006270) on 9 December 2026, on commit `02e0259bf9d75f89978b91c45a9e795455d4e90c`. The [hosted-run record](../records/github-actions/first_success.json) is separate from the local reproduction and historical evidence. Subsequent commits have their own run records.

## Interpreting changes

A notation or documentation correction can preserve the core identity while receiving its own editorial record. A change to a mathematical formula, constructor, weight or checked assertion requires an appropriate new execution and a new identity if a core file changes. Old logs remain evidence for their original inputs only. The coverage correction at degree eight, fixed character, record 10 with $x=48,49$, repairs documentation of values already present in the unchanged data.
