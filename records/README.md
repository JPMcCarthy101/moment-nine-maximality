# Execution records

The four kinds of evidence have different scopes.

- `historical-r4/`: twelve unchanged stage logs and the original source/data manifest from 8 December 2026. `summary.json` is a newly produced, explicitly labelled summary of the original receipt. The original receipt contains private workspace paths and is retained privately, without alteration; its hash is given in the summary. Its absolute commands are not needed to reproduce any computation.
- `editorial-r5/`: unchanged records of the 9 December notation, scaling and identity checks. The archived `editorial_checks.py` is preserved to match its recorded hash; its historical paths belong to the earlier package. Run the separately adapted `tools/editorial_checks.py` in this repository. The historical script has not been silently changed.
- `repository-preparation/`: the fresh complete execution from a clean extraction of this repository candidate, with its exact input snapshot, environment, commands, outputs and source/data identity. This is separate from the preceding two records.
- GitHub Actions: no hosted workflow execution is claimed in this candidate. After an actual run, its run URL and commit can be recorded separately; workflow configuration alone is not evidence that it passed.

Logs and exact hashes are evidence of the specified program executions. They are not independent verification of the full mathematical theorem. The repository has no computational dependency on private files, conversations or historical workspace paths.
