# Continuous verification

The workflow in `.github/workflows/verify.yml` runs for every push, pull request,
and manual dispatch. This includes all computational sources and data, version
files, integrity records, dependencies, helper programs and workflow changes.
There are no path filters and no publication or repository-write steps.

The runner is Ubuntu 24.04 x64 with Python 3.12.16. The unchanged
`requirements.lock.txt` supplies NumPy 2.3.5; `requirements-ci.txt` adds only
PyYAML 6.0.3 for parsing the workflow. Mathematical assertions stay enabled and
the numerical libraries use one thread. The hosted runner image can receive
updates; each new execution receipt records its actual platform and versions.

After dependency and YAML checks, the workflow runs these commands from the
repository root, stopping on failure:

```bash
python tools/verify_integrity.py
python tools/editorial_checks.py
python supplement/reproduce.py --output-dir verification/new_run
```

The integrity and editorial helper programs are required; their absence fails
the job. `supplement/` and `VERSION` retain the r4 computational identity. The
driver writes twelve stage logs, a source/data manifest and its execution
receipt into `verification/new_run/`; preserved historical records are separate.
Bash pipeline failure propagation keeps a failing check from being concealed by
`tee`.

An `always()` artifact step attempts to retain the new execution directory and
the workflow's environment, dependency and helper logs, including available
partial results after a failure. The artifact name includes the run and attempt
numbers, and its requested retention is 30 days. Runner loss or service failure
can still prevent upload. Logs already retained by GitHub remain available under
the repository's retention settings.

The workflow token has `contents: read` permission, and checkout does not retain
credentials. All three official actions are pinned to verified full commit
identifiers:

| Action | Release | Commit |
| --- | --- | --- |
| `actions/checkout` | `v7.0.1` | `3d3c42e5aac5ba805825da76410c181273ba90b1` |
| `actions/setup-python` | `v7.1.0` | `6d4fd22b20465ccc0f7354476588e8df7c9ca0e0` |
| `actions/upload-artifact` | `v7.0.2` | `cf430e030ddbb5b0abf93d22962f4752f3646cd9` |

The [first hosted execution](https://github.com/JPMcCarthy101/moment-nine-maximality/actions/runs/48297006270) completed successfully
on 9 December 2026, on commit `02e0259bf9d75f89978b91c45a9e795455d4e90c`.
The integrity checks, editorial checks, all twelve computational stages and
artifact upload succeeded. See [the recorded status](records/github-actions/first_success.json).
Subsequent commits have separate workflow runs. A successful run establishes
completion of the specified implemented checks, not independent verification
of the full mathematical theorem.
