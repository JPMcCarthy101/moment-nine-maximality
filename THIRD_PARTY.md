# Dependencies and third-party material

The Python programs in `supplement/` and their exact numerical data retain the recovered r4 identity. Their provenance is described in the README. No vendored third-party implementation or licence notice was identified in these files by the source audit. This is a source review, not a guarantee of legal originality.

External dependencies are installed separately; their code is not redistributed in this repository:

| Component | Role | Upstream terms |
|---|---|---|
| Python 3.12.16 | Interpreter and standard library | Python Software Foundation licence and the additional notices documented in [Python's licensing record](https://docs.python.org/3.12/license.html). |
| NumPy 2.3.5 | Numerical arrays; exact arithmetic uses integer/rational constructions described in the paper | BSD 3-Clause; installed binary wheels can contain additional third-party notices. See the [NumPy licence](https://numpy.org/doc/2.3/license.html) and the installed distribution's licence files. |
| PyYAML 6.0.3 | CI-only YAML parsing | MIT; see [upstream](https://github.com/yaml/pyyaml/blob/6.0.3/LICENSE). |
| Official GitHub Actions | Checkout, Python setup and output retention | MIT at each pinned action commit. Their code is referenced, not vendored here; see `CI.md`. |

The scientific references are cited for their mathematics. Their papers, books, source archives and figures are not redistributed here. A project licence cannot relicense those works.

The separate manuscript source uses `partmac.tex` and `partmac.sty`. The supplied macro source credits Daniel Gromada, 2019–2020, but contains no explicit redistribution licence. These files and the manuscript source are excluded from this computational repository pending confirmation of the applicable permission. The [author's upstream macro repository](https://github.com/gromadan/partmac) is identified for that purpose. This exclusion has no effect on computational reproduction.

The approved scoped terms for project code, data and documentation are in [LICENSE.md](LICENSE.md) and [LICENSE_STATUS.md](LICENSE_STATUS.md). No licence grant or copyright ownership for third-party material is asserted.
