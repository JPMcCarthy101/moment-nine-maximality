# Fixed releases and citations

The preserved computational `VERSION` is `moment-nine-2026.12.08-r4`, independently of the repository release number. The manuscript/documentation version is `moment-nine-2026.12.09-r5`. The initial repository snapshot was prepared as 1.0.0-rc.1; the reviewed release contents are numbered 1.0.0.

Repository: https://github.com/JPMcCarthy101/moment-nine-maximality

The first hosted workflow completed successfully on 9 December 2026 ([run](https://github.com/JPMcCarthy101/moment-nine-maximality/actions/runs/48297006270), commit `02e0259bf9d75f89978b91c45a9e795455d4e90c`). The contributor approved the scoped licensing arrangements described in [LICENSE.md](../LICENSE.md).

For release:

1. Verify the integrity manifest and check the workflow on the final release commit. After intentional repository changes regenerate the manifest using `python tools/verify_integrity.py --write`, then check it with `python tools/verify_integrity.py`. Preserve the computational identity and historical evidence.
2. With the contributor's publication approval, issue the fixed tag `v1.0.0` on the checked release commit and create the corresponding GitHub release. The GitHub release record supplies its actual date and URL. Do not move an issued tag.
3. Once the actual release exists, update the manuscript bibliography and Appendix C with the exact repository and release URLs, tag, full commit identifier and unchanged computational source/data identity. Update record paths to the public repository layout. Recompile and refresh the manuscript source archive and integrity records. Keep the manuscript outside the computational tree so the citation does not require the release to contain its own future commit hash.

The [releases page](https://github.com/JPMcCarthy101/moment-nine-maximality/releases) gives actual publication status. A DOI may be added only if assigned by an archival service. This process does not submit the paper to any publication platform.
