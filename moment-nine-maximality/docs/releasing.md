# Fixed releases and citations

The prepared candidate is `1.0.0-rc.1`. The proposed first public release is `v1.0.0`; that final tag has not been created. The computational `VERSION` remains `moment-nine-2026.12.08-r4`, independently of repository release numbering.

Before a public release:

1. Obtain the contributor's approval for public release and for the exact licensing scope. Add the approved full licence texts and notices; update `LICENSE_STATUS.md` and the citation metadata. Do not apply a blanket licence to third-party material.
2. Establish the actual repository, initially private if appropriate. Run the supplied workflow there and record its actual run URL, commit and result. A local success does not establish a GitHub Actions success.
3. Set `REPOSITORY_VERSION` and `CITATION.cff` to the final release version. Add the verified repository URL and the intended release's citation metadata. Record the computational identity separately. Do not use a mutable branch as the sole scientific reference.
4. Regenerate the payload manifest with `python tools/verify_integrity.py --write`, then check it with `python tools/verify_integrity.py`. Run the full driver after any computational change. Documentation-only changes must be identified separately from the already executed source/data snapshot.
5. Commit the reviewed release contents, create the annotated final tag, and record its full commit hash. Do not move an issued release tag. Publish only after the required approval, and retain versioned downloadable assets with their hashes.
6. Once the actual release exists, update the manuscript's supplementary bibliography entry and Appendix C with the exact release URL, tag and commit, and the unchanged computational source/data identity. Update record paths to this repository's layout. Recompile and refresh the manuscript source archive and integrity records. Keep the manuscript outside the computational tree so the citation does not require the release to contain its own future commit hash.

An archival DOI can be added if an archival service actually assigns one. No DOI or public location is assumed by this candidate. This process does not submit the paper to any publication platform.
