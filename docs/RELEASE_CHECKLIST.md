# Release checklist

Work through this before making the repository public. Nothing here has been done yet;
the repository is prepared but unpublished by design.

## Blocking — cannot release without these

- [ ] **Recover the plugin source** from Xiaochun Xu and add it under `plugin/src/`.
      A binary-only dependency will not satisfy a journal code-availability requirement.
      See `plugin/README.md`.
- [ ] **Rename the archetype placeholders** in the plugin: group id `com.mycompany`,
      vendor "My Company", package name, project URL, developer entries. Renaming the
      package requires matching edits to the `importClass` lines in
      `scripts/SACHET_Endosome_Tracking.js`.
- [ ] **Run the validation in `docs/VALIDATION.md`** — confirm the refactored script
      reproduces the original's measurements inside Fiji on a real stack. The automated
      test in `test/` covers control flow only.
- [ ] **Confirm the licence** with the University of Oslo and the co-authors. MIT (chosen 30 Oct 2026)
      is a placeholder chosen to match Fiji-ecosystem convention; the copyright line in
      `LICENSE` needs the institution's approved wording.
- [ ] **Confirm authorship and affiliations** in `CITATION.cff`. Affiliations were taken
      from the manuscript, where two are still incomplete ("corporate ...." for X. Xu and
      no affiliation marker for A. V. Rødseth).

## Before the first push

- [ ] Add ORCIDs to `CITATION.cff`.
- [ ] Decide the version number and tag it; drop `-SNAPSHOT` from the plugin artifact.
- [ ] Add `repository-code` to `CITATION.cff` once the GitHub URL exists.
- [ ] Check that no unpublished data, figures, or image files have been added to the
      repository. As it stands it contains only code and documentation — keep it that way.

## At acceptance

- [ ] Deposit a tagged release to Zenodo and add the DOI to `CITATION.cff`
      (`doi:` and `preferred-citation:`).
- [ ] Add a **Code Availability** section to the manuscript naming the repository and
      the DOI. The current draft has none — this was flagged in the manuscript review.
- [x] Remove the status note at the top of `README.md` (done 30 Oct 2026).
- [ ] Consider submitting the plugin as a Fiji update site.

## Optional

- [ ] Add a small example dataset (a few frames of one endosome) plus its expected
      output table, so users can verify their installation.
- [ ] Record a short screen capture of a tracking session for the README.
