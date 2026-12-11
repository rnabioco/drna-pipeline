# Changelog fragments

Every user-visible pull request adds one file here, named `<PR number>.<type>.md`
(or `+short-name.<type>.md` when there is no PR). The file holds one or two
sentences, written for someone upgrading.

Types: `feature` (Added), `change` (Changed), `fix` (Fixed), `removal`
(Removed), `misc` (Internal).

    pixi run changelog-draft          # preview the next release's notes
    pixi run changelog-build X.Y.Z    # at release time: writes CHANGELOG.md, deletes the fragments

Fragments are consumed by the release commit (`chore(release): vX.Y.Z`).
