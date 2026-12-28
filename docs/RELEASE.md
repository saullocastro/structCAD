# Making a release

For the maintainer. structCAD is released first, structiga after it, because structiga gets structCAD from PyPI. Versions are numbers such as `0.1.0` or `0.1.0rc1`; tags have no `v`.

## Once, before the first release
1. **PyPI:** log in (verified e-mail, two-factor authentication), then *Your account > Publishing > Add a new pending publisher*: project `structcad`, the owner of the GitHub repository,
   repository `structCAD`, workflow `wheels.yml`, environment `pypi`. A pending publisher does not reserve the name; the first upload makes the project.
2. **GitHub:** *Settings > Environments > New environment* `pypi`. *Required reviewers*: yourself, so that nothing is uploaded before your click. *Deployment branches and tags*: selected, tag `*.*.*`.
3. **GitHub:** *Settings > Pages*: branch `gh-pages`, folder `/ (root)`.

## Every release
1. `master` is green in *Actions* (tests, doc), and the section `## Unreleased` of `CHANGELOG.md` says what a user gets. Compare the speed with the last release, 3 minutes with 6 processes:
   `python verification/speed/survey.py --old OLD`, where OLD is a clone of that version with its built library. It must end with exit code 0; what is slower or has other results is explained or repaired first.
2. In a clean clone of `master`, one command for the version, the change log, `CITATION.cff`, two commits and the tag. Nothing is pushed:
   ```
   git checkout master && git pull
   python jobs/release.py 0.1.0            # --date 2027-01-05 for another day than today
   ```
3. Last rehearsal with exactly these files. It builds and checks everything and publishes nothing; wait until *wheels* and *tests* are green:
   ```
   git push origin '0.1.0^{commit}:refs/heads/ci-wheels-0.1.0'
   ```
   If something fails: `git tag -d 0.1.0 && git reset --hard HEAD~2`, repair, start again.
4. **The release:**
   ```
   git push origin master 0.1.0
   ```
   *wheels* builds again and waits for your approval of the environment `pypi`; then it uploads and makes the GitHub release with the notes. *doc* publishes the pages of the version and of `main`.
5. Check from another folder, in a new environment (pip may need a few minutes to see the files):
   ```
   python -m venv /tmp/new && /tmp/new/bin/pip install structcad==0.1.0
   /tmp/new/bin/python verification/smoke.py
   ```
   Look at https://pypi.org/project/structcad/, at the GitHub release and at the menu of versions of the documentation. `git push origin --delete ci-wheels-0.1.0`.
6. After the first release of structCAD: `docs/RELEASE.md` of structiga.

## When something goes wrong
| state | what to do |
|---|---|
| A job failed before the upload | Repeat it in *Actions > Re-run failed jobs*. If the code must change: `git push origin --delete 0.1.0`, `git tag -d 0.1.0`, `python doc/deploy.py --remove 0.1.0 --base https://saullocastro.github.io/structCAD/` if its pages are out, repair on `master`, and tag again. |
| The upload was interrupted | *Re-run failed jobs*. Files that are already there are skipped. |
| PyPI has the files, the GitHub release is missing | *Re-run failed jobs*; the upload is not repeated. |
| **The release is bad** | PyPI: *Manage project > Releases > Options > Yank*, with the reason. `pip install structcad` then takes another version; `==0.1.0` still works, with a warning. GitHub: mark the release as pre-release and write the reason into it. Then repair and release `0.1.1`. |
| It must not stay at all (a secret, a foreign file) | Delete the release on PyPI. This cannot be undone, and the same file name can never be uploaded again: the next version needs a new number. |

If the first release is yanked, `pip install structcad` has nothing else to take: release `0.1.1` soon. Never move a tag whose files are on PyPI.

GitHub Pages allows about 1 GB for all versions together, and one version has 65 MB and the web application. Pages of old versions go with `python doc/deploy.py --remove 0.1.0 --base https://saullocastro.github.io/structCAD/`.
