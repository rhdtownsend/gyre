# GYRE Maintenance

Notes for GYRE maintainers on recurring tasks that aren't part of the
user-facing documentation.

## Making a release

The scripts used for releases are in `tools/release/`.

In the steps below, `X.Y` stands for the new version number (e.g.,
`9.2`).

### 1. Check the documentation

From inside the `docs/` folder, run

```console
$ make spelling
$ make linter
```

and fix any problems they report. Then run `make html` and check that
the build completes without warnings.

### 2. Check the source

Run the Fortran linter

```console
$ make -C build linter
```

and the test suite

```console
$ make test
```

### 3. Create a release branch

```console
$ git checkout -b release-X.Y
```

### 4. Update copyright years

Run

```console
$ tools/release/fix_copyrights.sh
```

This rewrites the copyright notices in every file below `src/` (except
the ForUM submodule) to read `Copyright 2013-YYYY`, where `YYYY` is the
current year. To use a different year, give it as an argument (e.g.,
`tools/release/fix_copyrights.sh 2027`).

Also update the copyright year in `docs/source/conf.py` (see the next
step).

### 5. Update version numbers

Change the version string from `X.Y+dev` to `X.Y` in each of the
following files:

- `src/common/version_m.fypp` (the `VERSION` parameter)
- `src/pkgconfig/gyre.pc` (`Version:`)
- `src/pkgconfig/gyre_mesa.pc` (`Version:`, and the `gyre = ...`
  requirement in `Requires.private:`, whose ForUM version should also be
  checked)
- `docs/source/conf.py` (`version`, and the year in `copyright`)

Also, in `docs/source/conf.py`, change `branch` from `'master'` to
`'vX.Y'`. This sets where the `:repo:` links in the documentation
point on GitHub, so the release documentation links to the source
files as they are in the release, not on `master`. These links won't
work until the release has been tagged (step 10).

To catch any stragglers, run

```console
$ git grep -n 'X\.Y+dev'
```

### 6. Update the contributors list

Update the *Development Team* and *Former developers* lists in
`docs/source/user-guide/preliminaries.rst`.

### 7. Update sample input/output files

The documentation quotes real GYRE output, and this should be
regenerated with the release build:

- `docs/source/user-guide/example-walkthrough/`: re-run the example
  walkthrough (copying `models/mesa/spb/spb.mesa` and using the
  `gyre.in` in that folder), and replace `gyre.out` and the `.h5` output
  files. The walkthrough page extracts sections of `gyre.out` using the
  `Model Init`, `Mode Search`, `Starting search` and `Finding roots`
  markers, so check that these still appear and that the page reads
  correctly.
- `docs/source/ref-guide/installation/make-test.out`: replace with the
  output of `make test`.

### 8. Check the download link

The download link in the installation instructions (the `tarball_url`
target and `|tarball|` substitution) is set automatically in
`docs/source/conf.py` from the version string. For version `X.Y` it
points to

```
https://github.com/rhdtownsend/gyre/releases/download/vX.Y/gyre-X.Y.tar.gz
```

so it will only work once the release tarball has been attached to
the release (step 10). For development versions (those ending in `+dev`),
it instead points to the dev tarball,
`https://downloads.richtownsend.dev/nightly/gyre-dev.tar.gz`, which
the `dev-tarball` GitHub workflow rebuilds on every push to `master`.

### 9. Update the list of papers using GYRE

See [Updating the list of papers using GYRE](#updating-the-list-of-papers-using-gyre)
below.

### 10. Tag the release

Tag the final commit on the release branch, and push the tag:

```console
$ git tag -a vX.Y -m 'Release X.Y'
$ git push origin vX.Y
```

Pushing the tag runs the `release` GitHub workflow
(`.github/workflows/release.yml`), which:

1. checks that the version numbers in `version_m.fypp`, the two `.pc`
   files and `conf.py` are all `X.Y`, and that `branch` in `conf.py`
   is `'vX.Y'` (if not, the workflow fails; fix the files, then move
   the tag with `git tag -f` and `git push -f origin vX.Y`);
2. builds `gyre-X.Y.tar.gz`, which includes the ForUM submodule
   (GitHub's automatically generated source archives don't);
3. attaches the tarball to a draft GitHub release for `vX.Y`.

The tarball must be attached under exactly that name for the download
link in the documentation to work. If needed, the workflow can be
re-run by hand from the Actions tab, giving the tag; or the tarball
can be built locally with

```console
$ tools/release/make-tarball.sh vX.Y
```

and uploaded by hand.

### 11. Publish the release

On GitHub, open the draft release for `vX.Y`, add the release notes,
check that `gyre-X.Y.tar.gz` is attached, and publish it. Then merge
the release branch into `master`.

### 12. Return to development

On `master`, change the version strings from step 5 to `X.Y+dev`, and
set `branch` in `docs/source/conf.py` back to `'master'`.

## Updating the list of papers using GYRE

The [Papers Using GYRE](docs/source/appendices/gyre-papers.rst)
appendix is generated from two lists of SciX/ADS bibcodes in
`docs/source/appendices/gyre-papers/`:

- `gyre-papers.txt` lists papers that use GYRE. After each bibcode, add
  the tag `tides` for papers that use GYRE-tides, and the tag `nocites`
  for papers whose citations should be left out of the citation
  statistics (currently the two MESA instrument papers, whose citations
  mostly reflect use of MESA rather than GYRE).
- `excluded.txt` lists papers that cite the foundational GYRE papers but
  were reviewed and found not to use GYRE, with the reason in a comment.

To update the page, work from inside
`docs/source/appendices/gyre-papers/`. You need a
[SciX API token](https://scixplorer.org/user/settings/token) in the
`ADS_API_TOKEN` environment variable (`ADS_DEV_KEY` or `~/.ads/dev_key`
also work).

First, list the new candidate papers:

```console
$ ./build_gyre_papers.py --candidates
```

This lists papers that cite the foundational papers but are in neither
file, along with any full-text passages that mention GYRE. Where SciX
has no such passages, check the paper itself (e.g., its arXiv source).
Add each paper to the appropriate file.

Then regenerate the page data:

```console
$ ./build_gyre_papers.py
```

This rewrites `stats.inc`, `years.inc`, `top-cited.inc`, `papers.inc` and
`fig_gyre_papers.svg`. It also adds citation keys for any new papers to
`docs/source/ads_refs.tsv`, and regenerates `docs/source/ads_refs.dat`
from it. Finally, rebuild the documentation and run `make spelling` and
`make linter`.
