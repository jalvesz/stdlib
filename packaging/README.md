# Distribution channels

This directory is the starting point for maintaining release recipes for
EasyBuild, conda-forge, and Spack. `release.py` validates a tagged source
archive and its `VERSION` and calculates its SHA256; the channel recipes use
that same archive and checksum. The recipes are proposals for downstream
review, not published packages.

## Generate a release

Generate the conda-forge and Spack recipes together:

```sh
python3 packaging/generate_recipes.py 0.8.1
```

The resulting `packaging/recipes/conda-forge/recipe/meta.yaml` and
`packaging/recipes/spack/fortran-stdlib/package.py` can be generated elsewhere
with `--output-dir`. Existing files are protected unless `--force` is given.
See [EasyBuild](easybuild/README.md) for its toolchain-specific generator.
All generators require the release tag to exist. They do not generate recipes
from an untagged working tree.

## Validate and submit

The `Package channels` workflow runs on packaging pull requests, version tags,
and manual dispatch. Pull requests exercise the known `0.8.1` release so they
can be tested before a new tag exists; update `ci-release-version` as appropriate.
The workflow builds and tests the conda package on Linux and installs the Spack
package on Linux. It uploads channel recipes after their respective checks pass;
the intermediate `package-recipes-input` artifact is not validation evidence.
The EasyBuild workflow separately checks its recipes and dependency resolution;
see its README for the distinction between those checks and an actual build.

For local conda validation with conda-build installed:

```sh
conda build --no-anaconda-upload -c conda-forge packaging/recipes/conda-forge/recipe
```

The conda recipe currently builds shared libraries with bundled BLAS/LAPACK and
disables extended precision. It deliberately skips Windows and cross builds;
the existing feedstock supports additional platforms and has its own policies.
Do not replace the feedstock wholesale: compare its recipe, build variants,
patches, and maintainers, and validate changes on its supported platforms.

To try the generated Spack package with a current Spack checkout:

```sh
spack repo create /tmp/stdlib-spack stdlib
repo=/tmp/stdlib-spack/spack_repo/stdlib
mkdir -p "$repo/packages/fortran_stdlib"
cp packaging/recipes/spack/fortran-stdlib/package.py "$repo/packages/fortran_stdlib/"
spack repo add "$repo"
spack install stdlib.fortran-stdlib@0.8.1
```

The generated Spack package contains the requested release only. If accepted
upstream, merge new version entries into the existing package rather than
discarding earlier releases, and adapt it to upstream conventions. Remove the
temporary repository from Spack's configuration with `spack repo remove stdlib`
after testing. The package uses bundled BLAS/LAPACK and shared libraries.

Submission to the EasyBuild easyconfigs repository, the existing
`conda-forge/fortran_stdlib-feedstock`, or Spack requires separate review and
appropriate permissions. These workflows do not submit changes or publish
packages. Agree on downstream maintainers and channel policies before opening
those proposals.
