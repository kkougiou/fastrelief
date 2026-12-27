# Continuous integration for `fastrelief`

Pushes to `main`, pull requests targeting `main` and manual runs start the check
and website workflows. Each checks out this repository with read-only access.
Automatic runs resolve sibling sources on `main`. A trusted manual run may
select `feat/v240-prelaunch-hardening` and use the read-only `ESMVERSE_READ_TOKEN`
secret for private repositories. Pull requests never receive that secret.

- `R-CMD-check.yaml` runs `--as-cran --no-manual` on Ubuntu (release, devel,
  R 4.4 and serial release), macOS arm64 (serial release) and Windows (release
  and devel). Each job uploads its check directory. A separate Ubuntu job
  installs Suggests and Enhances, sets `NOT_CRAN=true` and fails on skipped tests.
- `pkgdown.yaml` installs Pandoc, R and Quarto, builds with the shared template
  and checks article HTML before uploading the Pages artifact. Deployment
  requires a public repository and a successful non-PR build on `main`.
- `sanitizers.yaml` runs on manual dispatch. The pinned R-hub ASan and UBSan
  images test at one and two OpenMP threads. The rchk job examines native code.
  Each job uploads its logs even on failure.

`install_hygiene_deps.R` resolves minimum versions from a local checkout, the
repository index or GitHub. Use `check`, `integration`, `sanitizer` or `website` from the
package root. The remaining historical scripts here are outside these workflows.
