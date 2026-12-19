# GitHub Actions — Docker & tests

This pipeline uses **one** Docker image. Runtime (`-profile docker`) pulls
`eppicenter/mad4hatter:<manifest.version>` (see `nextflow.config`).

## Image source paths

These files define the image contents:

- `Dockerfile`
- `bin/**`
- `panel_information/**`
- `conf/terra_panel.json`

## Pull requests (no Hub push)

| Workflow | When | Image |
|---|---|---|
| `nf-test.yml` | Every PR → `develop` / `main` | **`docker build -t mad4hatter:ci .`** only if image sources changed (local daemon, not buildx `--load`); otherwise **pull** `eppicenter/mad4hatter:<base-branch>` and retag. Then nf-test. |
| `nf-test-main-updates.yml` | PR → `develop` (pipeline / e2e / image paths) | Same ensure logic, then e2e |
| `docker-test.yml` | PR when image sources change | Always build + verify `dada2` |

Shared logic: `.github/actions/ensure-ci-image`.

Ordinary PRs that do not touch image sources **do not rebuild** the Docker image.

## Publish to Docker Hub

| Workflow | When | Behavior |
|---|---|---|
| `docker-deploy.yml` | Push to `develop` / `main` that changes image sources | Calls `docker-publish.yml` → push `:develop` / `:main`, SHA, `:latest` on `main` |
| `docker-release.yml` | Git tag `v*.*.*` | **Always** calls `docker-publish.yml` → push that version (and `:latest`), then verify `dada2` |
| `docker-publish.yml` | `workflow_call` / `workflow_dispatch` | Shared build+push implementation |

### Releasing a new pipeline version

1. Bump `manifest.version` in `nextflow.config` (e.g. `v1.1.0`).
2. Merge to `main`.
3. Push a matching git tag: `git tag v1.1.0 && git push origin v1.1.0`.
4. `docker-release` publishes `…/mad4hatter:v1.1.0` even if the Dockerfile was unchanged.

## Local testing

```bash
# Image sources unchanged — reuse Hub develop (or main):
docker pull eppicenter/mad4hatter:develop
docker tag eppicenter/mad4hatter:develop mad4hatter:ci

# Image sources changed — build locally:
docker build -t mad4hatter:ci .

nf-test test --profile docker,test
```
