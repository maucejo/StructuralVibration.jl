# Variables of `.env` (ignored by Git), such as the tokens of the marketplaces.
set dotenv-load

# Publish the documentation to GitHub Pages.
# Usage :
#   just publish-docs
#   just publish-docs docs main       # custom source, custom branch
publish-docs source="docs/_site" branch="gh-pages":
    SOURCE={{source}} BRANCH={{branch}} ./scripts/publish-docs.sh

# Usage :
#   just publish-extension
# Requires OVSX_PAT, the token of Open VSX, in `.env` or in the environment
# (https://open-vsx.org/user-settings/tokens). The VSCode Marketplace needs no token:
# the .vsix is dropped on its management page, which this recipe opens.
# Publish the extension on Open VSX, and prepare its upload to the VSCode Marketplace.
publish-extension:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ -z "${OVSX_PAT:-}" ]; then
      echo "OVSX_PAT is not set: add it to .env." >&2
      exit 1
    fi
    version=$(node -p 'require("./package.json").version')
    vsix="holotyp-${version}.vsix"
    page="https://marketplace.visualstudio.com/manage/publishers/aucejom"

    echo "Checking Holotyp ${version}…"
    npm run typecheck
    npm test

    echo "Packaging ${vsix}…"
    npm run package -- --out "${vsix}"

    # ovsx reads the token in OVSX_PAT.
    status=0
    if ovsx publish "${vsix}"; then
      echo "Open VSX: published."
    else
      echo "Open VSX: failed." >&2
      status=1
    fi

    echo "VSCode Marketplace: on ${page}, choose ⋯ > Update next to Holotyp, and drop ${vsix}."
    if [ "$(uname)" = Darwin ]; then
      open -R "${vsix}"
      open "${page}"
    fi
    exit "${status}"
