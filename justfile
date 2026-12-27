# Variables of `.env` (ignored by Git), such as the tokens of the marketplaces.
set dotenv-load

# Publish the documentation to GitHub Pages.
# Usage :
#   just publish-docs
#   just publish-docs docs main       # custom source, custom branch
publish-docs source="docs/_site" branch="gh-pages":
    SOURCE={{source}} BRANCH={{branch}} ./scripts/publish-docs.sh