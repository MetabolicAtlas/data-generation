#!/bin/bash
# Publishes a review folder (maps/review.py) on the branch maps-review/<head branch> of the repository and posts or
# updates the comment "Maps to check" on the pull request.
#
# Usage: publish_review.sh <review folder> <head branch of the pull request> <pull request number> <data-generation checkout>
# Needs GH_TOKEN and GITHUB_REPOSITORY; the token needs contents: write and pull-requests: write. The branch holds one
# commit, which is replaced at every run; the comment links the crops at that commit.
set -euo pipefail
dir=$(cd "$1" && pwd)
head=$2
number=$3
tools=$4
review_branch="maps-review/$head"

cd "$dir"
rm -rf .git
git init -q -b "$review_branch"
git config user.name "github-actions[bot]"
git config user.email "41898282+github-actions[bot]@users.noreply.github.com"
git remote add origin "https://github.com/$GITHUB_REPOSITORY.git"
git config http.https://github.com/.extraheader "AUTHORIZATION: basic $(printf 'x-access-token:%s' "$GH_TOKEN" | base64 -w0)"
git add -A
git commit -q -m "Review of the maps of $head"
git push -q --force origin "$review_branch"
sha=$(git rev-parse HEAD)
cd - > /dev/null

raw="https://raw.githubusercontent.com/$GITHUB_REPOSITORY/$sha"
python "$tools/maps/review.py" comment --review-dir "$dir" --base-url "$raw" \
  --review-link "https://github.com/$GITHUB_REPOSITORY/blob/$review_branch/review.md" \
  --evidence-link "$raw/evidence.json" --out "$dir/../comment.md"

id=$(gh api "repos/$GITHUB_REPOSITORY/issues/$number/comments" --paginate \
  --jq '[.[] | select(.body | startswith("<!-- maps-check -->"))] | first | .id // empty')
if [ -n "$id" ]; then
  gh api -X PATCH "repos/$GITHUB_REPOSITORY/issues/comments/$id" -F body=@"$dir/../comment.md" > /dev/null
else
  gh pr comment "$number" --repo "$GITHUB_REPOSITORY" --body-file "$dir/../comment.md"
fi
echo "Review published on $review_branch ($sha)."
