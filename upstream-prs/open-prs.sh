#!/usr/bin/env bash
# Opens the split pull requests of #227 as drafts, in stack order, then links them on #227.
# Without --go it only checks and prints what it would do. A pull request that exists is left as it is.
set -euo pipefail
up=natera-open-source/vep-rs me=berntpopp go=${1:-}
cd "$(dirname "$0")"
[ "$(gh api user --jq .login)" = "$me" ] || { echo "gh is not signed in as $me"; exit 1; }
[ "$(gh pr view 227 --repo $up --json state --jq .state)" = OPEN ] || { echo "#227 is not open: stop and ask"; exit 1; }
list=""
while IFS='|' read -r file branch head title; do
  have=$(gh api "repos/$me/vep-rs/commits/$branch" --jq .sha)
  [ "$have" = "$head" ] || { echo "$branch is at $have, expected $head: stop and ask"; exit 1; }
  url=$(gh pr list --repo $up --state all --author $me --head "$branch" --json url --jq '.[0].url // empty')
  if [ -n "$url" ]; then echo "exists  $url"
  elif [ "$go" = --go ]; then
    url=$(gh pr create --repo $up --base main --head "$me:$branch" --draft --title "$title" --body-file "$file")
    echo "opened  $url"
  else url="(would open) $title"; echo "$url"; fi
  list+="1. $url $title"$'\n'
done < prs.txt
if [ "$go" = --go ]; then
  if gh pr view 227 --repo $up --json comments --jq '.comments[].body' | grep -q 'split-prs-of-227'; then echo "the list is already on #227"
  else printf '<!-- split-prs-of-227 -->\nThe split pull requests, as drafts, in the order they stand on each other (the first on #215):\n\n%s\nEach description links the diff of its own change alone. Left out, since no issue covers them: the BGZF input reader and three small fixes (the cgroup v2 limit walk, cache prewarm and release, the converter refusing to overwrite its own source). #227 can be closed.\n' "$list" | gh pr comment 227 --repo $up --body-file -; fi
else printf '\nDry run only. Run again with --go to open them.\n'; fi
