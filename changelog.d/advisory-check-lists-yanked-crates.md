kind: Fixed
area: Dependencies and tooling

`scripts/check_advisory_reachability.sh` lists a crate version `cargo audit` reports as yanked for the record and passes: a yank carries no advisory, and the check fails on advisories alone.
