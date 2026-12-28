kind: Changed
area: Command line, configuration and errors

Without `--buffer_size` a batch holds 500 variants per annotation thread, 5000 to 50000, as memory allows; output is the same at every size except under `--minimal` with `--check_frequency`.
