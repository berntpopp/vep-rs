One gap in the memory probe, found while splitting #227, for your review of this default.

`available_memory_bytes` reads the cgroup v2 limit at the top of the mount only (`/sys/fs/cgroup/memory.max`). That is right inside a container. On a host, the limit of a Slurm job or a systemd slice stands on the process's own cgroup or one above it, and the top has none, so the probe misses it and the batch is sized from the whole machine's free memory.

A small fix is ready, with tests over made-up cgroup directories: <https://github.com/berntpopp/vep-rs/tree/fix/cgroup-ancestor-limit>. It is one commit on top of #215's head and takes the lowest limit from the process's cgroup upwards. I have not run it under a real Slurm job. A per-job limit under cgroup v1 is still not read.

I have not added it to #215, since you are reviewing it. Shall I push it there, or keep it for later? `--buffer_size` still overrides the default either way.
