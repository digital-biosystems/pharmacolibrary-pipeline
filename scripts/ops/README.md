# ops

Host-level fixes for the VM this pipeline runs on. Not part of the pipeline; kept here so they
are version-controlled rather than living only in `/usr/local/sbin`.

## local-dirs.sh

Creates the per-machine data paths `build`, `logs`, `data/derived` and
`data/inputs/clinpgx`. They are gitignored: on one machine they are plain directories, on another
symlinks to larger storage, and a committed absolute symlink breaks every other checkout.

    scripts/ops/local-dirs.sh              # plain directories
    scripts/ops/local-dirs.sh /data/pl     # symlinks to /data/pl/<path>
