# Python environment (work VM)

`emtp`: the env for the EMTP analyses on the work VM, at `~/work/projects/emtp/env`. It is built with
[uv](https://docs.astral.sh/uv/) from the hashed lock file `emtp.lock.txt` (Python 3.14.4, Linux x86_64). `emtp.in`
lists the top-level pins: the versions the VM venvs it replaced had on 15 Dec 2026, the same as the root
`requirements.txt`, plus nibabel, pyyaml, pytest and the notebook packages. The env's Python lives inside it, in
`env/python`.

## Rebuild

```bash
E=~/work/projects/emtp/env
export UV_CACHE_DIR=~/work/scratch-large/cache/uv UV_PYTHON_INSTALL_DIR=$E/python   # cache safe to delete
rm -rf $E
uv python install --no-bin 3.14.4
uv venv --allow-existing --managed-python --python 3.14.4 $E
uv pip sync --python $E/bin/python --require-hashes --only-binary :all: envs/emtp.lock.txt
```

To change a pin: edit `emtp.in`, then
`uv pip compile --python-version 3.14 --python-platform x86_64-unknown-linux-gnu --generate-hashes --no-header --only-binary :all: envs/emtp.in -o envs/emtp.lock.txt`.
