# Web Interface

An optional browser interface with a structure editor, for interactive use.

```bash
pip install 'mol-healer[web]'
healer-ui
```

Then open <http://localhost:8000>.

| Option | Description | Default |
|--------|-------------|---------|
| `--host` | Bind address | `0.0.0.0` |
| `--port` | Port | `8000` |

The frontend is bundled with the package, so a pip install is all that is needed
— there is nothing to build.

## Local mode vs. server mode

By default jobs run in the same process and are held in memory, which suits a
single user on a laptop.

Setting `HEALER_SERVER_MODE=true` switches to Celery with Redis, so jobs are
queued and executed by workers. Server mode also enforces the caps below, so a
shared deployment cannot be overwhelmed by one request.

| Variable | Caps | Default |
|----------|------|---------|
| `HEALER_LIMIT_MAX_EVALS` | Reaction attempts per composition | 1000000 |
| `HEALER_LIMIT_MAX_PRODUCTS` | Products per composition | 1000 |
| `HEALER_LIMIT_MAX_TOTAL` | Products in total | 50000 |
| `HEALER_LIMIT_SIM_MIN` / `_MAX` | Similarity threshold range | 0.65 / 1.0 |
| `HEALER_LIMIT_MAX_BBS` | Building blocks per fragment | 10 |
| `HEALER_LIMIT_N_COMP` | Compositions | 50 |
| `HEALER_LIMIT_RETRO_DEPTH` | Retrosynthesis depth | 2 |
| `HEALER_LIMIT_MIN_FRAG` | Minimum fragment size | 7 |
| `HEALER_LIMIT_MAX_RXN_TAGS` | Reaction tags per request | 10 |

Numeric requests exceeding a cap are clamped rather than rejected. A request
that leaves an evaluation or product limit unset is given the cap. Requests
with more reaction tags than allowed are rejected, as is the `all` tag. A
`bb_source` must be a library key from the data config, or `test`; paths are
accepted in local mode only.

Set any cap except the similarity range to `-1` to disable it. Disabling
`HEALER_LIMIT_MAX_RXN_TAGS` also makes the `all` tag available.

## Processes per job

`HEALER_WORKERS_PER_JOB` sets how many processes each job uses for synthesis,
like `--n-jobs` on the command line; `-1` uses all cores. It applies in both
modes and defaults to `1`. In server mode, `CELERY_CONCURRENCY` jobs run at
once, so up to `CELERY_CONCURRENCY × HEALER_WORKERS_PER_JOB` cores can be busy.

When a job is cancelled or hits the time limit, its extra processes finish the
batch they are on and exit after a few idle minutes.

## Docker

`docker-compose.yml` brings up the API, a Redis broker, and a Celery worker in
server mode:

```bash
docker compose up
```

Copy `.env.example` to `.env` first and set the limits and your libraries. The
containers see the host folder named by `HEALER_DOCKER_DATA_DIR`, mounted
read-only, and read the [data config](building-blocks.md#data-config) named by
`HEALER_DOCKER_DATA_CONFIG` inside it. Keep the config in that folder and give
its library paths relative to it. Compose refuses to start until both are set.

## HTTP API

Enumeration is asynchronous: submit a job, poll it, then download the results.
Every path below is served under the `/api` prefix.

| Method | Path | Purpose |
|--------|------|---------|
| `POST` | `/enumerate/molecule` | Submit a molecule job |
| `POST` | `/enumerate/site` | Submit a site job |
| `GET` | `/jobs/{job_id}` | Poll status and results |
| `POST` | `/jobs/{job_id}/cancel` | Cancel a job |
| `GET` | `/jobs/{job_id}/download` | Download results as CSV |
| `GET` | `/health` | Liveness check |
| `GET` | `/info/mode` | `local` or `celery` |
| `GET` | `/info/limits` | Active server limits |
| `GET` | `/info/building-blocks` | Available building block sources |
| `GET` | `/utils/reaction-tags` | Available reaction tags |
| `POST` | `/utils/smiles-to-mol` | SMILES to molfile, for the editor |
| `POST` | `/utils/render-mol-with-indices` | SVG with atom indices |
| `POST` | `/utils/render-result` | SVG of a product with its building blocks |

Interactive API documentation is served at `/docs`.

```bash
JOB=$(curl -s -X POST localhost:8000/api/enumerate/molecule \
  -H 'Content-Type: application/json' \
  -d '{"molecule": "CC(=O)Nc1ccccc1", "bb_source": "test"}' | jq -r .job_id)

curl -s localhost:8000/api/jobs/$JOB | jq .status
```

### Job status

`GET /api/jobs/{job_id}` returns `status`, plus whichever of these applies:

| Field | When | Contents |
|-------|------|----------|
| `progress` | `status` is `PROGRESS` | `{"stage": ...}` — one of `loading`, `fragmenting`, `enumerating`, `profiling` |
| `result` | `status` is `SUCCESS` | `display` rows, `complete` rows, and `stats` |
| `error` | `status` is `FAILURE` | Error message |

`stats` holds `n_molecules` (products, excluding the query row) and `seconds`,
timed from fragmentation onward so a cold worker's library load is not counted.

Stages are reported in server mode only. Local mode runs the job inside the
request, so the first poll already returns `SUCCESS`.
