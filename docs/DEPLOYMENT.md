# Deployment

The repository deploys as two Render services defined in
[`render.yaml`](../render.yaml): a Docker web service for the API and a static
site for the frontend. Both run on free tiers.

## Render (blueprint)

1. Push this repository to GitHub.
2. In Render: **New → Blueprint**, select the repository, apply.
3. Render creates `cyanoscope-api` and `cyanoscope-web` and wires them together —
   the API's `CYANOSCOPE_CORS_ORIGINS` is set from the web service's host, and the
   frontend's `VITE_API_URL` from the API's, so neither URL is hardcoded.

First deploy takes 5–10 minutes (mostly the Docker build). Subsequent pushes to
`main` deploy automatically.

### Free tier behaviour

Free instances **sleep after 15 minutes of inactivity**, and the next request
pays a 30–60 second cold start. The API client already uses a 90 second timeout
for this reason. If you want the demo to be reliably fast for someone clicking a
link, either upgrade the API service to the paid Starter tier or add an external
uptime pinger against `/api/health`.

### Genomes are not on the deployed instance

The container ships only the committed marker gene fixtures (28 KB). The five
genomes are 18 MB and are downloaded on demand, and a free instance has an
ephemeral filesystem, so `/api/genomes` will report `available: false` for all
five. This is deliberate:

- the UI works entirely from the bundled marker genes;
- whole-genome work belongs on a machine with real memory, via the CLI;
- `CYANOSCOPE_MAX_UPLOAD_BASES` is set to 8 Mb on the deployed instance to keep a
  512 MB container from being OOM-killed by a single request.

To have genomes available in a hosted deployment, attach a Render disk mounted at
`/app/data/genomes` and run `cyanoscope fetch` once.

## Configuration

Every setting is an environment variable prefixed `CYANOSCOPE_`:

| Variable | Default | Purpose |
|---|---|---|
| `CYANOSCOPE_CORS_ORIGINS` | `*` | Comma-separated allowed origins. **Set explicitly in production** — the default makes the API an open compute endpoint. |
| `CYANOSCOPE_MAX_UPLOAD_BASES` | `20000000` | Reject larger sequence payloads |
| `CYANOSCOPE_MAX_ALIGNMENT_CELLS` | `16000000` | Largest full-traceback DP matrix |
| `CYANOSCOPE_MAX_CONCURRENT_JOBS` | `2` | Bound on simultaneous CPU-bound work |
| `CYANOSCOPE_MAX_SEQUENCES_PER_MSA` | `50` | Cap on MSA depth |
| `CYANOSCOPE_NCBI_API_KEY` | unset | Raises the NCBI Entrez rate limit |
| `PORT` | `8000` | Set by Render automatically |

## Docker

```bash
docker build -t cyanoscope .
docker run --rm -p 8000:8000 cyanoscope
```

The image is a two-stage build on `python:3.12-slim`, runs as an unprivileged
user, and carries no build toolchain. Dependencies install against a stub package
in an earlier layer than the source, so editing code does not reinstall NumPy.

Full stack including the frontend dev server:

```bash
docker compose up
```

## Other platforms

The container is ordinary and portable. Anything that runs a Docker image with a
`$PORT` environment variable works:

- **Fly.io** — `fly launch --dockerfile Dockerfile`, then `fly deploy`
- **Railway / Koyeb** — point at the repository; the Dockerfile is detected
- **Hugging Face Spaces** — Docker Space, set `app_port: 8000`
- **Cloud Run** — `gcloud run deploy --source .`

The frontend is a static bundle (`cd web && npm run build` → `web/dist`) and can
go anywhere: Vercel, Netlify, Cloudflare Pages, GitHub Pages. Set `VITE_API_URL`
to the API's URL at build time, and add that origin to
`CYANOSCOPE_CORS_ORIGINS` on the API.

## Health checks

`GET /api/health` returns 200 with the version and how much data the instance
has. Both the Dockerfile `HEALTHCHECK` and Render's `healthCheckPath` use it.

## Running locally without Docker

```bash
make install
make data      # optional; downloads the genomes
make dev       # API on :8000, docs at /docs
make web       # frontend on :5173, proxying /api to :8000
```
