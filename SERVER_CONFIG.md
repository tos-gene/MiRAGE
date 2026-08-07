# MiRAGE Server Configuration

Fill these values before public deployment.

| Item | Value |
| --- | --- |
| Public domain | `YOUR_DOMAIN.example.org` |
| Public IP address | `YOUR_SERVER_IP` |
| Internal host | `127.0.0.1` |
| Internal port | `8080` |
| SQLite DB path | `/var/www/mirage/data/reference.sqlite` |
| Result directory | `/var/www/mirage/data/results` |
| Admin contact | `admin@example.org` |

## Environment Variables

```bash
export MIRAGE_HOST=127.0.0.1
export MIRAGE_PORT=8080
export MIRAGE_DB=/var/www/mirage/data/reference.sqlite
export MIRAGE_RESULTS=/var/www/mirage/data/results
export MIRAGE_MAX_CONCURRENT_ANALYSES=2
export MIRAGE_MAX_UPLOAD_BYTES=8589934592
export MIRAGE_UPLOAD_TMP=/var/tmp/mirage-uploads
# Optional local HCT116 demo; disabled unless explicitly set to 1:
# export MIRAGE_ENABLE_HCT116_DEMO=1
# Optional, trusted local use only:
# export MIRAGE_ALLOW_SERVER_PATH=1
# export MIRAGE_INPUT_ROOTS=/var/www/mirage/input
```

## Build Reference Database

Run once on the server or a build machine with enough disk space and network access.

```bash
cd /var/www/mirage
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms
python3 scripts/fetch_reference_data.py --db data/reference.sqlite --verify-only
```

For an initial smoke test only:

```bash
python3 scripts/init_db.py --reset --with-demo-data
```

## Start Server

```bash
cd /var/www/mirage
python3 server/app.py --host "$MIRAGE_HOST" --port "$MIRAGE_PORT"
```

## Nginx Reverse Proxy Example

Replace `YOUR_DOMAIN.example.org` and `YOUR_SERVER_IP`.

```nginx
server {
    listen 80;
    server_name YOUR_DOMAIN.example.org YOUR_SERVER_IP;

    client_max_body_size 8g;
    client_body_timeout 1h;
    server_tokens off;

    location / {
        proxy_pass http://127.0.0.1:8080;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;
        proxy_request_buffering off;
        proxy_read_timeout 1h;
        proxy_send_timeout 1h;
    }
}
```

For public deployment, keep the Python application bound to `127.0.0.1` and expose only Nginx to the internet. Use `0.0.0.0` only for a temporary direct-access test on a protected network.

## Security Checklist

- Do not make the prototype public until `DEPLOYMENT_LEGAL_CHECKLIST.md` is complete.
- Publish terms of use and a privacy notice identifying the operator, purposes, retention/deletion process, and contact.
- Do not accept patient-identifiable, controlled-access, confidential, or contract-restricted data on this unauthenticated prototype.
- Run the application behind Nginx or another reverse proxy.
- Use HTTPS for every public deployment; HTTPS alone does not authorize sensitive-data processing.
- Keep `MIRAGE_HOST=127.0.0.1` for production.
- Restrict direct access to port `8080` with a firewall.
- Keep `MIRAGE_ALLOW_SERVER_PATH` unset for public sites unless large FASTQ/ZIP inputs must be read from a controlled server directory.
- If server-side path input is enabled, set `MIRAGE_INPUT_ROOTS` to one or more dedicated input directories and do not include `/`, home directories, database directories, or result directories.
- Store result files outside the public document root and serve them only through `/api/results/...`.
- Periodically delete old result directories if uploaded profiles may be sensitive.
- The current prototype does not automatically expire derived results. Define and technically enforce a short retention period before public use.
- Keep `MIRAGE_MAX_CONCURRENT_ANALYSES` low enough for the server CPU and memory.
- Create `MIRAGE_UPLOAD_TMP` for the application user only (`0700`). Raw uploads are deleted after success and failure; monitor this directory for files left by an abrupt process or machine crash.
- Keep Nginx `client_max_body_size` aligned with `MIRAGE_MAX_UPLOAD_BYTES` and disable proxy request buffering for multi-gigabyte FASTQ uploads.
- Do not expose shell access, SQLite files, or the `data/results` directory over static hosting.

## Data Sources

- TargetScanHuman 8.0 miRNA family info (canonical miRBase IDs and mature sequences): `https://www.targetscan.org/vert_80/vert_80_data_download/miR_Family_Info.txt.zip`
- TargetScanHuman 8.0 default prediction context scores: `https://www.targetscan.org/vert_80/vert_80_data_download/Predicted_Targets_Context_Scores.default_predictions.txt.zip`
- MirGeneDB 3.0 human mature miRNAs (legacy-name/read compatibility only): `https://mirgenedb.org/fasta/hsa?mat=1`
- Human Protein Atlas normal tissue RNA consensus: `https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip`
- Human Protein Atlas TCGA cancer RNA samples: `https://www.proteinatlas.org/download/tsv/rna_cancer_sample.tsv.gz`

Downloaded files and the generated database are governed by their providers' terms, not the MiRAGE MIT License. Review `THIRD_PARTY_DATA.md` and preserve exact source/version records for each production build.

## Notes

- The HTML and API are same-origin by default; no CORS configuration is required behind the reverse proxy above.
- Browser files are streamed as raw request bodies to `/api/analyze-upload`; they are held only in `MIRAGE_UPLOAD_TMP` during parsing and are deleted after the request.
- JSON text input remains available through `/api/analyze`. Trusted server-side paths remain optional through `MIRAGE_ALLOW_SERVER_PATH=1`.
- Keep `data/reference.sqlite` and `data/results` writable by the server process.
- Use HTTPS in production by adding TLS termination to the reverse proxy.
