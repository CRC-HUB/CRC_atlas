FROM node:22-alpine AS frontend
WORKDIR /build/app
COPY app/package.json app/package-lock.json ./
RUN npm ci
COPY app/index.html app/vite.config.js app/tsconfig.json ./
COPY app/src ./src
RUN npm run build

FROM python:3.13-slim AS snapshot
WORKDIR /build
COPY scripts/api_scripts/build_geo_dbs.py ./scripts/api_scripts/
COPY sqlite_snapshots/geo_catalog.sqlite.gz sqlite_snapshots/geo_samples.sqlite.gz sqlite_snapshots/cell_lines.sqlite.gz ./sqlite_snapshots/
RUN python scripts/api_scripts/build_geo_dbs.py --restore --include-cell-lines \
 && chmod a-w app/data/*.sqlite

FROM python:3.13-slim AS runtime
WORKDIR /workspace
COPY app/requirements.txt ./app/requirements.txt
RUN python -m pip install --no-cache-dir -r app/requirements.txt
COPY app/server.py app/cell_lines.py app/assay_classification.py app/assay_mapping.v1.json ./app/
COPY scripts/api_scripts/fetch_geo_data.py ./scripts/api_scripts/fetch_geo_data.py
COPY --from=frontend /build/app/dist ./app/dist
COPY --from=snapshot /build/app/data/ ./app/data/
COPY similarity_results/nodes.csv similarity_results/edges.csv similarity_results/run_info.json ./similarity_results/
ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 HOST=0.0.0.0 PORT=10000
EXPOSE 10000
USER 10001:10001
CMD ["python", "app/server.py"]
