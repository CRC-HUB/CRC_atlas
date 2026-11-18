FROM node:22-alpine AS frontend
WORKDIR /build/app
COPY app/package.json app/package-lock.json ./
RUN npm ci
COPY app/index.html app/vite.config.js app/tsconfig.json ./
COPY app/src ./src
RUN npm run build

FROM python:3.13-slim AS snapshot
WORKDIR /build
COPY app/build_cell_lines_db.py app/cell_lines.py ./app/
COPY data_load_raw/DepMap/sanger_crc_rnaseq/results/all_crc/crc_61_model_metadata.csv \
     data_load_raw/DepMap/sanger_crc_rnaseq/results/all_crc/crc_log2tpm_61_drug_screen_models.csv \
     data_load_raw/DepMap/sanger_crc_rnaseq/results/all_crc/crc_merged_drug_response_61_models_ic50_filtered.csv \
     ./data_load_raw/DepMap/sanger_crc_rnaseq/results/all_crc/
RUN python app/build_cell_lines_db.py && chmod a-w app/data/cell_lines.sqlite

FROM python:3.13-slim AS runtime
WORKDIR /workspace
COPY app/requirements.txt ./app/requirements.txt
RUN python -m pip install --no-cache-dir -r app/requirements.txt
COPY app/server.py app/cell_lines.py ./app/
COPY api_scripts/fetch_raw.py ./api_scripts/fetch_raw.py
COPY --from=frontend /build/app/dist ./app/dist
COPY --from=snapshot /build/app/data/cell_lines.sqlite ./app/data/cell_lines.sqlite
COPY data_load_raw/DepMap/broad_depmap_24Q4/broad_95_colorectal_drug_screen_coverage.csv \
     data_load_raw/DepMap/broad_depmap_24Q4/comparison_summary.json \
     ./data_load_raw/DepMap/broad_depmap_24Q4/
COPY Reports/crc_geo_search_results_with_design_and_species.csv ./Reports/crc_geo_search_results_with_design_and_species.csv
COPY similarity_results/nodes.csv similarity_results/edges.csv similarity_results/run_info.json ./similarity_results/
ENV PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 HOST=0.0.0.0 PORT=10000
EXPOSE 10000
USER 10001:10001
CMD ["python", "app/server.py"]
