FROM node:22-alpine AS frontend
WORKDIR /build/app
COPY app/package.json app/package-lock.json ./
RUN npm ci
COPY app/index.html app/vite.config.js ./
COPY app/src ./src
RUN npm run build

FROM python:3.13-slim
WORKDIR /workspace
COPY app/server.py ./app/server.py
COPY Pipelines/fetch_raw.py ./Pipelines/fetch_raw.py
COPY --from=frontend /build/app/dist ./app/dist
COPY crc_geo_search_results_with_design_and_species.csv ./crc_geo_search_results_with_design_and_species.csv
COPY similarity_results/nodes.csv similarity_results/edges.csv similarity_results/run_info.json ./similarity_results/
ENV PYTHONUNBUFFERED=1
CMD ["python", "app/server.py"]
