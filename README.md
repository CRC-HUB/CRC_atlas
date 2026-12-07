<p align="center">
  <img src="https://img.shields.io/badge/Supabase-0B7A50?style=for-the-badge&amp;logo=supabase&amp;logoColor=white" alt="Supabase" height="28">
  <img src="https://img.shields.io/badge/Python-FFD43B?style=for-the-badge&amp;logo=python&amp;logoColor=306998" alt="Python" height="28">
  <img src="https://img.shields.io/badge/LLM-4F46E5?style=for-the-badge" alt="LLM" height="28">
</p>

<p align="center">
  <img src="https://avatars.githubusercontent.com/u/365505490?v=4&amp;s=384" alt="CRC-HUB logo" width="192" height="192">
</p>

# CRC Study Atlas

The CRC Study Atlas provides a collection of standardized study and sample metadata for colorectal cancer studies from the [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/). The collection is curated with the large language model (LLM) workflow implemented in [SiftGeo](https://github.com/CRC-HUB/siftgeo).

**[Open the Atlas](https://crc-study-atlas.onrender.com/)**

## Explore the Atlas

- **Study collection** lets you search GEO studies, filter by assay or sample type, and inspect individual sample records.
- **Similarity map** shows relationships between studies in the catalog.
- **Cell lines** lets you explore gene expression and drug-screen results for colorectal cancer cell lines.
- **Tumor results** presents pathway scores and model-predicted drug responses for a colorectal tumor cohort.

## Run locally

With Docker running, use these commands from the repository root.

```bash
docker build -t crc-study-atlas .
docker run --rm -p 127.0.0.1:10000:10000 crc-study-atlas
```

Open [the local Atlas](http://localhost:10000/) in your browser.

## Data and deployment

The Docker build restores the [SQLite snapshots](sqlite_snapshots/) for GEO studies, samples, and cell lines. The [similarity data](similarity_results/) powers the study map. [The Render configuration](render.yaml) defines the hosted deployment.
