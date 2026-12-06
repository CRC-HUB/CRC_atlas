import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import server
from scripts.api_scripts.build_geo_dbs import CATALOG_FIELDS, GEO_DB, SAMPLE_FIELDS, build_from_csv


class GeoDatabaseTests(unittest.TestCase):
    def test_sample_endpoint_preserves_shared_memberships_and_order(self):
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            catalog = folder / "studies.csv"
            samples = folder / "samples.csv"
            with catalog.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, sorted(CATALOG_FIELDS))
                writer.writeheader()
                writer.writerows({"gse": gse} for gse in ("GSE12", "GSE123", "GSE4"))
            with samples.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, sorted(SAMPLE_FIELDS | {"biosample"}))
                writer.writeheader()
                writer.writerows([
                    {"gsm": "GSM2", "gse_ids": json.dumps(["GSE123", "GSE12", "GSE9"]),
                     "biosample": "SAMN123"},
                    {"gsm": "GSM1", "gse_ids": json.dumps(["GSE123"])},
                ])
            build_from_csv(catalog, samples, folder)

            with patch.object(server, "GEO_DB", folder / GEO_DB):
                client = server.app.test_client()
                first = client.get("/api/studies/gse12/samples")
                self.assertEqual(first.status_code, 200)
                shared, = first.json["samples"]
                self.assertEqual(shared["sample_geo_accession"], "GSM2")
                self.assertEqual(shared["sample_series_id"], ["GSE123", "GSE12"])
                self.assertEqual(shared["biosample"], "SAMN123")

                second = client.get("/api/studies/GSE123/samples")
                self.assertEqual(second.status_code, 200)
                self.assertEqual([s["sample_geo_accession"] for s in second.json["samples"]],
                                 ["GSM2", "GSM1"])
                self.assertEqual(second.json["samples"][0], shared)
                self.assertEqual(client.get("/api/studies/GSE4/samples").json, {"samples": []})
                self.assertEqual(client.get("/api/studies/GSE9/samples").status_code, 404)
                self.assertEqual(client.get("/api/samples/count").json, {"unique_samples": 2})
