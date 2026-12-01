"""Read the versioned assay mapping without changing the source catalog."""

import json
from pathlib import Path
import re


with Path(__file__).with_name('assay_mapping.v1.json').open(encoding='utf-8') as stream:
    ASSAY_MAPPING = json.load(stream)

ASSAY_MAPPING_VERSION = ASSAY_MAPPING['version']
CATEGORY_BY_ASSAY = {
    assay_type: category
    for category, assay_types in ASSAY_MAPPING['categories'].items()
    for assay_type in assay_types
}
UNKNOWN_LABELS = {'unknown', 'not_reported', 'unspecified', 'n/a', 'na', 'none'}


def normalize_assay_label(label):
    return re.sub(r'[\s_\-\u2010-\u2015]+', '_', label.strip().casefold())


def assay_identity(assay_type):
    return {'assay_type': assay_type, 'assay_category': CATEGORY_BY_ASSAY[assay_type]}


def study_assays(seq_type, accession):
    # Preserve the raw cell on the Study record and trace each relationship to its source label.
    labels = dict.fromkeys(label.strip() for label in (seq_type or '').split(';') if label.strip())
    overrides = ASSAY_MAPPING['studies'].get(accession.strip().upper(), {})
    assignments = []
    for original in labels or [None]:
        key = normalize_assay_label(original) if original is not None else ''
        if key in overrides:
            definition = overrides[key]
            status = definition.get('status', 'reviewed')
        elif key in ASSAY_MAPPING['labels']:
            definition = ASSAY_MAPPING['labels'][key]
            status = definition.get('status', 'mapped')
        else:
            status = 'missing' if original is None else 'unknown' if key in UNKNOWN_LABELS else 'unmapped'
            definition = {'type': ASSAY_MAPPING['fallbacks'][status]}
        assignments.append({
            **assay_identity(definition['type']),
            'original_seq_type': original,
            'mapping_status': status,
            'components': [assay_identity(assay) for assay in definition.get('components', ())],
            **({'note': definition['note']} if 'note' in definition else {}),
        })
    return assignments
