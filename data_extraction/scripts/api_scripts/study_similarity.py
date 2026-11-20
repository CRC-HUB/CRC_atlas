"""Build the Study Atlas similarity graph from its GEO catalog (requires scikit-learn)."""

# Inputs and outputs
#   Reads crc_geo_search_results_with_design_and_species.csv by default.
#   The catalog needs GSE accessions, titles, sample counts, and overall designs.
#   Writes nodes.csv, edges.csv, and run_info.json in similarity_results.
#   Connections reflect overlap in the study descriptions. The graph groups
#   connected studies and retains isolated ones.
#
# Functions
#   build_graph builds TF-IDF vectors from titles and designs, measures cosine
#   similarity, and selects neighboring studies above the configured threshold.
#   write_graph stages and publishes the node, edge, and settings files.
#   main validates CLI arguments, reads the catalog, and builds the graph.

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity


ROOT = Path(__file__).resolve().parents[2]
CATALOG_NAME = 'crc_geo_search_results_with_design_and_species.csv'
NODE_FIELDS = ('gse', 'title', 'sample_count', 'geo_design_status', 'has_overall_design', 'group')
EDGE_FIELDS = ('source', 'target', 'similarity', 'distance', 'shared_terms')


def build_graph(studies, neighbors, threshold):
    ids = [row['gse'].strip().upper() for row in studies]
    if not ids or len(set(ids)) != len(ids) or any(not re.fullmatch(r'GSE\d+', gse) for gse in ids):
        raise ValueError('The catalog must contain valid, unique GSE accessions.')

    documents = []
    for row in studies:
        title = re.sub(r'^Data from \[GEO[^\n]*\n', '', row['title'], flags=re.I).strip()
        documents.append(' '.join((title, title, row['geo_overall_design'])))
    vectorizer = TfidfVectorizer(stop_words='english', ngram_range=(1, 2), max_df=0.95, sublinear_tf=True)
    matrix = vectorizer.fit_transform(documents)
    similarity = cosine_similarity(matrix)
    np.fill_diagonal(similarity, 0)

    # The union of the top neighbors from each study gives an undirected graph.
    pairs = set()
    for i, scores in enumerate(similarity):
        eligible = np.flatnonzero((scores >= threshold) & (scores > 0))
        nearest = sorted(eligible, key=lambda j: (-scores[j], ids[j]))[:neighbors]
        pairs.update((min(i, j), max(i, j)) for j in nearest)

    sources = [i for i, _ in pairs]
    targets = [j for _, j in pairs]
    adjacency = csr_matrix((np.ones(len(pairs)), (sources, targets)), shape=similarity.shape)
    _, labels = connected_components(adjacency, directed=False)
    components = defaultdict(list)
    for i, label in enumerate(labels):
        components[label].append(i)
    groups = sorted(components.values(), key=lambda group: (-len(group), min(ids[i] for i in group)))
    group_of = {}
    for number, group in enumerate(groups, 1):
        label = f'group_{number:03}' if len(group) > 1 else 'isolated'
        group_of.update((i, label) for i in group)

    nodes = []
    for i, row in enumerate(studies):
        has_design = bool(row['geo_overall_design'].strip())
        nodes.append({
            'gse': ids[i], 'title': row['title'], 'sample_count': row['sample_count'],
            'geo_design_status': row.get('geo_design_status') or ('ok' if has_design else 'not reported'),
            'has_overall_design': has_design, 'group': group_of[i],
        })

    terms = vectorizer.get_feature_names_out()
    edges = []
    for i, j in sorted(pairs, key=lambda pair: (-similarity[pair], ids[pair[0]], ids[pair[1]])):
        score = float(similarity[i, j])
        product = matrix[i].multiply(matrix[j]).tocoo()
        ranked = sorted(zip(product.data, product.col), reverse=True)
        edges.append({
            'source': ids[i], 'target': ids[j], 'similarity': round(score, 6),
            'distance': round(1 - score, 6),
            'shared_terms': '; '.join(terms[index] for _, index in ranked[:5]),
        })

    isolated = sum(len(group) == 1 for group in groups)
    settings = {
        'records': len(nodes),
        'design_errors': sum(node['geo_design_status'].startswith('error') for node in nodes),
        'design_missing': sum(not node['has_overall_design'] for node in nodes),
        'method': 'TF-IDF word and bigram cosine similarity; title repeated twice, overall design once',
        'neighbors_per_node': neighbors, 'minimum_similarity': threshold,
        'edge_rule': 'union of each node’s top-k qualifying neighbors; actual degree may exceed k',
        'group_rule': 'connected components of selected graph; isolated nodes labelled isolated',
        'edges': len(edges), 'groups': len(groups) - isolated, 'isolated': isolated,
        'warning': 'Keyword overlap is not evidence of biological equivalence; connected components may join indirectly. Review high scoring pairs and adjust threshold.',
    }
    return nodes, edges, settings


def write_graph(outdir, nodes, edges, settings):
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=outdir) as temporary:
        stage = Path(temporary)
        for name, fields, rows in (('nodes.csv', NODE_FIELDS, nodes), ('edges.csv', EDGE_FIELDS, edges)):
            with (stage / name).open('w', encoding='utf-8-sig', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerows(rows)
        (stage / 'run_info.json').write_text(json.dumps(settings, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
        for name in ('nodes.csv', 'edges.csv', 'run_info.json'):
            (stage / name).replace(outdir / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=ROOT / CATALOG_NAME)
    parser.add_argument('--outdir', type=Path, default=ROOT / 'similarity_results')
    parser.add_argument('--neighbors', type=int, default=5)
    parser.add_argument('--threshold', type=float, default=0.15)
    args = parser.parse_args()
    if args.neighbors < 1 or not 0 <= args.threshold <= 1:
        parser.error('Neighbors must be positive and the threshold must be between 0 and 1.')

    try:
        with args.input.open(encoding='utf-8-sig', newline='') as stream:
            reader = csv.DictReader(stream)
            if not {'gse', 'title', 'sample_count', 'geo_overall_design'}.issubset(reader.fieldnames or []):
                raise ValueError('The catalog needs gse, title, sample_count, and geo_overall_design columns.')
            nodes, edges, settings = build_graph(list(reader), args.neighbors, args.threshold)
        source = args.input.resolve()
        settings['input'] = source.relative_to(ROOT).as_posix() if source.is_relative_to(ROOT) else source.name
        write_graph(args.outdir, nodes, edges, settings)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f'{error}\n')
    print(f"Saved {len(nodes):,} studies, {len(edges):,} connections, and {settings['isolated']:,} isolated studies.")


if __name__ == '__main__':
    main()
