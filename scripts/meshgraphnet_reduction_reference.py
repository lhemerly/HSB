#!/usr/bin/env python3
"""Frozen untrained MGN reference with hubs, isolated nodes and degree boundaries."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import torch
from meshgraphnet_reference import SCHEMA, evaluate, make_model, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(2)
    n = 4099
    i = torch.arange(n, dtype=torch.float32)
    xyz = torch.stack([torch.sin(i*.017), torch.cos(i*.023), (i % 47)/47], dim=1)
    features = torch.cat([xyz, xyz.square(), torch.sin(xyz*3.1), torch.cos(xyz*2.7)], dim=1)
    degrees = [0, 1, 2, 3, 4, 5, 8, 9, 16, 17, 31, 32, 33, 63, 64, 65,
               127, 128, 129, 255, 256, 257, 511, 512, 513, 1023, 1024]
    sets = []
    for k, name in enumerate(['mesh', 'context']):
        pairs = []
        for node in range(n-1):
            degree = degrees[node] if node < len(degrees) else (1 if node % 3 else 0)
            # Edge types have different hubs and isolated-node patterns. Includes
            # duplicates/self edges and deliberately non-grouped record order.
            target = node if k == 0 else n-2-node
            for j in range(degree):
                pairs.append([(target + (j % 7)) % (n-1), target])
        pairs = pairs[::2] + pairs[1::2][::-1]
        index = torch.tensor(pairs, dtype=torch.long)
        delta = xyz[index[:, 0]]-xyz[index[:, 1]]
        attrs = torch.cat([delta, torch.linalg.vector_norm(delta, dim=1, keepdim=True)], dim=1)
        sets.append({'name': name, 'edges': pairs, 'features': matrix(attrs)})
    graph = {'schema': SCHEMA, 'nodes': matrix(features), 'edge_sets': sets}
    model = make_model()
    for name, value in [('model', model), ('graph', graph)]:
        (args.output/(name+'.json')).write_text(json.dumps(value, separators=(',', ':'))+'\n')
    stages = []

    def emit(stage, values):
        name = f'stage-{len(stages):02}.f32'
        array = values.numpy().astype('<f4')
        content = array.tobytes()
        (args.output/name).write_bytes(content)
        stages.append({'stage': stage, 'file': name, 'shape': list(array.shape),
                       'sha256': hashlib.sha256(content).hexdigest()})

    evaluate(model, graph, emit)
    result = {'schema': SCHEMA, 'kind': 'procedural_hub_multigraph_authored_untrained_coefficients',
              'torch': torch.__version__, 'numpy': np.__version__, 'nodes': n,
              'edges': [len(s['edges']) for s in sets], 'trace': stages,
              'tested_degrees': degrees, 'scientific_accuracy_evaluation': False,
              'source_sha256': {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in [Path(__file__), Path(__file__).with_name('meshgraphnet_reference.py')]}}
    (args.output/'reference.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'trace'}))


if __name__ == '__main__':
    main()
