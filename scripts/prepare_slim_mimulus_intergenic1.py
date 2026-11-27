#!/usr/bin/env python3
"""Mimulus vs diffuse experiment with selection at 1% of intergenic bases.

Combines two existing designs without changing either:
  * genes, recombination maps and gene DFEs from the Mimulus design
    (slim_mimulus.py: {weak,same,strong} x {diffuse,mimulus});
  * the fixed 90,000 bp selected-intergenic layout, SLiM element files and
    mutation-rate map from the intergenic1 design (prepare_slim_intergenic1.py).
Selected intergenic bases mutate at mu with the nonsynonymous DFE/dominance
(mutation type m2). Runs with slim_intergenic1_checkpoint.py; its analysis
reports neutral intergenic pi excluding the selected bases, plus selected
intergenic pi separately.

Six conditions x 10 replicates, task blocks of ten in the Mimulus order;
seeds 1,150,000 + task (distinct from the Mimulus run's 1,130,000 + task).

  python scripts/prepare_slim_mimulus_intergenic1.py --out NEW_DIRECTORY
  python scripts/prepare_slim_mimulus_intergenic1.py --out NEW_DIRECTORY --smoke
"""
import argparse
import json
from pathlib import Path
import shutil

MAPS = ['genes.bed', 'genes.slim.tsv', 'recombination.bed', 'recombination.slim.tsv']
INTERGENIC = ['selected_intergenic.bed', 'element_starts.txt', 'element_ends.txt',
              'element_types.txt', 'mutation.slim.tsv']
STRENGTHS = ['weak', 'same', 'strong']
SEED_BASE = 1_150_000
INTERGENIC_KEYS = ['selected_intergenic_fraction', 'selected_intergenic_bp', 'neutral_intergenic_bp',
                   'selected_intergenic_layout_seed', 'selected_intergenic_mutation_rate',
                   'selected_intergenic_DFE', 'intergenic_diversity_definition']


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--mimulus', type=Path, default=Path('results/slim_mimulus_design_20261111'))
    p.add_argument('--intergenic', type=Path, default=Path('results/slim_intergenic1_design_20261110'))
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--smoke', action='store_true', help='tiny N=10, 200-generation inputs (NOT production)')
    a = p.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    tasks = []
    for i, strength in enumerate(STRENGTHS):
        layout = a.intergenic / f'{strength}_broad'
        layout_config = json.loads((layout / 'parameters.json').read_text())
        for k, recmap in enumerate(['diffuse', 'mimulus']):
            condition = f'{strength}_{recmap}'
            src = a.mimulus / condition
            dst = out / condition
            dst.mkdir()
            for name in MAPS:
                shutil.copy2(src / name, dst / name)
            for name in INTERGENIC:
                shutil.copy2(layout / name, dst / name)
            # Gene layout must match the one the intergenic elements were built around.
            assert (dst / 'genes.bed').read_bytes() == (layout / 'genes.bed').read_bytes()
            config = json.loads((src / 'parameters.json').read_text())
            for key in ['N', 'mu', 'dominance', 'gamma_mean_s', 'gamma_shape', 'generations', 'sample_diploids']:
                assert config[key] == layout_config[key], (condition, key)
            config.update({key: layout_config[key] for key in INTERGENIC_KEYS})
            config.update(condition=condition, replicates=10, checkpoints=True, checkpoint_interval=1000,
                          source_mimulus_design=str(a.mimulus.resolve()),
                          source_intergenic_layout=str(layout.resolve()))
            if a.smoke:
                config.update(N=10, generations=200, sample_diploids=10, smoke_test=True)
            with (dst / 'parameters.json').open('x') as f:
                json.dump(config, f, indent=2)
            block = 2 * i + k
            tasks += [dict(task_id=10 * block + j, condition=condition, replicate=j + 1,
                           seed=SEED_BASE + 10 * block + j) for j in range(10)]
    assert len(tasks) == 60 and len({t['seed'] for t in tasks}) == 60
    with (out / 'tasks.json').open('x') as f:
        json.dump(tasks, f, indent=2)
    print(f'Prepared 6 conditions x 10 replicates in {out}' + (' (SMOKE inputs)' if a.smoke else ''))


if __name__ == '__main__':
    main()
