"""Export numerical acceptance/charge tables for a fitted residue library."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from .modes import infer_mode_from_library, mode_spec
from .off import read_units
from .qm import digest


def report(project, *, mode=None):
    project = Path(project).resolve()
    params_dir = project / 'parameters'
    resolved_mode = infer_mode_from_library(params_dir) if mode is None else mode
    spec_mode = mode_spec(resolved_mode)
    manifest = json.loads((params_dir / 'manifest.json').read_text())
    rows, records = [], []
    accepted = {'reused_validated_HSA_template', 'RESP_capped_Amber_and_OpenMM_validated'}
    for spec in manifest['templates']:
        row = {k: spec[k] for k in ('name', 'parent', 'context', 'formal_charge', 'status')}
        row['modified_groups'] = '+'.join(spec['modified_groups'])
        if spec['status'] in accepted:
            lib = params_dir / (spec['name'] + '.lib')
            if digest(lib) != spec['library_sha256']:
                raise ValueError('Accepted library checksum differs: ' + spec['name'])
            atoms = read_units(lib)[spec['name']]['atoms']
            charge = math.fsum(a['initial_template_charge_e'] for a in atoms)
            if abs(charge - spec['formal_charge']) > 3e-5:
                raise ValueError('Accepted template net charge differs: ' + spec['name'])
            row.update(atoms=len(atoms), fitted_charge_e=charge,
                       charge_error_e=charge - spec['formal_charge'])
            record = dict(spec)
            fit = project / 'work/fits' / spec['name'] / 'FIT_COMPLETE.json'
            if fit.is_file():
                record['fit'] = json.loads(fit.read_text())
                validation = fit.with_name('VALIDATED_TEMPLATE.json')
                record['export_validation'] = json.loads(validation.read_text())
                for metric in record['fit']['metrics']:
                    row['ESP_relative_RMS_' + metric['conformation']] = metric['relative_RMS']
            records.append(record)
        rows.append(row)
    columns = ['name', 'parent', 'context', 'modified_groups', 'formal_charge', 'fitted_charge_e',
               'charge_error_e', 'atoms', 'ESP_relative_RMS_alpha', 'ESP_relative_RMS_extended', 'status']
    with (params_dir / 'validation_summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    evidence = dict(mode=resolved_mode, catalog_templates=len(rows), accepted_templates=len(records), templates=records)
    (params_dir / 'validation_summary.json').write_text(json.dumps(evidence, indent=2) + '\n')
    if len(records) == len(rows):
        from .openmm_backend import template_xml
        (params_dir / spec_mode.xml_name).write_text(template_xml(params_dir, mode=resolved_mode) + '\n')
    return dict(mode=resolved_mode, catalog_templates=len(rows), accepted_templates=len(records))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path)
    parser.add_argument('--mode', choices=('cationize', 'anionize'), default=None)
    args = parser.parse_args()
    print(json.dumps(report(args.project, mode=args.mode)))
