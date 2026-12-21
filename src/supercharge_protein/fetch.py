"""Retrieve deposited structures and sequence records from public databases."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from http.client import HTTPException
from pathlib import Path
import re
import tempfile
from urllib.error import URLError
from urllib.request import Request, urlopen


def download(url):
    request = Request(url, headers={'User-Agent': 'supercharge-protein/1.0.0'})
    try:
        with urlopen(request, timeout=30) as response:
            content = response.read(25 * 1024 * 1024 + 1)
    except URLError as exc:
        if 'CERTIFICATE_VERIFY_FAILED' in str(exc):
            raise OSError(f'{exc}. This Python has no CA certificates: on python.org macOS builds run '
                          '"Install Certificates.command", or set SSL_CERT_FILE to a trusted bundle.') from exc
        raise
    if len(content) > 25 * 1024 * 1024:
        raise ValueError('Database response exceeds the 25 MiB download limit')
    return content


def _csv(rows, fields):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def _pdb_uniprot_candidates(pdb_text):
    """Extract UniProt cross-references from PDB DBREF / DBREF1 / DBREF2 records."""
    rows = []
    lines = pdb_text.splitlines()
    for index, line in enumerate(lines):
        if line.startswith('DBREF ') and len(line) >= 42 and line[26:32].strip() == 'UNP':
            rows.append(dict(
                chain=line[12:13].strip(),
                pdb_start=line[14:18].strip(),
                pdb_end=line[20:24].strip(),
                uniprot_accession=line[33:41].strip(),
                uniprot_id=line[42:54].strip(),
                uniprot_start=line[55:60].strip(),
                uniprot_end=line[62:67].strip(),
            ))
        elif line.startswith('DBREF1') and len(line) >= 47 and line[26:32].strip() == 'UNP':
            acc = line[47:67].strip()
            unp_start, unp_end = '', ''
            if index + 1 < len(lines) and lines[index + 1].startswith('DBREF2'):
                nxt = lines[index + 1]
                acc = nxt[18:40].strip() or acc
                unp_start = nxt[45:55].strip()
                unp_end = nxt[57:67].strip()
            rows.append(dict(
                chain=line[12:13].strip(),
                pdb_start=line[14:18].strip(),
                pdb_end=line[20:24].strip(),
                uniprot_accession=acc,
                uniprot_id=line[33:47].strip(),
                uniprot_start=unp_start,
                uniprot_end=unp_end,
            ))
    return rows


def _pdb_seqadv_mutations(pdb_text):
    """Extract SEQADV sequence differences and mutations from a PDB header."""
    rows = []
    for line in pdb_text.splitlines():
        if line.startswith('SEQADV') and len(line) >= 49:
            rows.append(dict(
                pdb_id=line[7:11].strip(),
                chain=line[16:17].strip(),
                pdb_residue=line[12:15].strip(),
                pdb_seq_num=line[18:22].strip(),
                database=line[24:28].strip(),
                db_accession=line[29:38].strip(),
                db_residue=line[39:42].strip(),
                db_seq_num=line[43:48].strip(),
                conflict=line[49:].strip(),
            ))
    return rows


def _rcsb_pdb_metadata(pdb_ids, uniprot_accession=None, errors=None):
    """Query RCSB GraphQL API in batches for mutation counts, mutation strings and ligands."""
    if not pdb_ids:
        return {}
    query = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        polymer_entities {
          rcsb_polymer_entity_container_identifiers {
            uniprot_ids
          }
          entity_poly {
            rcsb_mutation_count
          }
          rcsb_polymer_entity {
            pdbx_mutation
          }
        }
        nonpolymer_entities {
          nonpolymer_comp {
            chem_comp {
              id
            }
          }
        }
      }
    }
    """
    result = {}
    unique_ids = [pid.upper() for pid in dict.fromkeys(pdb_ids) if pid]
    try:
        for start in range(0, len(unique_ids), 100):
            batch = unique_ids[start:start + 100]
            payload = json.dumps({'query': query, 'variables': {'ids': batch}}).encode()
            req = Request(
                'https://data.rcsb.org/graphql',
                data=payload,
                headers={'Content-Type': 'application/json', 'User-Agent': 'supercharge-protein/1.0.0'},
            )
            with urlopen(req, timeout=20) as resp:
                data = json.loads(resp.read(10 * 1024 * 1024))
            if errors is not None and data.get('errors'):
                errors.append(f'RCSB GraphQL errors: {data["errors"]}')
            for entry in (data.get('data') or {}).get('entries') or []:
                if not isinstance(entry, dict):
                    continue
                rcsb_id = (entry.get('rcsb_id') or '').upper()
                if not rcsb_id:
                    continue
                polymers = entry.get('polymer_entities') or []
                matched = [
                    p for p in polymers
                    if uniprot_accession and uniprot_accession.upper() in [
                        u.upper() for u in ((p.get('rcsb_polymer_entity_container_identifiers') or {}).get('uniprot_ids') or [])
                    ]
                ] or polymers
                mut_count = 0
                mut_details = []
                for poly in matched:
                    cnt = (poly.get('entity_poly') or {}).get('rcsb_mutation_count')
                    if isinstance(cnt, int):
                        mut_count += cnt
                    mut_str = (poly.get('rcsb_polymer_entity') or {}).get('pdbx_mutation')
                    if mut_str:
                        mut_details.append(str(mut_str).strip())
                ligands = []
                for nonpoly in entry.get('nonpolymer_entities') or []:
                    comp_id = (((nonpoly.get('nonpolymer_comp') or {}).get('chem_comp') or {}).get('id') or '').strip()
                    if comp_id and comp_id not in ligands:
                        ligands.append(comp_id)
                result[rcsb_id] = dict(
                    mutation_count=str(mut_count),
                    mutations='; '.join(dict.fromkeys(mut_details)),
                    ligands=', '.join(ligands),
                )
    except (OSError, HTTPException, ValueError, KeyError, TypeError, AttributeError) as exc:
        # Optional annotations: keep what was retrieved, but say that it is incomplete.
        if errors is not None:
            errors.append(f'{type(exc).__name__}: {exc}')
    return result


class InactiveRecord(ValueError):
    """The accession exists but UniProt no longer provides a sequence for it."""


def _uniprot_records(uniprot_id):
    """Download one UniProt entry and derive its files; raise without side effects."""
    files, sources, messages = {}, {}, []
    url = f'https://rest.uniprot.org/uniprotkb/{uniprot_id}.json'
    raw = download(url)
    try:
        record = json.loads(raw)
        if isinstance(record, dict) and record.get('entryType') == 'Inactive':
            reason = record.get('inactiveReason') or {}
            replaced = ', '.join(reason.get('mergeDemergeTo') or []) or 'none listed'
            messages.append(f'UniProt {uniprot_id} is inactive ({reason.get("inactiveReasonType", "removed")}); '
                            f'replacement accessions: {replaced}.')
            raise InactiveRecord(messages[-1])
        sequence = record['sequence']['value'].upper()
        if not re.fullmatch('[A-Z]+', sequence):
            raise ValueError
    except InactiveRecord:
        raise
    except (ValueError, KeyError, TypeError, AttributeError):
        raise ValueError('The UniProt response does not contain a valid protein sequence') from None
    accession = record.get('primaryAccession', uniprot_id)
    files['uniprot.json'], sources['uniprot.json'] = raw, url
    from .uniprot_disulfides import annotation_rows, ANNOTATION_FIELDS
    disulfides = annotation_rows(record)
    files['disulfides.csv'] = _csv(disulfides, ANNOTATION_FIELDS)
    messages.append(f'UniProt disulfides: {len(disulfides)} annotations saved with canonical numbering and evidence.')
    files['sequence.fasta'] = f'>{accession} canonical sequence\n{sequence}\n'.encode()
    regions = []
    for feature in record.get('features', []):
        kind = feature.get('type')
        if kind not in {'Chain', 'Signal', 'Propeptide'}:
            continue
        location = feature.get('location') or {}
        if not isinstance(location, dict):
            continue
        start = location.get('start') or {}
        end = location.get('end') or {}
        if not isinstance(start, dict) or not isinstance(end, dict):
            continue
        regions.append(dict(type=kind, start=start.get('value'), end=end.get('value'),
            start_modifier=start.get('modifier', 'EXACT'), end_modifier=end.get('modifier', 'EXACT'),
            description=feature.get('description', '')))
    files['sequence_regions.csv'] = _csv(regions,
        ['type', 'start', 'end', 'start_modifier', 'end_modifier', 'description'])
    chains = [r for r in regions if r['type'] == 'Chain']
    if len(chains) == 1:
        chain = chains[0]
        start, end = chain['start'], chain['end']
        if (isinstance(start, int) and isinstance(end, int) and 1 <= start <= end <= len(sequence)
                and chain['start_modifier'] == chain['end_modifier'] == 'EXACT'):
            files['mature.fasta'] = (f'>{accession} annotated chain {start}-{end}\n'
                                    f'{sequence[start-1:end]}\n').encode()
            messages.append(f'Unique annotated mature chain: {start}-{end}; saved separately.')
    candidates = []
    for entry in record.get('uniProtKBCrossReferences', []):
        if entry.get('database') != 'PDB':
            continue
        properties = {p.get('key'): p.get('value') for p in entry.get('properties', [])}
        candidates.append(dict(pdb_id=entry.get('id', ''), method=properties.get('Method', ''),
            resolution=properties.get('Resolution', ''), chains=properties.get('Chains', ''),
            mutation_count='', mutations='', ligands=''))
    errors = []
    rcsb_meta = _rcsb_pdb_metadata([c['pdb_id'] for c in candidates], uniprot_accession=accession, errors=errors)
    if errors:
        messages.append(f'WARNING: RCSB mutation/ligand columns are incomplete ({errors[0]}).')
    for cand in candidates:
        meta = rcsb_meta.get(cand['pdb_id'].upper())
        if meta:
            cand.update(meta)
    files['pdb_candidates.csv'] = _csv(
        candidates,
        ['pdb_id', 'method', 'resolution', 'chains', 'mutation_count', 'mutations', 'ligands'],
    )
    messages.append(f'UniProt: {accession}; canonical sequence {len(sequence)} residues; '
                    f'{len(candidates)} PDB candidates. No structure was selected automatically.')
    return files, sources, messages


def fetch(output, *, pdb_id=None, uniprot_id=None):
    """Save downloaded bytes without choosing a model or altering a sequence."""
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise ValueError('Fetch requires a new directory; existing output is preserved')
    if not pdb_id and not uniprot_id:
        raise ValueError('Provide a PDB ID, a UniProt accession, or both')
    if pdb_id and not re.fullmatch(r'[0-9][A-Za-z0-9]{3}', pdb_id):
        raise ValueError('PDB ID must contain four characters, starting with a digit')
    if uniprot_id and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{1,39}', uniprot_id):
        raise ValueError('Invalid UniProt accession or entry name')
    pdb_id = pdb_id.upper() if pdb_id else None
    uniprot_id = uniprot_id.upper() if uniprot_id else None
    files, sources = {}, {}
    messages = ['Database retrieval; original records are preserved.']
    derived = False
    if pdb_id:
        url = f'https://files.rcsb.org/download/{pdb_id}.pdb'
        raw = download(url)
        text = raw.decode('utf-8')
        atoms = [line for line in text.splitlines()
                 if line.startswith(('ATOM  ', 'HETATM'))]
        try:
            if not atoms or any(len(line) < 54 or not all(math.isfinite(float(line[a:b]))
                    for a, b in ((30, 38), (38, 46), (46, 54))) for line in atoms):
                raise ValueError
        except ValueError:
            raise ValueError('The downloaded record is not a valid PDB coordinate file') from None
        name = f'{pdb_id}.pdb'
        files[name], sources[name] = raw, url
        messages.append(f'PDB: {pdb_id}; deposited chains, models and heterogens retained.')
        seqadv = _pdb_seqadv_mutations(text)
        files['pdb_mutations.csv'] = _csv(
            seqadv,
            ['pdb_id', 'chain', 'pdb_residue', 'pdb_seq_num', 'database', 'db_accession', 'db_residue', 'db_seq_num', 'conflict'],
        )
        messages.append(f'PDB SEQADV sequence differences/mutations: {len(seqadv)} recorded in pdb_mutations.csv.')
        unp_rows = _pdb_uniprot_candidates(text)
        if unp_rows:
            files['uniprot_candidates.csv'] = _csv(
                unp_rows,
                ['chain', 'pdb_start', 'pdb_end', 'uniprot_accession', 'uniprot_id', 'uniprot_start', 'uniprot_end'],
            )
            accessions = sorted({r['uniprot_accession'] for r in unp_rows if r['uniprot_accession']})
            messages.append(f'PDB DBREF UniProt mappings: {", ".join(accessions)} (saved in uniprot_candidates.csv).')
            if not uniprot_id and len(accessions) == 1:
                uniprot_id, derived = accessions[0].upper(), True
                messages.append(f'Automatically retrieving unique mapped UniProt record: {uniprot_id}.')
    if uniprot_id:
        try:
            extra_files, extra_sources, extra_messages = _uniprot_records(uniprot_id)
        except (ValueError, OSError) as exc:
            if not derived:
                raise
            # The PDB was requested explicitly; the mapped UniProt record is a convenience.
            messages.append(f'WARNING: mapped UniProt record {uniprot_id} was not retrieved ({exc}). '
                            'The PDB was saved; pass --uniprot with a current accession if needed.')
            uniprot_id = None
        else:
            files.update(extra_files)
            sources.update(extra_sources)
            messages.extend(extra_messages)
    record = dict(schema_version=1, pdb_id=pdb_id, uniprot_id=uniprot_id,
                  selected_structure=f'{pdb_id}.pdb' if pdb_id else None,
                  sources=sources, files_sha256={name: hashlib.sha256(raw).hexdigest()
                                                for name, raw in files.items()}, messages=messages)
    files['FETCH.json'] = (json.dumps(record, indent=2) + '\n').encode()
    files['fetch.log'] = ('\n'.join(messages) + '\n').encode()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.supercharge-fetch-', dir=output.parent) as tmp:
        staging = Path(tmp)/'record'
        staging.mkdir()
        for name, content in files.items():
            (staging/name).write_bytes(content)
        if output.exists() or output.is_symlink():
            raise ValueError('Fetch output was created by another process; existing files are preserved')
        staging.rename(output)
    return record
