"""CLI adapters for roadmap tools. Algorithms and I/O contracts stay importable."""
import heapq, json, math, os, sys
from contextlib import closing, nullcontext; from dataclasses import asdict

from seqlib.alignment import align_records
from seqlib.ambiguity_candidates import MODES, generate_candidates, select_representatives
from seqlib.anchor_matcher import find_matches, normalize_sequence
from seqlib.result_summary import summarize_csv
from seqlib.rna_neighbors import neighbors
from seqlib.structured_readers import strict_json
from seqlib.transcript_regions import transcript_regions
from seqlib.stockholm import annotated_matches
from seqlib.sequence_patterns import load_patterns
from seqlib.sequence_readers import read_sequences, discover_sequences, SEQUENCE_FORMATS
from seqlib.streaming_matcher import match_large_file
from seqlib.result_summary import integer
from seqlib.sequence_analysis import nucleotide_features, marker_clues, fold_rna, translate_nucleotide
from seqlib.sequence_preprocess import preprocess, export_records
from seqlib.protein_ionization import ionization
from seqlib.structure_tools import parse_structure, geometry, structure_graph
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_validation import verify_vacuum_structure
from seqlib.vacuum_reference import (isolated_pair_reference, bracketed_pair_minimum,
                                     isolated_pair_energy_bounds)
from seqlib.acquisition import Client
from seqlib.jev_adapter import JevClassifier
from seqlib.sequence_router import route_item
from seqlib.wave import sample_wave


def dump(value, indent=None):
    """Deterministic JSON line(s): sorted keys, UTF-8 text, no NaN; compact unless ``indent``."""
    return json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False, indent=indent,
                      separators=None if indent else (',', ':')) + '\n'


def _record_ref(record):
    return {'id': record.id, 'source': record.source, 'provenance': asdict(record.provenance)}


def records(args):
    options = {key: getattr(args, key) for key in ('sequence_column', 'id_column', 'description_column',
                                                   'sequence_path', 'id_path', 'description_path')}
    return read_sequences(sys.stdin if args.file == '-' else args.file,
                          format=args.input_format, **options)


def match_documents(args):
    integer(args.max_matches, "max_matches", 1)
    if args.patterns:
        if args.left is not None or args.right is not None or args.min_gap is not None or args.max_gap is not None or args.iupac or args.strand != '+':
            raise ValueError('--patterns cannot be combined with inline pattern options')
        with open(args.patterns, encoding='utf-8') as handle:
            text = handle.read(1024 * 1024 + 1)
        if len(text) > 1024 * 1024:
            raise ValueError('pattern file exceeds 1 Mi characters')
        patterns = load_patterns(text)
    else:
        if args.left is None or args.right is None:
            raise ValueError('match requires --patterns or both --left and --right')
        patterns = [{'id': 'inline', 'left': args.left, 'right': args.right,
                     'min_gap': args.min_gap or 0, 'max_gap': args.max_gap, 'iupac': args.iupac,
                     'strand': args.strand, 'max_matches': args.max_matches}]
        # Validate even on an empty input, before opening the reader.
        find_matches('', **{k: v for k, v in patterns[0].items() if k != 'id'})
    with closing(records(args)) as inputs:
        for record in inputs:
            for pattern in patterns:
                options = {k: v for k, v in pattern.items() if k != 'id'}
                # CLI cap also applies to packs, never silently overrides a smaller pack limit.
                options['max_matches'] = min(options.get('max_matches', args.max_matches), args.max_matches)
                result = find_matches(record.sequence, **options)
                yield {'schema': 'sequence-matches/1', 'pattern_id': pattern['id'],
                       'record': {'id': record.id, 'description': record.description,
                                  'source': record.source, 'provenance': asdict(record.provenance),
                                  'metadata': record.metadata}, 'result': result}


def _output(documents, jsonl):
    if jsonl:
        def lines():
            with closing(documents):
                for doc in documents:
                    yield dump(doc)
        return lines()
    with closing(documents) as docs:
        first = next(docs, None)
        if first is None or next(docs, None) is not None:
            raise ValueError('--json requires exactly one result; use --jsonl')
        return dump(first)


def ranked_matches(documents, top, *, classifier=None, objective=None, threshold=None):
    """Shortlist matching record/pattern pairs, retaining only top summaries."""
    integer(top, 'top', 1)
    if classifier is not None:
        if not isinstance(objective, str) or not objective.strip():
            raise ValueError('Jev review requires a nonempty --objective')
        if type(threshold) not in (float, int) or not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError('Jev review requires --min-confidence in [0, 1]')

    scanned = matched = 0

    def summaries():
        nonlocal scanned, matched
        for doc in documents:
            scanned += 1
            hits = doc['result']['matches']
            if not hits:
                continue
            matched += 1
            record = doc['record']
            yield {'record_id': record['id'], 'source': record['source'],
                   'record_index': record['provenance']['record_index'],
                   'pattern_id': doc['pattern_id'], 'match_count': len(hits),
                   'record_length': doc['result']['sequence_length'],
                   'first_span': hits[0]['span']}

    rows = heapq.nlargest(top, summaries(), key=lambda row: row['match_count'])
    if classifier is not None:
        for row in rows:
            item = {'kind': 'analysis', 'objective': objective, 'pattern_id': row['pattern_id'],
                    'match_count': row['match_count'], 'record_length': row['record_length']}
            decision = route_item(item, classifier=classifier, threshold=threshold)
            row['review'] = {key: decision[key] for key in ('decision', 'confidence', 'reason')}

        def priority(row):
            review = row['review']
            if review['reason'] == 'threshold-met':
                if review['decision'] == 'yes':
                    return (0, -review['confidence'])
                return (2, review['confidence'])
            return (1, 0)

        rows.sort(key=priority)
    return {'schema': 'match-shortlist/1', 'scanned_pairs': scanned, 'matching_pairs': matched,
            'omitted_matching_pairs': matched - len(rows), 'results': rows}


def run_base_neighbors(args):
    if bool(args.structure) != bool(args.mapping):
        raise ValueError('--structure and --mapping are required together')
    if not args.structure and (args.structure_format or args.cutoff is not None):
        raise ValueError('--structure-format and --cutoff require coordinates')
    structure = mapping = None
    if args.structure:
        with open(args.structure, encoding='utf-8') as handle:
            structure = parse_structure(handle.read(), format=args.structure_format or 'pdb')
        with open(args.mapping, encoding='utf-8') as handle:
            mapping = strict_json(handle.read())
    source = nullcontext(sys.stdin) if args.file == '-' else open(args.file, encoding='utf-8')
    with source as handle:
        result = neighbors(handle, args.record, args.position, structure=structure, mapping=mapping,
                           cutoff=4.0 if args.cutoff is None else args.cutoff)
    return dump(result), 0


def run_transcript_search(args):
    query = args.query
    query_id = None
    if args.query_record and not args.query_file:
        raise ValueError('--query-record requires --query-file')
    if args.query_file:
        with closing(read_sequences(args.query_file)) as inputs:
            selected = (r for r in inputs if args.query_record is None or r.id == args.query_record)
            record = next(selected, None)
            if record is None or next(selected, None) is not None:
                raise ValueError('--query-file must select exactly one record; use --query-record ID')
            query, query_id = record.sequence, record.id
    query = normalize_sequence(query).sequence
    start, end = args.query_span or (1, len(query))
    if not 1 <= start <= end <= len(query):
        raise ValueError('--query-span must be within the ungapped query (1-based inclusive)')
    query = query[start - 1:end]
    results = []
    with closing(records(args)) as inputs:
        for record in inputs:
            result = transcript_regions(query, record.sequence, min_score=args.min_score, top=args.top)
            for direction in ('similar', 'reverse_complement'):
                for hit in result[direction]['hits']:
                    hit['query_record_span'] = [p + start - 1 for p in hit['query_span']]
            result['record'] = {**_record_ref(record), 'description': record.description,
                                'metadata': record.metadata}
            results.append(result)
    if not results:
        raise ValueError('no target records')
    # Stable on ties, preserving the input order (and each record's provenance).
    def best_score(result):
        return max((group['hits'][0]['score'] for group in
                    (result['similar'], result['reverse_complement']) if group['hits']), default=0)
    results.sort(key=best_score, reverse=True)
    return dump({'schema': 'transcript-search/1', 'coordinate_convention': '1-based-inclusive',
                 'query_id': query_id, 'query_region': [start, end], 'query_sequence': query.replace('T', 'U'),
                 'records_searched': len(results), 'results': results}), 0


def run_align(args):
    source = sys.stdin if args.file == '-' else args.file
    with closing(read_sequences(source, format='fasta')) as inputs:
        rows = align_records((record.id, record.sequence) for record in inputs)
    if args.format == 'fasta':
        return ''.join(f'>{name}\n{seq}\n' for name, seq in rows.items()), 0
    body = ''.join(f'{name} {seq}\n' for name, seq in rows.items())
    coverage = ''.join('.' if '-' in column else '*' for column in zip(*rows.values()))
    return f'# STOCKHOLM 1.0\n{body}#=GC coverage {coverage}\n//\n', 0


def run_annotated_match(args):
    source = nullcontext(sys.stdin) if args.file == '-' else open(args.file, encoding='utf-8')
    with source as handle:
        result = annotated_matches(handle, track=args.track, left=args.left, right=args.right,
                                   min_gap=args.min_gap, max_gap=args.max_gap)
    return dump(result), 0


def run_match(args):
    if args.jev_model is None and (args.objective is not None or args.min_confidence is not None):
        raise ValueError('--objective and --min-confidence require --jev-model')
    if args.jev_model is not None and args.top is None:
        raise ValueError('--jev-model requires --top')
    if args.top is not None:
        if args.chunk_size is not None or args.jsonl:
            raise ValueError('--top produces one JSON report; omit --jsonl and --chunk-size')
        classifier = None
        if args.jev_model is not None:
            classifier = JevClassifier(model=args.jev_model, api_key=os.environ.get('JEV_API_KEY'))
        with closing(match_documents(args)) as docs:
            report = ranked_matches(docs, args.top, classifier=classifier,
                                    objective=args.objective, threshold=args.min_confidence)
        if classifier is not None:
            report['model'] = args.jev_model
            report['min_confidence'] = args.min_confidence
            report['objective'] = args.objective
        return dump(report), 0
    if args.chunk_size is not None:
        if args.patterns or not args.jsonl or args.input_format not in ("fasta", "fastq", "text"):
            raise ValueError("--chunk-size requires inline anchors, --jsonl and explicit fasta/fastq/text --input-format")
        if any(getattr(args, key) is not None for key in ("sequence_column", "id_column", "description_column", "sequence_path", "id_path", "description_path")):
            raise ValueError("column/path options do not apply to chunk mode")
        if args.left is None or args.right is None:
            raise ValueError("chunk mode requires --left and --right")
        events = match_large_file(sys.stdin if args.file == "-" else args.file, args.left, args.right,
                                  format=args.input_format, chunk_size=args.chunk_size,
                                  min_gap=args.min_gap or 0, max_gap=args.max_gap, iupac=args.iupac,
                                  strand=args.strand, max_matches=args.max_matches)
        return _output(events, True), 0
    return _output(match_documents(args), args.jsonl), 0


def run_candidates(args):
    if args.targets and args.mode in ('preserve', 'regex'):
        raise ValueError('representative selection requires concrete candidate generation')
    if args.rank is not None and not args.targets:
        raise ValueError('--rank requires --targets')
    targets = None
    if args.targets:
        with closing(read_sequences(args.targets)) as target_records:
            targets=[]
            for target in target_records:
                if len(targets)>=10000: raise ValueError('target limit exceeded')
                targets.append(target.sequence)
    def documents():
        with closing(records(args)) as inputs:
            for record in inputs:
                report = generate_candidates(record.sequence, mode=args.mode, limit=args.limit, seed=args.seed)
                if targets is not None:
                    report['representatives'] = select_representatives(report['candidates'], targets, rank=8 if args.rank is None else args.rank, seed=args.seed)
                report['record'] = _record_ref(record)
                yield report
    return _output(documents(), args.jsonl), 0


def run_summary(args):
    return dump(summarize_csv(args.file, gap_merge=args.gap_merge, top=args.top,
                              coordinate_convention=args.coordinates, sequence_length=args.sequence_length)), 0


def reader_arguments(parser):
    parser.add_argument('file', help='sequence file, or - for decoded stdin')
    parser.add_argument('--input-format', choices=('fasta', 'fastq', 'text', 'csv', 'tsv', 'json', 'jsonl', 'genbank'))
    for name in ('sequence-column', 'id-column', 'description-column', 'sequence-path', 'id-path', 'description-path'):
        parser.add_argument('--' + name)


def output_arguments(parser):
    output = parser.add_mutually_exclusive_group()
    output.add_argument('--jsonl', action='store_true', help='stream one JSON document per result')
    output.add_argument('--json', action='store_true', help='require one result (default)')


def run_wave(args):
    components = [{"frequency_hz": f, "amplitude": a, "phase_rad": phase}
                  for f, a, phase in args.component]
    return dump(sample_wave(components, sample_rate_hz=args.sample_rate,
                            samples=args.samples, offset=args.offset)), 0


def add_commands(groups):
    wave = groups.add_parser('wave', help='sample a bounded sinusoidal superposition as JSON')
    wave.add_argument('--sample-rate', type=float, required=True, help='sample rate [Hz]')
    wave.add_argument('--samples', type=int, required=True)
    wave.add_argument('--component', type=float, nargs=3, action='append', required=True,
                      metavar=('HZ', 'AMPLITUDE', 'PHASE_RAD'))
    wave.add_argument('--offset', type=float, default=0)
    wave.set_defaults(handler=run_wave)
    discover = groups.add_parser('discover', help='list candidate sequence inputs by filename; no content validation')
    discover.add_argument('root')
    discover.add_argument('--format', dest='formats', action='append', choices=SEQUENCE_FORMATS)
    discover.add_argument('--pattern', action='append', help='basename/relative-path glob; repeat for OR')
    discover.add_argument('--exclude', action='append', help='basename/relative-path glob to drop; repeat for OR')
    discover.add_argument('--no-recursive', action='store_true')
    discover.add_argument('--include-hidden', action='store_true')
    discover.add_argument('--max-files', type=int, default=10000)
    discover.set_defaults(handler=run_discover)
    for command, operation in (('nucleotide-features', 'nucleotide'), ('rna-fold', 'rna'), ('preset', 'preset'), ('protein-ionization', 'ionization'), ('translate', 'translate')):
        analysis = groups.add_parser(command)
        reader_arguments(analysis)
        output_arguments(analysis)
        analysis.set_defaults(handler=run_analysis, operation=operation)
        if operation == 'nucleotide':
            analysis.add_argument('--alphabet', choices=('dna', 'rna'), default='dna')
            analysis.add_argument('--k', type=int, default=2)
            analysis.add_argument('--codon-frame', type=int)
        elif operation == 'ionization':
            analysis.add_argument('--ph', type=float, default=7.0)
        elif operation == 'rna':
            analysis.add_argument('--min-loop', type=int, default=3)
            analysis.add_argument('--max-length', type=int, default=300)
            analysis.add_argument('--no-wobble', action='store_true')
        elif operation == 'translate':
            analysis.add_argument('--frame', default='0', help='reading frame offset: 0, 1, 2 or all (default: 0)')
            analysis.add_argument('--strand', choices=('+', '-', 'both'), default='+', help='strand: +, - or both (default: +)')
            analysis.add_argument('--to-stop', action='store_true', help='stop translation at first stop codon')
            analysis.add_argument('--table', type=int, default=1, help='NCBI genetic code table (default: 1)')
        else:
            analysis.add_argument('--kind', choices=('poly-a', 'tsd', 'str', 'snp'), required=True)
            analysis.add_argument('--motif')
            analysis.add_argument('--min-length', type=int, default=6)
            analysis.add_argument('--position', type=int)
            analysis.add_argument('--allele')
            analysis.add_argument('--repeat-length', type=int, default=4)
            analysis.add_argument('--min-gap', type=int, default=0)
            analysis.add_argument('--max-gap', type=int, default=100)
            analysis.add_argument('--max-results', type=int, default=10000)
    prep = groups.add_parser('preprocess', help='normalize/filter/deduplicate with a required transform receipt')
    reader_arguments(prep)
    prep.add_argument('--alphabet', choices=('dna', 'rna', 'protein'), default='dna')
    prep.add_argument('--normalize-ut', action='store_true')
    prep.add_argument('--deduplicate', choices=('none', 'id', 'sequence'), default='none')
    prep.add_argument('--min-length', type=int, default=1)
    prep.add_argument('--max-length', type=int)
    prep.add_argument('--max-ambiguity', type=float, default=1.0)
    prep.add_argument('--aligned', action='store_true')
    prep.add_argument('--motif')
    prep.add_argument('--export-format', choices=('fasta', 'jsonl', 'mega'), default='fasta')
    prep.add_argument('--receipt', required=True, help='new JSON file for transformation evidence')
    prep.set_defaults(handler=run_preprocess)
    transcripts = groups.add_parser('transcript-search', help='find similar and complementary local RNA regions')
    reader_arguments(transcripts)
    query_source = transcripts.add_mutually_exclusive_group(required=True)
    query_source.add_argument('--query', help='5-prime to 3-prime query sequence')
    query_source.add_argument('--query-file', help='one sequence record to use as the query')
    transcripts.add_argument('--query-record', help='select a unique record ID from --query-file')
    transcripts.add_argument('--query-span', type=int, nargs=2, metavar=('START', 'END'),
                             help='select a region of the query, 1-based inclusive')
    transcripts.add_argument('--min-score', type=int, help='minimum local alignment score (default up to 12)')
    transcripts.add_argument('--top', type=int, default=10, help='local regions per direction per target')
    transcripts.set_defaults(handler=run_transcript_search)

    base = groups.add_parser('base-neighbors', help='inspect the neighbours of one aligned RNA residue')
    base.add_argument('file', help='one Stockholm alignment, or - for stdin')
    base.add_argument('--record', required=True)
    base.add_argument('--position', type=int, required=True, help='1-based ungapped position')
    base.add_argument('--structure', help='coordinate file')
    base.add_argument('--structure-format', choices=('pdb', 'cif'), help='default: pdb')
    base.add_argument('--mapping', help='JSON mapping for the selected record, model and chain')
    base.add_argument('--cutoff', type=float, help='base N/O distance in angstrom (default: 4)')
    base.set_defaults(handler=run_base_neighbors)

    align = groups.add_parser('align', help='generate a global alignment from unaligned nucleotide FASTA')
    align.add_argument('file', help='multi-record FASTA, or - for stdin')
    align.add_argument('--format', choices=('stockholm', 'fasta'), default='stockholm')
    align.set_defaults(handler=run_align)

    annotated = groups.add_parser('annotated-match', help='search a Stockholm alignment with column annotations')
    annotated.add_argument('file', help='one Stockholm 1.0 alignment, or - for stdin')
    annotated.add_argument('--track', default='SS_cons', help='column annotation name (default: SS_cons)')
    annotated.add_argument('--left', required=True)
    annotated.add_argument('--right', required=True)
    annotated.add_argument('--min-gap', type=int, default=0)
    annotated.add_argument('--max-gap', type=int)
    annotated.set_defaults(handler=run_annotated_match)

    match = groups.add_parser('match', help='search sequence records using anchors or a JSON pattern pack')
    reader_arguments(match)
    output_arguments(match)
    match.add_argument('--chunk-size', type=int, help='bounded single-record mode; explicit fasta/fastq/text and --jsonl')
    match.add_argument('--patterns', help='sequence-patterns/1 JSON file')
    match.add_argument('--left')
    match.add_argument('--right')
    match.add_argument('--min-gap', type=int)
    match.add_argument('--max-gap', type=int)
    match.add_argument('--iupac', action='store_true')
    match.add_argument('--strand', choices=('+', '-', 'both'), default='+')
    match.add_argument('--max-matches', type=int, default=10000)
    match.add_argument('--top', type=int, help='show up to N matching record/pattern pairs, most hits first')
    match.add_argument('--jev-model', help='opt in to Jev review of shortlisted summaries using JEV_API_KEY')
    match.add_argument('--objective', help='review question context sent with shortlisted summaries')
    match.add_argument('--min-confidence', type=float, help='minimum Choice confidence to move a yes/no result')
    match.set_defaults(handler=run_match)
    candidates = groups.add_parser('candidates', help='preserve, regex, exhaustive, sample or pairwise IUPAC candidates')
    reader_arguments(candidates)
    output_arguments(candidates)
    candidates.add_argument('--mode', choices=MODES, default='preserve')
    candidates.add_argument('--limit', type=int, default=10000)
    candidates.add_argument('--seed', type=int, default=0)
    candidates.add_argument('--targets', help='optional sequence file for approximate representative selection')
    candidates.add_argument('--rank', type=int)
    candidates.set_defaults(handler=run_candidates)
    helix = groups.add_parser('dna-helix', help='ideal DNA double-helix residue guides without PDB')
    helix.add_argument('sequence', help='uppercase DNA in 5-to-3 order')
    helix.add_argument('--radius-angstrom', type=float, default=10.)
    helix.add_argument('--rise-angstrom', type=float, default=3.4)
    helix.add_argument('--bases-per-turn', type=float, default=10.5)
    helix.set_defaults(handler=run_dna_helix)
    peptide = groups.add_parser('protein-backbone', help='ideal protein N/CA/C/O backbone from sequence')
    protein_inputs = peptide.add_mutually_exclusive_group(required=True)
    protein_inputs.add_argument('sequence', nargs='?')
    protein_inputs.add_argument('--fasta', help='exactly one protein FASTA record')
    peptide.add_argument('--phi', type=float, default=-120.)
    peptide.add_argument('--psi', type=float, default=140.)
    peptide.add_argument('--omega', type=float, default=180.)
    peptide.set_defaults(handler=run_protein_backbone)
    templates = groups.add_parser('protein-templates', help='prepare all 20 canonical CCD heavy-atom templates')
    template_inputs = templates.add_mutually_exclusive_group(required=True)
    template_inputs.add_argument('--ccd-dir')
    template_inputs.add_argument('--fetch', action='store_true')
    templates.add_argument('--cache', default='.cache/structures/ccd')
    templates.add_argument('--offline', action='store_true')
    templates.set_defaults(handler=run_protein_templates)
    heavy = groups.add_parser('protein-heavy', help='assemble an idealized peptide with CCD side chains')
    heavy_inputs = heavy.add_mutually_exclusive_group(required=True)
    heavy_inputs.add_argument('sequence', nargs='?')
    heavy_inputs.add_argument('--fasta')
    heavy.add_argument('--templates', required=True)
    heavy.add_argument('--phi', type=float, default=-120.)
    heavy.add_argument('--psi', type=float, default=140.)
    heavy.add_argument('--omega', type=float, default=180.)
    heavy.add_argument('--max-anchor-error', type=float, default=.35)
    heavy.set_defaults(handler=run_protein_heavy)
    structure = groups.add_parser('structure', help='bounded PDB/mmCIF coordinate geometry')
    structure.add_argument('file')
    structure.add_argument('--input-format', choices=('cif', 'pdb'), default='cif')
    structure.add_argument('--max-atoms', type=int, default=20000)
    structure.add_argument('--cutoff', type=float, default=4.0)
    structure.add_argument('--top', type=int, default=100)
    structure.add_argument('--output', choices=('geometry', 'graph'), default='geometry')
    structure.add_argument('--model', help='coordinate model to inspect (required for multi-model graph output)')
    structure.set_defaults(handler=run_structure)
    assignment = groups.add_parser('protein-forcefield', help='compile explicit typed parameters for an idealized protein model')
    assignment.add_argument('file', help='SSIS idealized protein model JSON')
    assignment.add_argument('--library', required=True, help='protein-forcefield-library/1 JSON')
    assignment.add_argument('--selection', required=True, help='explicit residue variants and impropers')
    assignment.add_argument('--evaluate', action='store_true', help='evaluate the bounded idealized model only')
    assignment.set_defaults(handler=run_protein_forcefield)
    vacuum = groups.add_parser('vacuum', help='single-point vacuum molecular mechanics from known coordinates and explicit parameters')
    vacuum.add_argument('file', help='PDB or mmCIF coordinate file')
    vacuum.add_argument('--input-format', choices=('pdb', 'cif'), default='cif')
    vacuum.add_argument('--parameters', required=True, help='vacuum-forcefield/1 JSON (charges, LJ and bonds)')
    vacuum.add_argument('--model', help='coordinate model ID; required when multiple models are present')
    vacuum.add_argument('--verify-gradient', action='store_true',
                        help='verify every Cartesian gradient via central differences')
    vacuum.add_argument('--gradient-step-nm', type=float, default=1e-6,
                        help='finite-difference step in nm (requires --verify-gradient)')
    vacuum.set_defaults(handler=run_vacuum)
    pair_ref = groups.add_parser(
        'pair-reference',
        help='independent isolated two-site Coulomb/LJ radial oracle (no structure)'
    )
    pair_ref.add_argument('--parameters', required=True,
                          help='vacuum-forcefield/1 JSON containing exactly two unbonded sites')
    pair_target = pair_ref.add_mutually_exclusive_group(required=True)
    pair_target.add_argument('--distance-nm', type=float)
    pair_target.add_argument('--energy-range-nm', nargs=2, type=float, metavar=('LOW', 'HIGH'),
                             help='analytic energy envelope over a closed distance interval')
    pair_ref.add_argument('--bracket-nm', nargs=2, type=float, metavar=('LOW', 'HIGH'),
                          help='optional explicit radial minimum bracket, nm')
    pair_ref.set_defaults(handler=run_pair_reference)
    fetch = groups.add_parser('fetch', help='explicit optional NCBI/RCSB acquisition (uses network)')
    fetch.add_argument('--operation', choices=('search', 'summary', 'records'), required=True)
    fetch.add_argument('--database', choices=('pubmed','nuccore','protein','structure'), default='pubmed')
    fetch.add_argument('--ids', nargs='+')
    fetch.add_argument('--query')
    fetch.add_argument('--format', choices=('fasta','genbank','cif','pdb'),
                       help='records only: fasta/genbank for sequences (default fasta), '
                            'cif/pdb for one RCSB structure (default cif)')
    fetch.add_argument('--timeout', type=float, default=15)
    fetch.add_argument('--max-bytes', type=int, default=8*1024*1024)
    fetch.add_argument('--limit', type=int, default=100)
    fetch.add_argument('--email')
    fetch.set_defaults(handler=run_fetch)
    summary = groups.add_parser('summarize-hits', help='add a bounded summary of a legacy hit CSV')
    summary.add_argument('file')
    summary.add_argument('--gap-merge', type=int, default=10000)
    summary.add_argument('--top', type=int, default=10)
    summary.add_argument('--sequence-length', type=int)
    summary.add_argument('--coordinates', choices=('0-based-half-open', '1-based-inclusive'), default='0-based-half-open')
    summary.set_defaults(handler=run_summary)


def run_discover(args):
    report = discover_sequences(args.root, formats=args.formats or (), patterns=args.pattern or ('*',), exclude=args.exclude or (),
                                recursive=not args.no_recursive, include_hidden=args.include_hidden,
                                max_files=args.max_files)
    return dump(report), 2 if report['truncated'] else 0


def run_analysis(args):
    def documents():
        with closing(records(args)) as inputs:
            for record in inputs:
                if args.operation == 'nucleotide':
                    report = nucleotide_features(record.sequence, alphabet=args.alphabet, k=args.k, codon_frame=args.codon_frame)
                elif args.operation == 'ionization':
                    report = ionization(record.sequence, ph=args.ph)
                elif args.operation == 'rna':
                    report = fold_rna(record.sequence, min_loop=args.min_loop, max_length=args.max_length, wobble=not args.no_wobble)
                elif args.operation == 'translate':
                    frame = args.frame
                    if frame != 'all':
                        try:
                            frame = int(frame)
                        except ValueError:
                            pass
                    report = translate_nucleotide(record.sequence, frame=frame, table=args.table,
                                                  strand=args.strand, to_stop=args.to_stop)
                else:
                    report = marker_clues(record.sequence, kind=args.kind, motif=args.motif, min_length=args.min_length,
                                          position=args.position, allele=args.allele, repeat_length=args.repeat_length,
                                          min_gap=args.min_gap, max_gap=args.max_gap, max_results=args.max_results)
                report['record'] = _record_ref(record)
                yield report
    return _output(documents(), args.jsonl), 0


def run_preprocess(args):
    with closing(records(args)) as inputs:
        output, receipt = preprocess(inputs, alphabet=args.alphabet, normalize_ut=args.normalize_ut,
                                     deduplicate=args.deduplicate, min_length=args.min_length,
                                     max_length=args.max_length, max_ambiguity=args.max_ambiguity,
                                     aligned=args.aligned or args.export_format == 'mega', motif=args.motif)
    body = export_records(output, format=args.export_format, alphabet=args.alphabet)
    # Explicit receipt path uses exclusive creation, protecting existing evidence.
    with open(args.receipt, 'x', encoding='utf-8') as handle:
        handle.write(dump(receipt))
    return body, 0


def run_protein_forcefield(args):
    from seqlib.protein_forcefield import compile_protein_forcefield, evaluate_parameterized_protein
    def read(path):
        with open(path, encoding='utf-8') as handle:
            raw=handle.read(16*1024*1024+1)
        if len(raw)>16*1024*1024:
            raise ValueError('force-field JSON exceeds 16 Mi characters')
        return strict_json(raw)
    model,library,selection=(read(p) for p in (args.file,args.library,args.selection))
    if args.evaluate:
        return dump(evaluate_parameterized_protein(model,library,selection)),0
    result=compile_protein_forcefield(model,library,selection)
    return dump(result),0 if result['coverage_complete'] else 2


def run_vacuum(args):
    with open(args.file, encoding='utf-8') as handle:
        source = handle.read(16 * 1024 * 1024 + 1)
    if len(source) > 16 * 1024 * 1024:
        raise ValueError('structure exceeds 16 Mi characters')
    with open(args.parameters, encoding='utf-8') as handle:
        text = handle.read(1024 * 1024 + 1)
    if len(text) > 1024 * 1024:
        raise ValueError('parameter JSON exceeds 1 Mi characters')
    params = strict_json(text)
    structure = parse_structure(source, format=args.input_format, max_atoms=20000)
    result = vacuum_evaluate(structure, params, model=args.model)
    if not args.verify_gradient:
        if args.gradient_step_nm != 1e-6:
            raise ValueError('--gradient-step-nm requires --verify-gradient')
        return dump(result), 0
    check = verify_vacuum_structure(structure, params, model=args.model,
                                    step_nm=args.gradient_step_nm)
    return dump({"schema": "vacuum-validated-evaluation/1",
                 "evaluation": result, "gradient_validation": check}), (
        0 if check["passed"] else 2
    )


def run_pair_reference(args):
    """Expose SSIS's independent two-site oracle without an experiment runner."""
    with open(args.parameters, encoding='utf-8') as handle:
        raw = handle.read(1024 * 1024 + 1)
    if len(raw) > 1024 * 1024:
        raise ValueError('parameter JSON exceeds 1 Mi characters')
    params = strict_json(raw)
    if type(params) is not dict or params.get('schema') != 'vacuum-forcefield/1':
        raise ValueError('expected vacuum-forcefield/1 parameters')
    # A bonded or angular forcefield is *not* an isolated-pair reference.
    for name in ('bonds', 'angles', 'torsions', 'impropers'):
        if params.get(name, []) != []:
            raise ValueError('pair-reference requires isolated sites without ' + name)
    raw_scales = params.get('pair_scales', [])
    if type(raw_scales) is not list or len(raw_scales) > 1:
        raise ValueError('pair-reference allows at most one pair scale')
    cscale = lscale = 1.0
    if raw_scales:
        spec = raw_scales[0]
        if (type(spec) is not dict or type(spec.get('atoms')) is not list or
                len(spec['atoms']) != 2 or
                any(type(v) is not int for v in spec['atoms']) or
                sorted(spec['atoms']) != [0, 1]):
            raise ValueError('pair scale must identify atom indices 0 and 1')
        cscale, lscale = spec.get('coulomb'), spec.get('lj')
    sites = params.get('sites')
    if args.energy_range_nm is not None:
        if args.bracket_nm is not None:
            raise ValueError('--bracket-nm requires --distance-nm')
        return dump(isolated_pair_energy_bounds(
            sites, *args.energy_range_nm, coulomb_scale=cscale, lj_scale=lscale)), 0
    report = isolated_pair_reference(args.distance_nm, sites, coulomb_scale=cscale,
                                     lj_scale=lscale)
    if args.bracket_nm is not None:
        low, high = args.bracket_nm
        report['minimum_distance_nm'] = bracketed_pair_minimum(
            sites, low, high, coulomb_scale=cscale, lj_scale=lscale
        )
    return dump(report), 0


def run_dna_helix(args):
    from seqlib.ideal_dna import ideal_dna_helix
    return dump(ideal_dna_helix(args.sequence, radius_angstrom=args.radius_angstrom,
                               rise_angstrom=args.rise_angstrom,
                               bases_per_turn=args.bases_per_turn)), 0


def run_protein_backbone(args):
    from seqlib.ideal_protein import ideal_protein_backbone, read_protein_fasta
    sequence = args.sequence if args.sequence is not None else read_protein_fasta(args.fasta)
    return dump(ideal_protein_backbone(sequence,phi_deg=args.phi,psi_deg=args.psi,
                                     omega_deg=args.omega)), 0


def run_protein_templates(args):
    from seqlib.protein_templates import acquire_template_bank, local_template_bank
    if args.ccd_dir:
        if args.offline:
            raise ValueError('--offline requires --fetch')
        bank=local_template_bank(args.ccd_dir)
    else:
        try:
            from cacherecycle import BinaryCache
        except ImportError as error:
            raise ValueError('CCD acquisition requires the pinned CCCC BinaryCache provider') from error
        bank=acquire_template_bank(cache=BinaryCache(args.cache,max_bytes=256*1024),
                                   offline=args.offline)
    return dump(bank),0


def run_protein_heavy(args):
    from seqlib.ideal_protein import read_protein_fasta
    from seqlib.protein_templates import ideal_protein_heavy, read_template_bank
    sequence=args.sequence if args.sequence is not None else read_protein_fasta(args.fasta)
    return dump(ideal_protein_heavy(sequence,read_template_bank(args.templates),
                                  phi_deg=args.phi,psi_deg=args.psi,omega_deg=args.omega,
                                  max_anchor_error_angstrom=args.max_anchor_error)),0


def run_structure(args):
    with open(args.file, encoding='utf-8') as handle:
        text=handle.read(16*1024*1024+1)
    if len(text)>16*1024*1024: raise ValueError('structure text exceeds 16 Mi characters')
    structure = parse_structure(text, format=args.input_format, max_atoms=args.max_atoms)
    if args.output == 'geometry' and args.model is None:
        return dump(geometry(structure, cutoff=args.cutoff, top=args.top)), 0
    if args.output == 'geometry':
        atoms = [atom for atom in structure['atoms'] if atom.model == args.model]
        if not atoms:
            raise ValueError('unknown coordinate model: ' + args.model)
        return dump(geometry({**structure, 'atoms': atoms}, cutoff=args.cutoff, top=args.top)), 0
    graph = structure_graph(structure, model=args.model, cutoff=args.cutoff, top=args.top)
    return dump(graph), 0


def run_fetch(args):
    if args.format is not None and (args.operation != 'records' or args.database == 'pubmed'):
        raise ValueError('--format is only supported for sequence/structure records')
    client=Client(timeout=args.timeout,max_bytes=args.max_bytes,email=args.email)
    if args.operation=='search':
        if args.ids: raise ValueError('search uses --query, not --ids')
        return dump(client.search(args.query,db=args.database,limit=args.limit)),0
    if not args.ids or args.query: raise ValueError('summary/records requires --ids, without --query')
    if args.operation=='summary': return dump(client.summary(args.ids,db=args.database)),0
    if args.database=='pubmed': return dump(client.pubmed(args.ids)),0
    if args.database=='structure':
        if len(args.ids) != 1:
            raise ValueError('structure records requires exactly one legacy PDB id')
        return dump(client.structure(args.ids[0],format=args.format or 'cif')),0
    return dump({'schema':'ncbi-sequences/1','records':[asdict(r) for r in client.sequences(args.ids,db=args.database,format=args.format or 'fasta')]}),0
