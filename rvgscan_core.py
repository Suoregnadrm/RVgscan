from collections import Counter

import pandas as pd
import primer3

DEFAULT_TARGETS = ['AGG', 'TGG', 'CGG', 'GGG', 'AGA', 'TGA', 'CGA', 'GGA',
                    'AAG', 'TAG', 'CAG', 'GAG']

EDGE_BUFFER = 200                 # bp excluded from each end of the alignment
GRNA_LENGTHS = list(range(20, 25))  # candidate gRNA flank lengths tried: 20-24
MASKING_THRESHOLD = 0.8           # per-base conservation threshold
WINDOW_SIZE = 200                 # bp of consensus pulled on each side of the gRNA
CUT_OFFSET = 3                    # Cas cleavage site sits 3bp upstream of the PAM
PRIMER_MIN_PCT = 35               # primers must occur in >35% of input sequences
PRIMER_COUNT = 5                  # primer pairs requested from primer3 per product-size range
PRODUCT_SIZE_RANGES = [
    '150-200', '200-250', '250-300', '200-300', '300-350',
    '250-350', '350-400', '300-400', '400-450', '350-450',
]

OUTPUT_COLUMNS = [
    'Sequence_ID', 'Position of PAM', 'gRNA_Sequence', 'gRNA_Position', 'PAM',
    'Left_Primer_Sequence', 'Left_Primer_Position', 'Left_Primer_%', 'Left_Primer_Tm', 'Left_Primer_GC%',
    'Right_Primer_Sequence', 'Right_Primer_Position', 'Right_Primer_%', 'Right_Primer_Tm', 'Right_Primer_GC%',
    'Cleaved_Fragment_1', 'Cleaved_Fragment_2', 'Difference_in_Fragment_Lengths', 'Product_Size',
]


# --------------------------------------------------------------------------
# Input parsing
# --------------------------------------------------------------------------

def parse_pasted_sequences(text):
    """Accepts FASTA text, plain one-sequence-per-line text, or CSV text
    with a 'Sequence' column, and returns a list of uppercase sequences."""
    text = (text or '').strip()
    if not text:
        return []

    if text.startswith('>'):
        seqs, current = [], []
        for line in text.splitlines():
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current:
                    seqs.append(''.join(current))
                    current = []
            else:
                current.append(line.upper())
        if current:
            seqs.append(''.join(current))
        return seqs

    lines = [l.strip() for l in text.splitlines() if l.strip()]
    if lines and (',' in lines[0] or lines[0].lower() == 'sequence'):
        try:
            import io
            df = pd.read_csv(io.StringIO(text))
            if 'Sequence' in df.columns:
                return [str(s).strip().upper() for s in df['Sequence'].dropna().tolist()]
        except Exception:
            pass

    return [l.upper() for l in lines]


# --------------------------------------------------------------------------
# Sequence helpers
# --------------------------------------------------------------------------

def gc_content(seq):
    if not seq:
        return 0.0
    g, c = seq.count('G'), seq.count('C')
    return (g + c) / len(seq) * 100


def reverse_complement(seq):
    comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    return ''.join(comp.get(b, 'N') for b in reversed(seq))


# --------------------------------------------------------------------------
# Step 1: conservation scan -> candidate positions
# --------------------------------------------------------------------------

def compute_position_conservation(sequences, targets=DEFAULT_TARGETS):
    """Returns a list of (position, target, percentage) for every
    (position, motif) combination observed"""
    position_counts = {}
    for seq in sequences:
        for target in targets:
            start = seq.find(target)
            while start != -1:
                d = position_counts.setdefault(start, {})
                d[target] = d.get(target, 0) + 1
                start = seq.find(target, start + len(target))
    n = len(sequences)
    rows = []
    for pos, counts in position_counts.items():
        for target, count in counts.items():
            rows.append((pos, target, count / n * 100))
    return rows


def select_top_positions(conservation_rows, seq_len, edge_buffer, min_pct, max_slots):
    filtered = [
        r for r in conservation_rows
        if edge_buffer <= r[0] < seq_len - edge_buffer and r[2] > min_pct
    ]
    filtered.sort(key=lambda r: r[2], reverse=True)
    top_slots = filtered[:max_slots]

    seen = set()
    positions = []
    for pos, _target, _pct in top_slots:
        if pos not in seen:
            seen.add(pos)
            positions.append(pos)
    return positions


# --------------------------------------------------------------------------
# Step 2: candidate gRNA flanks per position
# --------------------------------------------------------------------------

def candidate_flanks_for_position(sequences, position, lengths, masking_threshold, min_gc, max_gc):
    """For a given alignment position, extract the flank (gRNA candidate)
    of each requested length ending at that position, apply the masking
    check, and keep the most frequent (mode) pattern per length if it
    passes conservation + GC filters. Returns a list of dicts, one per
    surviving length."""
    results = []
    for length in lengths:
        start, end = position - length, position
        if start < 0:
            continue

        mask_start = position + length
        mask_end = mask_start + length
        if mask_end > len(sequences[0]):
            continue
        col_conservation = []
        for i in range(mask_start, mask_end):
            counts = Counter(seq[i] for seq in sequences)
            col_conservation.append(counts.most_common(1)[0][1] / len(sequences))
        avg_conservation = sum(col_conservation) / len(col_conservation) if col_conservation else 0
        if avg_conservation < masking_threshold:
            continue

        pattern, count = Counter(seq[start:end] for seq in sequences).most_common(1)[0]
        gc = gc_content(pattern)
        if gc < min_gc:
            continue

        results.append({'length': length, 'pattern': pattern, 'count': count, 'gc': gc})
    return results


def build_consensus(sequences):
    return ''.join(
        Counter(seq[i] for seq in sequences).most_common(1)[0][0]
        for i in range(len(sequences[0]))
    )


# --------------------------------------------------------------------------
# Step 3: consensus windows for each surviving candidate
# --------------------------------------------------------------------------

def extract_candidate_windows(positions, sequences, consensus, lengths,
                               masking_threshold, min_gc, max_gc, window_size=WINDOW_SIZE):
    """For every (position, length) candidate that survives masking + GC
    filtering, build the consensus window primer3 will design against."""
    windows = []
    for pos in positions:
        flanks = candidate_flanks_for_position(sequences, pos, lengths, masking_threshold, min_gc, max_gc)
        for flank in flanks:
            pattern = flank['pattern']
            idx = consensus.find(pattern)
            if idx == -1:
                continue
            left = max(0, idx - window_size)
            right = min(len(consensus), idx + len(pattern) + window_size)
            windows.append({
                'position': pos,
                'pattern': pattern,
                'pattern_length': len(pattern),
                'subsequence': consensus[left:right],
            })
    return windows


# --------------------------------------------------------------------------
# Step 4: primer design + fragment scoring
# --------------------------------------------------------------------------

def design_primers(subsequence, pattern, min_gc, max_gc, product_size_range):
    start_pos = subsequence.find(pattern)
    if start_pos == -1:
        return None

    primer3_input = {
        'SEQUENCE_TEMPLATE': subsequence,
        'SEQUENCE_TARGET': (start_pos, len(pattern)),
        'PRIMER_TASK': 'generic',
        'PRIMER_PRODUCT_SIZE_RANGE': product_size_range,
        'PRIMER_MIN_SIZE': 18,
        'PRIMER_MAX_SIZE': 25,
        'PRIMER_MIN_TM': 50,
        'PRIMER_MAX_TM': 65,
        'PRIMER_MAX_GC': max_gc,
        'PRIMER_MIN_GC': min_gc,
        'PRIMER_SALT_CORRECTION': 1,
        'PRIMER_PAIR_MAX_COMPL_ANY': 0,
        'PRIMER_PAIR_MAX_COMPL_END': 0,
        'PRIMER_PAIR_MAX_DIFF_TM': 5,
        'PRIMER_INTERNAL_MAX_POLY_X': 3,
        'PRIMER_MIN_THREE_PRIME_DISTANCE': 2,
    }
    try:
        result = primer3.bindings.design_primers(primer3_input, {'PRIMER_NUM_RETURN': PRIMER_COUNT})
    except Exception:
        return None
    return result


def run_pipeline(sequences, conservation_pct, max_positions, min_gc, max_gc,
                  min_fragment_size, min_fragment_diff, progress_callback=None):
    sequences = [s for s in sequences if s]
    if not sequences:
        return pd.DataFrame(columns=OUTPUT_COLUMNS)

    lengths = {len(s) for s in sequences}
    if len(lengths) > 1:
        raise ValueError(
            f"Sequences must be the same length (aligned). Found lengths: {sorted(lengths)[:5]}"
            + ("..." if len(lengths) > 5 else "")
        )

    seq_len = len(sequences[0])

    conservation_rows = compute_position_conservation(sequences)
    top_positions = select_top_positions(conservation_rows, seq_len, EDGE_BUFFER, conservation_pct, max_positions)

    consensus = build_consensus(sequences)

    windows = extract_candidate_windows(
        top_positions, sequences, consensus, GRNA_LENGTHS,
        MASKING_THRESHOLD, min_gc, max_gc,
    )

    rows = []
    n_seq = len(sequences)

    for cand_idx, cand in enumerate(windows, start=1):
        if progress_callback:
            progress_callback(cand_idx, len(windows))

        subsequence = cand['subsequence']
        pattern = cand['pattern']
        pattern_length = cand['pattern_length']

        for product_size_range in PRODUCT_SIZE_RANGES:
            result = design_primers(subsequence, pattern, min_gc, max_gc, product_size_range)
            if result is None:
                continue
            n_pairs = result.get('PRIMER_PAIR_NUM_RETURNED', 0)

            if n_pairs < PRIMER_COUNT:
                continue

            for i in range(n_pairs):
                left_key, right_key = f'PRIMER_LEFT_{i}', f'PRIMER_RIGHT_{i}'
                if f'{left_key}_SEQUENCE' not in result or f'{right_key}_SEQUENCE' not in result:
                    continue

                left_primer = result[f'{left_key}_SEQUENCE']
                right_primer = result[f'{right_key}_SEQUENCE']
                left_tm = result[f'{left_key}_TM']
                right_tm = result[f'{right_key}_TM']
                left_gc = result[f'{left_key}_GC_PERCENT']
                right_gc = result[f'{right_key}_GC_PERCENT']
                right_primer_rc = reverse_complement(right_primer)

                left_start_index = subsequence.find(left_primer)
                right_end_index = subsequence.find(right_primer_rc)
                if left_start_index == -1 or right_end_index == -1:
                    continue

                clev_sequence = subsequence[left_start_index:right_end_index + len(right_primer_rc)]
                pattern_index = clev_sequence.find(pattern)
                if pattern_index == -1:
                    continue

                cut_index = max(0, (pattern_index + pattern_length) - CUT_OFFSET)
                fragment_before = clev_sequence[:cut_index]
                fragment_after = clev_sequence[cut_index:]

                pam = clev_sequence[pattern_index + pattern_length: pattern_index + pattern_length + 3]

                left_primer_pct = sum(seq.count(left_primer) for seq in sequences) / n_seq * 100
                right_primer_pct = sum(seq.count(right_primer_rc) for seq in sequences) / n_seq * 100

                diff_len = abs(len(fragment_before) - len(fragment_after))

                if left_primer_pct <= PRIMER_MIN_PCT or right_primer_pct <= PRIMER_MIN_PCT:
                    continue
                if len(fragment_before) < min_fragment_size or len(fragment_after) < min_fragment_size:
                    continue
                if diff_len < min_fragment_diff:
                    continue

                grna_idx = consensus.find(pattern)
                left_idx = consensus.find(left_primer)
                right_rc_idx = consensus.find(right_primer_rc)

                rows.append({
                    'Sequence_ID': f'sequence_{cand_idx}',
                    'Position of PAM': cand['position'],
                    'gRNA_Sequence': pattern,
                    'gRNA_Position': f"{grna_idx + 1}-{grna_idx + pattern_length}",
                    'PAM': pam,
                    'Left_Primer_Sequence': left_primer,
                    'Left_Primer_Position': f"{left_idx + 1}-{left_idx + len(left_primer)}",
                    'Left_Primer_%': round(left_primer_pct, 2),
                    'Left_Primer_Tm': round(left_tm, 2),
                    'Left_Primer_GC%': round(left_gc, 2),
                    'Right_Primer_Sequence': right_primer,
                    'Right_Primer_Position': f"{right_rc_idx + len(right_primer_rc)}-{right_rc_idx + 1}",
                    'Right_Primer_%': round(right_primer_pct, 2),
                    'Right_Primer_Tm': round(right_tm, 2),
                    'Right_Primer_GC%': round(right_gc, 2),
                    'Cleaved_Fragment_1': len(fragment_before),
                    'Cleaved_Fragment_2': len(fragment_after),
                    'Difference_in_Fragment_Lengths': diff_len,
                    'Product_Size': len(fragment_before) + len(fragment_after),
                })

    df = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    df = df.drop_duplicates().reset_index(drop=True)
    return df