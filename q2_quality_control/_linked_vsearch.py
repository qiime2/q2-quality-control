# ----------------------------------------------------------------------------
# Copyright (c) 2017-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------
import re
import tempfile

from ._blast import _perc_coverage
from ._utilities import _run_command


def _search_glued_linked(query_sequences, reference_sequences, perc_identity,
                         threads, perc_query_aligned, left_justify):
    '''Search glued linked reads with vsearch and return the hit IDs.

    --id: required, but identity is recalculated below.
    --mid: identity ignoring all gaps (pre-filter only on places where
    both seqs are present).
    --userfields: columns of the results table (--userout), used to
    compute coverage and identity.
    '''
    cmd = ['vsearch', '--usearch_global', str(query_sequences),
           '--id', '0.01', '--mid', str(perc_identity * 100),
           '--strand', 'both', '--maxaccepts', '1', '--maxrejects', '0',
           '--db', str(reference_sequences), '--threads', str(threads),
           '--userfields', 'query+target+ql+qilo+qihi+ids+mism+caln']
    if left_justify:
        cmd.append('--leftjust')
    hits = set()
    with tempfile.NamedTemporaryFile() as output:
        _run_command(cmd + ['--userout', output.name])
        with open(output.name) as fh:
            for line in fh:
                (query_id, target, query_len, start, end, matches,
                 mismatches, caln) = line.rstrip('\n').split('\t')
                if target == '*':  # no hit for this query
                    continue
                identity = _junction_free_identity(
                    caln, int(matches), int(mismatches))
                coverage = _perc_coverage(end, start, query_len)
                if (identity >= perc_identity
                        and coverage >= perc_query_aligned):
                    hits.add(query_id)
    return hits


def _junction_free_identity(caln, matches, mismatches):
    '''Return identity of a glued linked read, ignoring the junction.

    caln is vsearch's compact alignment, e.g. '99M50I101M' (M: aligned,
    I: gap in the query, D: gap in the reference). The longest internal
    gap is the junction between the reads and is ignored; all other
    internal gap columns count against identity.
    '''
    runs = [(int(n or 1), op) for n, op in re.findall(r'(\d*)([MID])', caln)]
    # gaps at the ends are ignored, only internal gaps are considered
    gaps = [n for n, op in runs[1:-1] if op != 'M']
    # count all gaps except the longest internal gap
    other_gaps = sum(gaps) - max(gaps, default=0)
    return matches / (matches + mismatches + other_gaps)
