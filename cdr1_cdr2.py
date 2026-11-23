import re
import pandas as pd
import io
from Bio import SeqIO
from Bio.Seq import Seq

def extract_cdr1_sequence(df):
    result = []

    for index, row in df.iterrows():
        query = row['Query']
        v_gene = row['v_gene']
        v_seq = row['v_seq']
        strand = row['strand']

        start_index = -1
        end_index = -1
        cdr1_sequence = ""
        if strand == 'Plus/Plus':
            start_range = range(60, 91)
            end_range = range(100, 121)

            for i in start_range:
                if isinstance(v_seq, str) and v_seq[i:i + 3] in ['TGC', 'TGT']:
                    start_index = i+12
                    break

            for i in end_range:
                if isinstance(v_seq, str) and v_seq[i:i + 3] == 'TGG':
                    end_index = i-6
                    break

        elif strand == 'Plus/Minus':
            start_range = range(170, 190)
            end_range = range(220, 240)


            for i in start_range:
                if isinstance(v_seq, str) and v_seq[i:i + 3] == 'CCA':
                    start_index = i+9  # Adjust to the actual index in v_seq
                    break

            for i in end_range:
                if isinstance(v_seq, str) and v_seq[i:i + 3] in ['GCA', 'ACA']:
                    end_index = i-7  # Adjust to the actual index in v_seq
                    break

        if start_index != -1 and end_index != -1:
            cdr1_sequence = v_seq[start_index:end_index]

        result.append([query, strand, v_gene, cdr1_sequence])

    result_df = pd.DataFrame(result, columns=['Query', 'strand', 'v_gene', 'cdr1_sequence'])
    result_df['cdr1_sequence'] = result_df['cdr1_sequence'].replace('', 'out of frame')
#    result_df = result_df[result_df['cdr1_sequence'] != '']
    return result_df


def cdr2_extract(df, column1, column2, column3, column4, column5, column6):
    """CDR2 per read: locate the gene's consensus CDR2 (column4 forward, column5
    reverse complement) in the V sequence; fall back to a fixed offset from the
    conserved TRP (Plus/Plus) or its reverse complement CCA (Plus/Minus).

    column1 v_gene, column2 strand, column3 v_seq, column6 Query.
    """
    rows = []
    for _, row in df.iterrows():
        v_gene = str(row[column1])
        strand = str(row[column2])
        v_seq = str(row[column3])
        cdr2 = 'NA'

        if strand == 'Plus/Plus':
            motif = str(row[column4])
            hit = v_seq[150:180].find(motif)
            if hit != -1:
                cdr2 = v_seq[hit + 150:hit + 150 + len(motif)]
            else:
                for i in range(100, 121):
                    if v_seq[i:i + 3] == 'TGG':
                        start = i + 45
                        cdr2 = v_seq[start:start + len(motif)]
                        break
        elif strand == 'Plus/Minus':
            motif = str(row[column5])
            hit = v_seq[120:180].find(motif)
            if hit != -1:
                cdr2 = v_seq[hit + 120:hit + 120 + len(motif)]
            else:
                for i in range(len(v_seq) - 120, len(v_seq) - 100):
                    if v_seq[i:i + 3] == 'CCA':
                        end = i - 42
                        cdr2 = v_seq[max(end - len(motif), 0):end]
                        break
        else:
            continue

        rows.append({'Query': str(row[column6]), 'v_gene': v_gene, 'strand': strand,
                     'cdr2': cdr2 or 'NA'})
    return pd.DataFrame(rows, columns=['Query', 'v_gene', 'strand', 'cdr2'])
