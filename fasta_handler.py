"""
UE - Algorithm in Bioinformatics
CCA3 
Name: Harshvardhan Salunke
TY B.TECH CSE Ai & DS
PRN - 1032230341

"""

import re
from typing import Iterator, Tuple, Iterable

def parse_fasta(file_path: str) -> Iterator[Tuple[str, str]]:
    """
    Parses a FASTA file efficiently using a generator.

    Handles files with multiple sequences and sequences that span
    multiple lines.

    Args:
        file_path: The path to the FASTA file.

    Yields:
        Tuples of (header, sequence), where header is the sequence
        identifier (without the '>') and sequence is the full
        nucleotide or protein sequence.
    """
    header = None
    seq_parts = []

    try:
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue  # Skip empty lines

                if line.startswith('>'):
                    # If we have a sequence buffered, yield it
                    if header is not None:
                        yield header, ''.join(seq_parts)
                    
                    # Start new sequence
                    header = line[1:]  # Remove the '>'
                    seq_parts = []
                elif header is not None:
                    # This is part of a sequence
                    seq_parts.append(line)
            
            # Yield the last sequence in the file
            if header is not None:
                yield header, ''.join(seq_parts)
                
    except FileNotFoundError:
        print(f"Error: File not found at {file_path}")
        # Or using logging module as required in Part C
        # logging.error(f"File not found: {file_path}")
    except Exception as e:
        print(f"An error occurred during parsing: {e}")


def write_fasta(file_path: str, sequences: Iterable[Tuple[str, str]], line_width: int = 70):
    """
    Writes a list of (header, sequence) tuples to a FASTA file.

    Formats the sequence to a specified line width.

    Args:
        file_path: The path to the output FASTA file.
        sequences: An iterable (e.g., list, generator) of 
                   (header, sequence) tuples.
        line_width: The maximum number of characters per sequence line.
    """
    try:
        with open(file_path, 'w') as f:
            for header, sequence in sequences:
                f.write(f">{header}\n")
                
                # Write sequence in formatted lines
                for i in range(0, len(sequence), line_width):
                    f.write(sequence[i:i+line_width] + '\n')
                    
    except IOError as e:
        print(f"Error writing to file {file_path}: {e}")

def extract_metadata(header: str, separator: str = '|') -> dict:
    """
    A simple example of extracting metadata from a common FASTA header format.
    
    Example format: >sp|P12345|GENE_NAME Organism...
    
    Args:
        header: The FASTA header string.
        separator: The character used to delimit metadata fields.

    Returns:
        A dictionary of extracted metadata.
    """
    metadata = {}
    parts = header.split(separator)
    
    # This is a very simple parser, you'd make it more robust
    # for specific formats (e.g., using regex)
    if len(parts) > 1:
        metadata['type'] = parts[0]
        metadata['accession'] = parts[1]
    if len(parts) > 2:
        # Get the first part of the description
        metadata['name'] = parts[2].split(' ')[0]
        
    metadata['full_header'] = header
    return metadata

# --- Test Cases ---
if __name__ == "__main__":
    """
    This block provides test cases as required by the assignment.
    It demonstrates the functionality of the FASTA handlers.
    """
    
    print("--- Running FASTA Handler Tests ---")
    
    # 1. Create a dummy test file
    test_file = "test.fasta"
    test_data = [
        ("seq1|Test Gene 1|Organism A", "ATGC" * 20), # 80 chars
        ("seq2|Test Gene 2|Organism B", "CGTA" * 30)  # 120 chars
    ]
    
    print(f"\n1. Writing test data to {test_file}...")
    write_fasta(test_file, test_data, line_width=50)
    print("Write complete.")

    # 2. Read and parse the test file
    print(f"\n2. Parsing data from {test_file}...")
    parsed_data = []
    total_seqs = 0
    total_length = 0
    
    for header, sequence in parse_fasta(test_file):
        print(f"  Parsed Header: {header}")
        print(f"  Sequence Length: {len(sequence)}")
        total_seqs += 1
        total_length += len(sequence)
        parsed_data.append((header, sequence))
        
        # Test metadata extraction
        if 'seq1' in header:
            meta = extract_metadata(header)
            print(f"  Extracted Meta: {meta}")
            assert meta['accession'] == 'Test Gene 1'

    print(f"\nTotal sequences parsed: {total_seqs}")
    print(f"Total residues parsed: {total_length}")

    # 3. Validation (Correctness)
    assert total_seqs == 2
    assert parsed_data[0][0] == test_data[0][0]
    assert parsed_data[0][1] == test_data[0][1]
    assert parsed_data[1][1] == test_data[1][1]
    
    print("\nAll tests passed successfully!")
    
    # 4. Cleanup (optional)
    import os
    os.remove(test_file)
    print(f"Cleaned up {test_file}.")