"""
UE - Algorithm in Bioinformatics
CCA3 
Name: Harshvardhan Salunke
TY B.TECH CSE Ai & DS
PRN - 1032230341

"""

import argparse
import logging
import multiprocessing
import os
import sys
import time
from typing import List, Tuple

# Import all our custom modules
import db_manager
import bio_algorithms

# --- Q5: Performance - Define the "worker" function for parallel processing ---
# This function must be at the top level so it can be 'pickled' by the multiprocessing module.
def run_palindrome_analysis(sequence_data: Tuple[str, str]) -> Tuple[str, List[Tuple[int, str]]]:
    """
    A worker function designed to be run in a separate process.
    It finds reverse palindromes for a single sequence.
    
    Args:
        sequence_data: A tuple containing (header, sequence).
    
    Returns:
        A tuple containing (header, list_of_palindromes).
    """
    header, sequence = sequence_data
    try:
        # We re-use the tested algorithm from our library
        palindromes = bio_algorithms.find_reverse_palindromes(sequence)
        return header, palindromes
    except Exception as e:
        # Log any errors that happen inside the worker process
        # Note: This logging setup is basic for workers
        print(f"Error analyzing {header}: {e}")
        return header, []

def main():
    """
    Main function to orchestrate the parallel analysis.
    """
    
    # --- Q6: Create command-line interface ---
    parser = argparse.ArgumentParser(
        description="Run parallel genomic analysis on a sequence database."
    )
    parser.add_argument("db_file", help="Path to the SQLite database file.")
    parser.add_argument(
        "--workers", 
        type=int, 
        default=None, 
        help="Number of parallel processes (defaults to all available CPU cores)"
    )
    args = parser.parse_args()

    # --- Q6: Implement comprehensive error handling and logging ---
    # Configure logging to write to BOTH a file and the console
    log_file = "analysis.log"
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] - %(message)s",
        # This setup sends logs to a file AND to the standard output
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout)
        ]
    )
    
    logging.info(f"--- Starting analysis run ---")
    logging.info(f"Log file will be written to: {os.path.abspath(log_file)}")
    
    # Validate database file exists
    if not os.path.exists(args.db_file):
        logging.error(f"Database file not found: {args.db_file}")
        sys.exit(1)

    # --- 1. Load Data ---
    conn = db_manager.create_connection(args.db_file)
    if conn is None:
        logging.error("Failed to connect to the database.")
        sys.exit(1)
        
    logging.info(f"Loading sequences from {args.db_file}...")
    sequences = db_manager.get_all_sequences(conn)
    conn.close() # We can close the connection, we have the data in memory.
    
    if not sequences:
        logging.warning("No sequences found in the database. Exiting.")
        sys.exit(0)
        
    logging.info(f"Loaded {len(sequences)} sequences for analysis.")
    
    # --- 2. Run Parallel Analysis (Q5) ---
    start_time = time.time()
    
    # 'Pool' manages a pool of worker processes.
    # If args.workers is None, it defaults to all available CPU cores.
    with multiprocessing.Pool(processes=args.workers) as pool:
        num_workers = pool._processes
        logging.info(f"Starting parallel analysis using {num_workers} worker(s)...")
        
        # 'pool.map' is the magic. It takes our worker function 
        # (run_palindrome_analysis) and maps it across our list (sequences).
        # It automatically handles chunking and scheduling.
        results = pool.map(run_palindrome_analysis, sequences)
        
    end_time = time.time()
    logging.info(f"Parallel analysis complete. Time taken: {end_time - start_time:.2f} seconds.")

    # --- 3. Process and Report Results ---
    found_count = 0
    total_palindromes = 0
    for header, palindromes in results:
        if palindromes:
            found_count += 1
            total_palindromes += len(palindromes)
            # Log the first few findings, but not all (to avoid spam)
            logging.info(f"Results for {header}: Found {len(palindromes)} palindromes.")
            for pos, pal in palindromes[:3]: # Log first 3
                logging.debug(f"  - Found palindrome at {pos}: {pal}")
            if len(palindromes) > 3:
                logging.debug(f"  - ... and {len(palindromes) - 3} more.")
            
    logging.info(f"--- Analysis Summary ---")
    logging.info(f"Total sequences analyzed: {len(sequences)}")
    logging.info(f"Sequences with palindromes: {found_count}")
    logging.info(f"Total palindromes found: {total_palindromes}")
    logging.info(f"Full log available at: {log_file}")
    logging.info(f"--- Analysis run complete ---")

if __name__ == "__main__":
    # This prevents the multiprocessing pool from re-running the main
    # script on Windows/macOS when new processes are spawned.
    main()

