
"""
UE - Algorithm in Bioinformatics
CCA3 
Name: Harshvardhan Salunke
TY B.TECH CSE Ai & DS
PRN - 1032230341

"""

import argparse
import os
import sys

# We import the functions from the modules we've already built.
# This is good practice and keeps our code clean (modular).
import fasta_handler
import db_manager

def main():
    """Main function to run the import process."""
    
    # --- Part C, Q6: Create command-line interfaces ---
    # We use the 'argparse' module to create a professional CLI.
    parser = argparse.ArgumentParser(
        description="Import sequences from a FASTA file into a SQLite database."
    )
    parser.add_argument("fasta_file", help="Path to the input FASTA file.")
    parser.add_argument("db_file", help="Path for the output SQLite database file.")
    
    args = parser.parse_args()

    # --- Part A, Q2: Data validation and quality control ---
    # A simple but crucial validation step: check if the input file exists.
    if not os.path.exists(args.fasta_file):
        print(f"Error: Input file not found at '{args.fasta_file}'")
        sys.exit(1) # Exit the script with an error code.

    conn = None  # Initialize conn to None
    try:
        # 1. Connect to the database (it will be created if it doesn't exist)
        print(f"Connecting to database: {args.db_file}...")
        conn = db_manager.create_connection(args.db_file)
        if conn is None:
            print("Could not establish database connection. Exiting.")
            sys.exit(1)

        # 2. Ensure the 'sequences' table exists
        db_manager.create_table(conn)
        
        # 3. Parse the FASTA file and import the data
        print(f"Starting import from '{args.fasta_file}'...")
        count = 0
        for header, sequence in fasta_handler.parse_fasta(args.fasta_file):
            db_manager.add_sequence(conn, header, sequence, args.fasta_file, 'fasta')
            count += 1
            # --- Part C, Q5: Progress monitoring ---
            # Give the user some feedback for large files.
            if count % 100 == 0:
                print(f"  ...imported {count} sequences...", end='\r')
        
        print(f"\nImport complete. Successfully added {count} sequences to the database.")

    except Exception as e:
        # --- Part C, Q6: Comprehensive error handling ---
        print(f"\nAn unexpected error occurred: {e}")
        
    finally:
        # This 'finally' block ensures the connection is always closed,
        # even if an error occurs during the import.
        if conn:
            conn.close()
            print("Database connection closed.")

if __name__ == "__main__":
    main()

"""
### How This Code Works (and Why It's a Good Solution)

1.  **It's a Module User, Not a Re-inventor:** It doesn't contain any logic for parsing FASTA files or handling SQL. It simply `import`s your other modules and calls the functions you've already built. This is the essence of good, modular programming.
2.  **Professional Command-Line Interface (`argparse`):** Instead of hard-coding filenames, this script uses `argparse` to accept the input FASTA file and output database file as arguments. If you run it with `-h`, it will even show a helpful message. This directly satisfies a requirement from Part C.
3.  **Robust Error Handling:**
    * It checks if the input file actually exists using `os.path.exists()`.
    * It uses a `try...finally` block to guarantee that the database connection is closed properly, preventing file corruption even if the script crashes mid-import.
4.  **User-Friendly Feedback:** It prints status messages so the user knows what's happening. The `...imported 100 sequences...` line provides progress monitoring for large files, another requirement from Part C.

### How to Use It

1.  **Save the code** as `importer.py` in the **same directory** as `fasta_handler.py` and `db_manager.py`.
2.  **You need a FASTA file.** You can use the `test.fasta` file we created in the first step, or you can download a real sample file (e.g., search for "E. coli sample fasta file").
3.  **Open your terminal** and navigate to that directory.
4.  **Run the command:**


"""



