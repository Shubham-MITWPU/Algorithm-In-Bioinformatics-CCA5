
"""
UE - Algorithm in Bioinformatics
CCA3 
Name: Harshvardhan Salunke
TY B.TECH CSE Ai & DS
PRN - 1032230341

"""

import sqlite3
import os
import sys
from typing import List, Tuple

def create_connection(db_file: str) -> sqlite3.Connection:
    """ Creates a database connection to the SQLite database. """
    conn = None
    try:
        conn = sqlite3.connect(db_file)
        return conn
    except sqlite3.Error as e:
        print(f"Error connecting to database: {e}")
        # In a real app, we'd log this
    return None

def create_table(conn: sqlite3.Connection):
    """ Creates the main sequences table if it doesn't exist. """
    create_table_sql = """
    CREATE TABLE IF NOT EXISTS sequences (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        header TEXT NOT NULL UNIQUE,
        sequence TEXT NOT NULL,
        source_file TEXT,
        file_format TEXT,
        created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
    );
    """
    try:
        c = conn.cursor()
        c.execute(create_table_sql)
    except sqlite3.Error as e:
        print(f"Error creating table: {e}")

def add_sequence(conn: sqlite3.Connection, header: str, seq: str, file: str, fmt: str):
    """ Adds a new sequence to the sequences table. """
    sql = ''' INSERT INTO sequences(header, sequence, source_file, file_format)
              VALUES(?,?,?,?) '''
    try:
        cur = conn.cursor()
        cur.execute(sql, (header, seq, file, fmt))
        conn.commit()
    except sqlite3.IntegrityError:
        # This is not an error, just means we've seen this header before.
        pass
    except sqlite3.Error as e:
        print(f"Error inserting sequence: {e}")

def find_sequences_by_header(conn: sqlite3.Connection, query_term: str) -> List[tuple]:
    """ Finds sequences where the header matches the query term. """
    cur = conn.cursor()
    cur.execute("SELECT * FROM sequences WHERE header LIKE ?", ('%' + query_term + '%',))
    
    rows = cur.fetchall()
    return rows

# --- NEW FUNCTION FOR PART C ---
def get_all_sequences(conn: sqlite3.Connection) -> List[Tuple[str, str]]:
    """
    Retrieves all sequences from the database for analysis.
    
    Returns:
        A list of (header, sequence) tuples.
    """
    try:
        cur = conn.cursor()
        # We only need the header and sequence for analysis
        cur.execute("SELECT header, sequence FROM sequences")
        rows = cur.fetchall()
        return rows
    except sqlite3.Error as e:
        print(f"Error fetching all sequences: {e}")
        return []

# --- Test Cases ---
if __name__ == "__main__":
    """ Tests for the database manager. """
    
    # 1. Setup a test DB
    TEST_DB = "test_manager.db"
    if os.path.exists(TEST_DB):
        os.remove(TEST_DB)
    
    conn = create_connection(TEST_DB)
    print("Testing connection...")
    assert conn is not None
    
    print("Testing table creation...")
    create_table(conn)
    
    # 2. Add sequences
    print("Testing sequence insertion...")
    test_data = [
        ("seq1_test", "ATGC", "file.fa", "fasta"),
        ("seq2_test", "CGTA", "file.fa", "fasta")
    ]
    for data in test_data:
        add_sequence(conn, *data)
    
    # 3. Find sequences
    print("Testing sequence search...")
    results = find_sequences_by_header(conn, "seq1")
    assert len(results) == 1
    assert results[0][1] == "seq1_test"
    
    # 4. Test new function: get_all_sequences
    print("Testing get_all_sequences...")
    all_seqs = get_all_sequences(conn)
    assert len(all_seqs) == 2
    assert all_seqs[0] == ("seq1_test", "ATGC")
    assert all_seqs[1] == ("seq2_test", "CGTA")
    
    # 5. Cleanup
    conn.close()
    if os.path.exists(TEST_DB):
        os.remove(TEST_DB)
    
    print("\nAll database manager tests passed!")

