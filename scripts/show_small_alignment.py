# This script shows the matrix and traceback used in the Smith-Waterman
# teaching guide, using the first worked example from the tests.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from smith_waterman import align, build_score_matrix, format_matrix


def traceback_cells(alignment):
    """Recover the visited matrix coordinates from the aligned strings and their starts."""
    row, col = alignment.start1, alignment.start2
    path = [(row, col)]
    # A gap leaves one sequence's coordinate unchanged as we replay the path.
    for base1, base2 in zip(alignment.aligned_seq1, alignment.aligned_seq2):
        if base1 != "-":
            row += 1
        if base2 != "-":
            col += 1
        path.append((row, col))
    path.reverse()
    return path


def mark_maximum(matrix_text, row, col):
    """Put an asterisk immediately after the winning cell in the matrix printout."""
    lines = matrix_text.splitlines()
    cell_width = (lines[0].index("-") + 1) // 2
    # The first line is the column heading and each data row begins with a letter.
    line = lines[row + 1]
    cell_end = (col + 2) * cell_width
    lines[row + 1] = line[:cell_end] + "*" + line[cell_end + 1:]
    return "\n".join(lines)


def main():
    """Print the full teaching example, including the path back to zero."""
    seq1, seq2 = "TGTTACGG", "GGTTGACTA"
    scoring = (3, -3, -2)
    matrix, score, row, col = build_score_matrix(seq1, seq2, *scoring)
    alignment = align(seq1, seq2, *scoring)

    print(f"Rows: {seq1}   Columns: {seq2}")
    print(f"Match: {scoring[0]:+}   Mismatch: {scoring[1]}   Gap: {scoring[2]}")
    print(mark_maximum(format_matrix(seq1, seq2, matrix), row, col))
    print(f"* Best score: {score} at row {row}, column {col}")
    path = []
    for path_row, path_col in traceback_cells(alignment):
        path.append(f"({path_row}, {path_col})={matrix[path_row][path_col]}")
    print("Traceback: " + " -> ".join(path))
    print(alignment.pretty())


if __name__ == "__main__":
    main()
