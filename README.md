# Walzer's local search allocation for cuckoo hashing with windows runs in linear time

Yitzchak Shmalo, December 2026.

DOI: [10.5281/zenodo.24856751](https://doi.org/10.5281/zenodo.24856751)

In k-ary cuckoo hashing with windows of size l, each of cn objects receives k random intervals of l cells in a cyclic
table of n cells, and each object is stored in one cell of one of its intervals, one object per cell. Walzer
determined the load threshold of this scheme and conjectured that an adapted version of Khosla's local search
allocation algorithm builds a placement in linear time below the threshold. The paper proves this conjecture. For
fixed k, l at least 2 and a load a fixed distance below the threshold, Walzer's algorithm, made precise, finds a
placement after O(n) steps with high probability, for every insertion order and tie-breaking rule. The proof adapts
the spare-capacity and label-tail method of an earlier paper of the author on bucketed cuckoo hashing with two
choices to Walzer's helper cycle and bin labels, and adds a charging step for evictions that leave a label unchanged.

## Files

- `main.tex`, [`main.pdf`](main.pdf): the paper.
- `code/lsa_windows.py`: a pure Python script that runs the algorithm on random instances below the threshold,
  runs the example of Remark 2.3, and runs the literal reading of the update rule; `code/lsa_windows_output.txt`
  is its output for seed 1 (`python3 lsa_windows.py 1`). The last column of the table is wall-clock seconds and
  varies between runs. `code/README.md` describes the script.

## License

CC BY 4.0.
