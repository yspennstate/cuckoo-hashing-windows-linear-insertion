# Walzer's adapted LSA for cuckoo hashing with windows

Companion code for the paper "Walzer's local search allocation for cuckoo hashing with windows runs in
linear time".

Repository: https://github.com/yspennstate/cuckoo-hashing-windows-linear-insertion

`lsa_windows.py` (pure Python 3, no dependencies, one process, one thread) runs Walzer's adapted local search
allocation algorithm (S. Walzer, *Load thresholds for cuckoo hashing with overlapping blocks*, arXiv:1707.06855v3,
Section 10; Algorithm 2.2 of the paper) on random instances of k-ary cuckoo hashing with windows of size ell, in
Walzer's helper-ball representation:

- n bins of capacity ell on a cycle, ell-1 helper balls per adjacent pair, initially in the left bin;
- floor(c n) ordinary balls with k independent uniform options (with replacement);
- a pending ball goes to an option of least label; an overloaded bin evicts a ball of least alternative label;
  after every insertion (with or without eviction) the bin's label becomes 1 + the least alternative label of its
  residents. Ties go to the first candidate.

It uses (k, ell) in {(2,2), (2,3), (3,2)}, loads c = gamma_{k,ell} - eps for eps in {0.10, 0.05, 0.02}
(thresholds from Table 1 of Walzer), and n in {1000, 4000, 16000, 64000}. For each run it prints the total
number of steps (insertions plus evictions) divided by n, the evictions divided by n, and the final sum of labels
divided by n, and it checks that the output is a valid placement.

    python3 lsa_windows.py 1        # seed 1; about 5 seconds in total

The script then checks the example of Remark 2.3(3) of the paper (n = 6, k = ell = 2, five ordinary balls): its
spare capacity min_S (ell - F(S)/|S|) = 1/6 is computed exactly over all 63 nonempty bin sets; Algorithm 2.2
stops; the "literal" reading of Walzer's text (no label update when the evicted ball is the one just placed)
repeats a step forever. Finally it runs the literal reading, with first-candidate tie-breaking, on 120 random
instances below the threshold (n = 1000 and 10000) and counts how many loop (119 of 120 for seed 1).

`lsa_windows_output.txt` is the output for seed 1. These runs are illustrations only; the proofs in the paper do
not use them.
