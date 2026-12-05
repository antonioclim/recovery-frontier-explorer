# Bounded search for a stronger invariant

Question: among injective codes with distinct nonconstant column types normalised by a zero first row, can equal labelled pair distances and equal full-access BEC polynomial coexist with unequal noiseless hard-budget leaf profiles? No witness was found for M=5 over all nonempty column subsets (32,767 examined), or M=6 with at most six columns (942,648 examined). This is a finite negative search, not an impossibility theorem; repeated types and other domains were not examined.

Python 3: `python -B exploratory/stronger_invariant_m5.py 5`. For the second search, a C++17 compiler supporting `__builtin_popcount` is required: `g++ -O2 -std=c++17 exploratory/stronger_invariant_m6.cpp -o ../stronger_invariant_m6` then run the executable outside the package. Compare stdout to the respective archived result; the C++ progress messages on stderr are not numerical results. These exploratory checks are additional to the manuscript's core reproduction.
