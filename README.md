# Strongly irreducible shifts of finite type that are not factors of contractible subshifts

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25103581.svg)](https://doi.org/10.5281/zenodo.25103581)

Yitzchak Shmalo, December 2026.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25103581

## Abstract

Poirier and Salo call a subshift contractible if its two projections X×X → X are homotopic through a block map, and they asked which groups carry a strongly irreducible shift of finite type that is not a factor of a contractible shift of finite type. We answer this for ℤ^d, d ≥ 2. Every nonempty contractible ℤ^d-subshift has a point fixed by (Nℤ)^d for every sufficiently large N; for shifts of finite type this also follows from a result of Meyerovitch. The odd vertex shift, whose points are the spanning subgraphs of the lattice in which every vertex has odd degree, has no such point when N is odd, because a finite graph cannot have an odd number of vertices of odd degree. We show that the odd vertex shift is strongly irreducible for d ≥ 2, so it is not a factor of any contractible subshift.

## Files

- `odd-vertex-shift.tex`, [`odd-vertex-shift.pdf`](odd-vertex-shift.pdf): the paper.
- `check_odd_vertex.py`: checks of the parity lemma on small tori, of the box colouring used for the periodic points, and of the parity count behind strong irreducibility on random configurations (Python 3, standard library only).
- `CHECK.log`: its output.

To rerun the checks:

```
python3 check_odd_vertex.py
```

The last line of the output is `ALL CHECKS PASSED`.

## License

Text and figures: CC BY 4.0. Code: MIT.
