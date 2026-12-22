# Road networks

Travel-time versions (`USA-road-t`) of three road networks of the
9th DIMACS Implementation Challenge on Shortest Paths
(C. Demetrescu, A. V. Goldberg and D. S. Johnson, eds., DIMACS Series vol. 74,
AMS, 2009, doi:10.1090/dimacs/074). The data are in the public domain.

The challenge web site (www.diag.uniroma1.it/challenge9) was offline in December
2026. The files were obtained from the public repository
https://github.com/lbwang95/RSP (directory `data/`) and checked as follows:

- `USA-road-t.NY.gr` is byte-identical to the copy distributed with
  https://github.com/lcs147/bmssp (`tests/graphs/`);
- `USA-road-t.BAY.gr` and `USA-road-t.COL.gr` have exactly the vertex and arc
  counts of the official challenge table.

| File | Vertices | Arcs | MD5 of the uncompressed `.gr` |
| --- | --- | --- | --- |
| `USA-road-t.NY.gr`  | 264,346 | 733,846   | `8a9044d16c107131c09b16accf53bfa4` |
| `USA-road-t.BAY.gr` | 321,270 | 800,172   | `4dd049ecfbeade5dec26368c28fc8e81` |
| `USA-road-t.COL.gr` | 435,666 | 1,057,066 | `2bccf7a6209fe1217e4bb26022ff517c` |

Decompress before use: `gunzip -k *.gr.gz` (or 7-Zip on Windows).
