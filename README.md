# pyncoils

Prediction of coiled coils from protein sequences, 
based on `NCOILS` by Rob Russell and Andrei Lupas,
itself based on [Lupas, Van Dyke & Stock (1991)](https://doi.org/10.1126/science.252.5009.1162).

## Install

Requires Python 3.11 or later.

```bash
pip install pyncoils
```

Wheels are available for Linux and macOS (x64 and arm64). On other platforms, or
to install from a clone of this repository with `pip install .`, a C compiler and Cython are needed.

## Usage

```python
import pyncoils

result = pyncoils.search(sequence)  # window=21, weighted=False, threshold=0.5

for segment in result.segments:
    print(segment.start, segment.end)  # 1-based, inclusive

result.probabilities  # one float per residue
result.scores         # one float per residue
result.heptads        # one character per residue: a-g, or x if not scored
```

`window` can be 14, 21 or 28. `weighted=True` is the `-w` option of `ncoils`.

To search many sequences, use `search_many()`, which can run several threads:

```python
records = pyncoils.read_fasta("proteins.fasta.gz")  # gzipped or not

for header, sequence, result in pyncoils.search_many(records, threads=8):
    for start, end in result.segments:
        print(header, start, end, sequence[start - 1 : end])
```

`records` can be any iterable of `(header, sequence)`. Results are in the same
order. `search_many()` also takes the options of `search()`.

## License

pyncoils is distributed under the GNU General Public License (v2.0 or later).

The sequences in `benchmark/sequences.fasta.gz` are from [UniProt](https://www.uniprot.org),
distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
