# Benchmark

Comparing `pyncoils` with the original `ncoils`.

## Create the sequence file

Download Swiss-Prot 2026_01 and extract the FASTA file from the archive:

```bash
curl -fLO https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_01/knowledgebase/uniprot_sprot-only2026_01.tar.gz
tar -xzf uniprot_sprot-only2026_01.tar.gz uniprot_sprot.fasta.gz
```

Select the sequences, and write them to `sequences.fasta.gz`:

```bash
python select_sequences.py \
    --sample 5000 \
    --seed 1 \
    uniprot_sprot.fasta.gz | gzip -c > sequences.fasta.gz
```

## Compare with ncoils

The binary of `ncoils` must be in the `PATH`. To build it from the
[Debian source archive](https://deb.debian.org/debian/pool/main/c/coils/coils_2002.orig.tar.gz):

```bash
tar xzf coils_2002.orig.tar.gz
cd coils-2002
gcc -std=gnu89 -O2 -I. -o ncoils ncoils.c read_matrix.c -lm
export COILSDIR="$PWD" PATH="$PWD:$PATH"
```

Then:

```bash
python compare.py sequences.fasta.gz
```
