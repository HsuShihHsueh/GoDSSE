# GoDSSE

GoDSSE is a Go reimplementation of the DSSP (Define Secondary Structure of Proteins) workflow. It parses protein structure data, estimates hydrogen bond energies, detects secondary structure motifs, and prints a DSSP-style report. The tool can operate directly on PDB files or on pre-generated DSSP reports and mirrors the output format of the `mkdssp` utilities.

## Features
- Parses PDB coordinate files and reconstructs residue level geometry (N, CA, C, O, H).
- Computes hydrogen bond energies with a Coulomb-based model and keeps the strongest donor/acceptor pairs.
- Detects beta bridges, ladders, and sheets as well as alpha, 3-10, pi, and polyproline-II helices.
- Generates tabular and sequence-style summaries compatible with DSSP 3.x output for side-by-side comparison.
- Includes helper scripts for comparing GoDSSE results with `mkdssp3` across a corpus of structures.

## Repository Layout
- `godsse.go` entry point that ties argument parsing, file I/O, calculations, and reporting.
- `godsse-args.go` CLI handling, validation, and interaction with the `lo` helper library.
- `godsse-pdb.go` PDB parser, amino-acid mapping, and residue bookkeeping.
- `godsse-hbond.go` hydrogen placement and hydrogen bond energy calculations.
- `godsse-dssp-helix.go` alpha/3-10/pi/PP-II helix detection and bend/turn classification.
- `godsse-dssp-sheet.go` beta sheet topology detection, bridge merging, and ladder histograms.
- `godsse-dssp-report.go` DSSP file reader, `mkdssp` integration, and formatted reporting.
- `godsse-structure.go` shared data structures and helper methods for residues and secondary structure flags.
- `godsse-tkapps.go` geometric utilities for torsion (TCO, Kappa, Alpha, Phi, Psi) calculations.
- `test/` scripts to batch compare GoDSSE output against DSSP 3.1.4 and inspect mismatches.
- `Makefile` convenience targets for local builds and sample runs.

## DSSP Background
For full historical context and detailed documentation, see the official DSSP site:<br>
https://swift.cmbi.umcn.nl/gv/dssp/index.html

**Explanation**
The DSSP program, originally designed by Wolfgang Kabsch and Chris Sander, standardises secondary structure assignments. "DSSP" refers both to the curated database of per-residue annotations for every Protein Data Bank entry and to the software that generates those annotations from atomic coordinates.

**Theory**
DSSP computes secondary structure by analysing a protein's 3D coordinates and estimating hydrogen bond energies. Hydrogens are re-introduced computationally (placed 1.000 Å from the backbone nitrogen opposite the carbonyl C=O bond) so the algorithm can evaluate donor/acceptor pairs. The two strongest H-bonds per residue guide the secondary-structure class. Because DSSP extracts information directly from coordinates, you need a complete structure; it cannot predict folds for sequences without corresponding atomic models.

**Description**
Modern DSSP reports the secondary structure, geometry, solvent exposure, and hydrogen bond summary for each residue in PDB or mmCIF inputs. Key milestones include the 1995 output-format revision, Elmar Krieger's updates for evolving PDB conventions, Maarten Hekkelman's 2011 rewrite ("DSSPold" for the legacy code), and the 2017 extension for 4-character mmCIF chain IDs. Output files include per-residue annotations, histograms, and rich header metadata; refer to the official manual for column-by-column definitions.

**Usage**
The current DSSP releases are published at https://github.com/cmbi/xssp/releases. Once installed, run the CLI on a structure file:

```bash
mkdssp -i my-pdb.pdb -o my-ss.dssp
```

Omitting `-o` writes the DSSP output to stdout. Legacy `dssp` binaries expose options such as `-na` (skip solvent accessibility), `-c` (classic pre-1995 format), `-v` (verbose), `--` (read stdin), `-h`/`-?` (help), `-l` (license), and `-V` (version banner).

## Prerequisites
- Go toolchain (1.20+ recommended).
- The `lo` helper module used throughout the project. Ensure it is available in your `GOPATH` (the original project keeps it as a sibling module providing logging, argument helpers, numeric converters, etc.).
- Optional: `mkdssp3` or `mkdssp4` installed and on your `PATH` when using the comparison scripts or the built-in DSSP extraction (`dsspVersion` constant controls which binary is invoked).

## Build and Run
```powershell
# From the repository root
go build -o GoDSSE godsse.go godsse-*.go

# Run on a PDB file
./GoDSSE path/to/structure.pdb

# Run on an existing DSSP report
./GoDSSE path/to/report.dssp
```
On Windows PowerShell, use `./GoDSSE` or `GoDSSE.exe`. The program inspects the file extension (`.pdb` or `.dssp`) to decide whether it should parse coordinates or reuse an existing DSSP report.

## Output
GoDSSE prints two sections to standard output:
1. A DSSP-like residue table containing residue identifiers, assigned secondary structure, hydrogen bond partners and energies, and Kappa angles.
2. A sequence-style block (`SEQ`, `DSS`, `314`) showing per-residue assignments in chunks of 50 residues, followed by an overall "Successful Rate" that compares the internal assignment with the original DSSP labels when available.

## Testing and Comparison
The `test` directory contains batch drivers that run GoDSSE across curated PDB sets and compare the results with official DSSP output. They assume a `pdbFiles/` directory two levels up from the repository root.

- `test/check-dsse-no-missing-residue.go` iterates over structures listed in `NoMissingResidue.txt`, runs GoDSSE, and reports cases with imperfect matches.
- `test/checkSuccessfuleRateNot100.py` highlights residue-level hydrogen bond mismatches relative to `mkdssp3` output using ANSI colors.

Run them with the Go or Python interpreters respectively once prerequisites are installed.

## Configuration Notes
- Adjust `dsspVersion` in `godsse.go` if you want to call a different `mkdssp` binary or version. Version strings starting with `3` default to `mkdssp3`, version `4` to `mkdssp4 --output-format dssp`.
- The hydrogen bond thresholds (`MIN_HBE`, `MAX_HBE`, etc.) are defined in `godsse-hbond.go`. Tweaking them changes bridge detection sensitivity.
- Histograms used for debugging (`mResiduesPerAlphaHelixHistogram`, etc.) are only reported when `verbose` is toggled to `true`.

## Contributing
This code base predates Go modules and expects sibling helper packages. When extending it:
- Keep new files ASCII-only unless existing data already uses extended characters.
- Maintain compatibility with both PDB and DSSP input paths.
- Add focused comments only where complex logic benefits from extra context.

Feel free to adapt the scripts and thresholds to fit your dataset or mkdssp release. Contributions that modernize the build layout (e.g., adding `go.mod` with module replacements for `lo`) are welcome.
