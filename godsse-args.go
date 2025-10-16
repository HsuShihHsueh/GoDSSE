package main

import (
  "lo"
  "strings"
)

func PrintHelp() {
	usage := `
mkdssp 3.1.4 options:
  -h [ --help ]         Display help message
  -i [ --input ] arg    Input PDB file (.pdb) or mmCIF file (.cif/.mcif), 
                        optionally compressed by gzip (.gz) or bzip2 (.bz2)
  -o [ --output ] arg   Output file, optionally compressed by gzip (.gz) or 
                        bzip2 (.bz2). Use 'stdout' to output to screen
  -v [ --verbose ]      Verbose output
  --version             Print version and citation info
  -d [ --debug ] arg    Debug level (for even more verbose output)

Examples: 
  ./GoDSSE 1crn.pdb

`
	lo.StdErr( lo.StrReplace(usage[1:], "\n", lo.BR) )
	lo.Exit()
} //func PrintHelp

func ProcessArgs() {
	if len(lo.Args) <= 1 { PrintHelp() }

	pdbFile = lo.Args[1]
	format  = GetLastSlice(strings.Split(pdbFile, "."))
  if format != "pdb" && format != "dssp" {
    PrintNoSuchFile()
  } //if not pdb and dssp
	if verbose {
		lo.StdErr(strings.ToUpper(format), "File:", pdbFile, "\n")
	} //if verbose
} //func ProcessArgs

func GetLastSlice(Strings []string) string {
	return Strings[len(Strings)-1]
} //func GetLast

func PrintNoSuchFile() {
  lo.StdErr("DSSP could not be created due to an error:\nNo such file\n")
  lo.Exit()
} //func PrintNoSuchFile