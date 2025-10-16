package main

import (
)


//### Constants
const (
  VER     = "0.0.1"
  verbose = false
  debug   = false
  dsspVersion = "3.1.4"
) //const

var pdbFile  string
var format   string

func main() {
  ProcessArgs()                        // godsse-dssp-args.go
  var Protein []*residue
  if format == "pdb" {
    Protein, _ = ReadPdb(pdbFile)    // godsse-pdb.go
    CalculateHBondEnergies(Protein)  // godsse-hbonds.go  
    //PrintReadingProtein(Protein)     // godsse-pdb.go  
    ReadSseFromDssp(Protein, pdbFile)// godsse-dssp-report.go
  } else {
    Protein = ReadDssp(pdbFile)      // godsse-dssp-report.go
  } // pdb or dssp file
  CalculateBetaSheets(Protein)         // godsse-dssp-sheet.go
  CalculateAlphaHelices(Protein)       // godsse-dssp-helix.go
  PrintDsspResult(Protein)             // godsse-dssp-report.go
  PrintSse(Protein)            // godsse-dssp-report.go
}
