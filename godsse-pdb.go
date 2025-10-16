package main

import (
	"lo"
	"strings"
)


var Gbl_AAMap = map[string]string{
  `BCK`: "X",
  `GLY`: "G",
  `ALA`: "A",
  `SER`: "S",
  `CYS`: "C",
  `VAL`: "V",
  `THR`: "T",
  `ILE`: "I",
  `PRO`: "P",
  `MET`: "M",
  `ASP`: "D",
  `ASN`: "N",
  `LEU`: "L",
  `LYS`: "K",
  `GLU`: "E",
  `GLN`: "Q",
  `ARG`: "R",
  `HIS`: "H",
  `PHE`: "F",
  `TYR`: "Y",
  `TRP`: "W",
  `ASX`: "B",
  `GLX`: "Z",
  `CYX`: "C",
} //Gbl_AAMap


func ReadPdb(pdbFile string) ([]*residue, []*[3]float64) {
	/*
COLUMNS        DATA TYPE       CONTENTS
--------------------------------------------------------------------------------
 1 -  6        Record name     "ATOM  "
 7 - 11        Integer         Atom serial number.
13 - 16        Atom            Atom name.
17             Character       Alternate location indicator.
18 - 20        Residue name    Residue name.
22             Character       Chain identifier.
23 - 26        Integer         Residue sequence number.
27             AChar           Code for insertion of residues.
31 - 38        Real(8.3)       Orthogonal coordinates for X in Angstroms.
39 - 46        Real(8.3)       Orthogonal coordinates for Y in Angstroms.
47 - 54        Real(8.3)       Orthogonal coordinates for Z in Angstroms.
55 - 60        Real(6.2)       Occupancy.
61 - 66        Real(6.2)       Temperature factor (Default = 0.0).
73 - 76        LString(4)      Segment identifier, left-justified.
77 - 78        LString(2)      Element symbol, right-justified.
79 - 80        LString(2)      Charge on the atom.
*/
	Lines		 := strings.Split( lo.ReadFile(pdbFile), "\n" )
	numLines := len(Lines)
	// if numLines < 1 { return nil, nil }
	if numLines==1 && len(Lines[0])==0 { PrintNoSuchFile() } //allen 06-02
	
	
	var seq, resId_last string
	var resIdx int = -1
	var resGot bool
	
	Residues := make([]*residue, 0, numLines>>1)
	CaXYZs	 := make([]*[3]float64, 0, numLines>>1)
	
	for _, line := range Lines {
		if len(line) < 54 { continue }
		
		record := line[0:6]
		if record == "TER   " { ResTKAPPs(Residues); return Residues, CaXYZs } //TODO: add multiple-chain
		
		if record != "ATOM  " { continue }

		if resId := strings.TrimSpace(line[22:27]); resId != resId_last {
			resIdx++
			resGot		 = false
			Residues	 = append(Residues, &residue{ resID : resId })
			CaXYZs		 = append(CaXYZs, nil)
			resId_last = resId
		} else if resGot { continue }
		
		XYZ := &[3]float64{
			lo.Str2F64( strings.TrimSpace(line[30:38]) ), //x
      lo.Str2F64( strings.TrimSpace(line[38:46]) ), //y
      lo.Str2F64( strings.TrimSpace(line[46:54]) ), //z
    }
		
		if CaXYZs[resIdx] == nil { //meeting the first atom of the current residue
      CaXYZs[resIdx] = XYZ

      if aa, got := Gbl_AAMap[ line[17:20] ];  got {
        seq 						 					+= aa
				Residues[resIdx].resName1  = aa
      } else {
        seq += "X"
				Residues[resIdx].resName1  = "X"
      }
    } //if
	  Residues[resIdx].chainName = line[21:22]
		switch line[12:16] {
      case " N  ": Residues[resIdx].N  = XYZ
      case " CA ": Residues[resIdx].CA = XYZ; CaXYZs[resIdx] = XYZ
      case " C  ": Residues[resIdx].C  = XYZ
			case " O  ": Residues[resIdx].O  = XYZ
			case " H  ": Residues[resIdx].H  = XYZ
    //   default    : resGot = true  //加速用，風險是若遇到不合標準格式的PDB檔，NCaC會取不滿
    }
	  Residues[resIdx].dsspSse     = loop
	  Residues[resIdx].HelixFlags  = [3]HelixFlag { helixNone, helixNone, helixNone }
	  Residues[resIdx].PPHelixFlag = loop 
	  Residues[resIdx].dsspTest    = loop
	} //for line
	ResTKAPPs(Residues); return Residues, CaXYZs
} //func ReadPdb


func PrintReadingProtein(Protein []*residue) {
	lo.Println(" Residue | A |  N-H-->O    O-->H-N    N-H-->O    O-->H-N |    TCO Kappa Alpha   Phi   Psi |   X-CA  Y-CA  Z-CA")
	for idx, res := range Protein {

		HBondEnergies := [4]float64 {
			res.HBondAcceptor[0].energy,
			res.HBondDonor[0].energy,
			res.HBondAcceptor[1].energy,
			res.HBondDonor[1].energy,
		}
		HBondRess := [4]int {
			res.HBondAcceptor[0].Res.GetIdx(Protein) - idx,
			res.HBondDonor[0].Res.GetIdx(Protein)    - idx,
			res.HBondAcceptor[1].Res.GetIdx(Protein) - idx,
			res.HBondDonor[1].Res.GetIdx(Protein)    - idx,
		}
		for i, _ := range HBondRess {
			if HBondEnergies[i] == 0.0 {
				HBondRess[i] = 0
			} //if energy == 0
		} //for HBondRess

		lo.Printf("%3d %3s%1s | %s |% 4v,% 2.1f  % 4v,% 2.1f  % 4v,% 2.1f  % 4v,% 2.1f | %6.3f%6.1f%6.1f%6.1f%6.1f | %6.1f%6.1f%6.1f\n", 
			idx+1,
			res.resID,
			res.chainName,
			res.resName1,
			HBondRess[0],
			HBondEnergies[0],
			HBondRess[1],
			HBondEnergies[1],
			HBondRess[2],
			HBondEnergies[2],
			HBondRess[3],
			HBondEnergies[3],
			res.TKAPPs[0],
			res.TKAPPs[1],
			res.TKAPPs[2],
			res.TKAPPs[3],
			res.TKAPPs[4],
			res.CA[0],
			res.CA[1],
			res.CA[2],			
		)
	} //for Protein loop
	lo.Exit()
} //func PrintReadingProtein


