package main

import (
  "lo"
  "strings"
)

// begin Color
const (
	RED                         = "1;31"
	GREEN                       = "1;32"
	YELLOW                      = "1;33"
	CYAN                        = "1;36"
) // end Color


func ReadDssp(pdbFile string) ([]*residue) {
/*
COLUMNS        DATA TYPE       CONTENTS
--------------------------------------------------------------------------------
 3 -  5        Integer         sequential resnumber, including chain breaks as extra residues
 8 - 10        Integer         original PDB resname, not nec. sequential, may contain letters
12             Character       one-letter chain ID, if any
14             Character       amino acid sequence in one letter code
17             Character       secondary structure summary based on columns 19-38
19             Character       3-turns/helix
20             Character       4-turns/helix
21             Character       5-turns/helix
22             Character       geometrical bend
23             Character       chirality
28 - 29        Integer         beta bridge partner resnum
32 - 33        Integer         beta bridge partner resnum
34             Character       beta sheet label
36 - 38        Integer         solvent accessibility
42 - 45        Integer         acceptor_low  shift residue number  
47 - 50        Integer         acceptor_low  energy
53 - 56        Integer         donor_low     shift residue number  
58 - 61        Integer         donor_low     energy
64 - 67        Integer         donor_high    shift residue number  
69 - 72        Integer         donor_high    energy
74 - 78        Integer         acceptor_high shift residue number  
80 - 83        Integer         acceptor_high energy
86 - 91        Integer         TCO
93 - 97        Integer         KAPPA
98 -103        Integer         ALPHA
104-109        Integer         PHI
110-115        Integer         PSI
116-122        Integer         X-CA
123-129        Integer         Y-CA
130-136        Integer         Z-CA
*/
	if verbose { lo.StdErr("Read data from DSSP ...\n") }

	Lines    := strings.Split( lo.ReadFile(pdbFile), "\n" )
	numLines := len(Lines)
	if numLines < 1 { return nil }
	Lines     = Lines[:numLines-1]

	Protein  := make([]*residue, 0, numLines>>1)	

	ok_read_dssp := false
	idx := 0
	Acc0_pair_idxs := []int {} 
	Acc1_pair_idxs := []int {} 
	Don0_pair_idxs := []int {} 
	Don1_pair_idxs := []int {}
	for _, line := range Lines {
		if len(line)>12 && line[5:12]=="RESIDUE" {
			ok_read_dssp = true
			continue
		} else if !ok_read_dssp {
			continue
		} // start read line
		Acc0_pair_idxs = append( Acc0_pair_idxs, lo.Int( line[42-1:45] ) + idx )
		Acc1_pair_idxs = append( Acc1_pair_idxs, lo.Int( line[64-1:67] ) + idx )
		Don0_pair_idxs = append( Don0_pair_idxs, lo.Int( line[53-1:56] ) + idx )
		Don1_pair_idxs = append( Don1_pair_idxs, lo.Int( line[75-1:78] ) + idx )
		Res := &residue {
			resID:    		lo.String( lo.Int(line[8-1:10]) ),
			resName1:		line[14-1:14],
			chainName:      line[12-1:12],
			HBondAcceptor: 	[2]haveHBond {
								haveHBond{  energy: lo.Float64( line[47-1:50] ) },
								haveHBond{  energy: lo.Float64( line[69-1:72] ) },
					  		},
			HBondDonor:    [2]haveHBond {
								haveHBond{  energy: lo.Float64( line[58-1:61] ) },
								haveHBond{  energy: lo.Float64( line[80-1:83] ) },
					  		},
			TKAPPs:      	[5]float32 {
								lo.Float32( line[ 86-1: 91] ),
								lo.Float32( line[ 93-1: 97] ),
								lo.Float32( line[ 98-1:103] ),
								lo.Float32( line[104-1:109] ),
								lo.Float32( line[110-1:115] ),
							},		
			CA   :      	&[3]float64 { 
					       		lo.Float64( line[116-1:122] ),
					       		lo.Float64( line[123-1:129] ),
					       		lo.Float64( line[130-1:136] ),
					    	},
			// initial data
			dsspTest:		DsspSse( line[17-1:17] ),
			dsspSse:		loop,
			HelixFlags: 	[3]HelixFlag { helixNone, helixNone, helixNone },
			PPHelixFlag: 	helixNone,
		}
		Protein = append(Protein, Res)
		idx++
	} // for read Lines loop
	for i, _ := range Protein {
		_ = i
		if Acc0_pair_idxs[i] > len(Protein) {
			lo.Println("i:",i,"acco:",Acc0_pair_idxs[i])
		}
		Protein[i].HBondAcceptor[0].Res = Protein[Acc0_pair_idxs[i]]
		Protein[i].HBondAcceptor[1].Res = Protein[Acc1_pair_idxs[i]]
		Protein[i].HBondDonor   [0].Res = Protein[Don0_pair_idxs[i]]
		Protein[i].HBondDonor   [1].Res = Protein[Don1_pair_idxs[i]]
	} //for Protein loop
	return Protein
} //func ReadDssp

func ReadSseFromDssp(Protein []*residue, pdbFile string) {
	command  := ""
	if dsspVersion[0] == '3' {
		command = lo.Sprintf("mkdssp3 %s", pdbFile)
	} else if dsspVersion[0] == '4' {
		command = lo.Sprintf("mkdssp4 --output-format dssp %s", pdbFile)
	} //if dsspVersion = 3.? or 4.?
	readline := lo.Shell_Exec(command) 
	Lines    := strings.Split(readline, "\n")
	numLines := len(Lines)
	if numLines < 1 { return }
	Lines     = Lines[:numLines-1]
	ok_read_dssp := false
	idx := 0
	for _, line := range Lines {
		if len(line)>12 && line[5:12]=="RESIDUE" {
			ok_read_dssp = true
			continue
		} else if !ok_read_dssp {
			continue
		} else if line[14-1:14]=="!" { //different chain or missing residue 
			continue
		}// start read line
		Protein[idx].dsspTest = DsspSse( line[17-1:17] )
		idx++
	} // for read Lines loop	
	return
} //func ReadSseOnly


func PrintDsspResult(Protein []*residue) {
	if verbose { lo.StdErr("Print DSSP Result ...\n") }
	out := ""
	out += "╔══════════╦═══════╦══════╦═══════════════════════════════════════════╦═══════╗\n"
	out += "║  RESIDUE ║ S D/3 ║P345S ║ N-H-->O     O-->H-N    N-H-->O    O-->H-N ║ KAPPA ║\n"
	out += "╠══════════╬═══════╬══════╬═══════════════════════════════════════════╬═══════╣\n"
	for idx, Residue := range Protein {
		HBondEnergies := [4]float64 {
			Residue.HBondAcceptor[0].energy,
			Residue.HBondDonor[0].energy,
			Residue.HBondAcceptor[1].energy,
			Residue.HBondDonor[1].energy,
		}
		HBondRess := [4]int {
			Residue.HBondAcceptor[0].Res.GetIdx(Protein) - idx,
			Residue.HBondDonor[0].Res.GetIdx(Protein)    - idx,
			Residue.HBondAcceptor[1].Res.GetIdx(Protein) - idx,
			Residue.HBondDonor[1].Res.GetIdx(Protein)    - idx,
		}
		for i, _ := range HBondRess {
			if HBondEnergies[i] == 0.0 {
				HBondRess[i] = 0
			} //if energy == 0
		} //for HBondRess
		out += lo.Sprintf(
			"║%4v%4v%1v ║ %s %s/%s ║%s%s%s%s%c ║% 4v,% 2.1f  % 4v,% 2.1f  % 4v,% 2.1f  % 4v,% 2.1f ║ %5.1f ║\n",
			idx+1,
			Residue.resID,
			Residue.chainName,
			Residue.resName1,
			Residue.dsspSse, Residue.dsspTest,
			Residue.PPHelixFlag,
			Residue.HelixFlags[0],
			Residue.HelixFlags[1],
			Residue.HelixFlags[2],
			" S"[lo.Int(Residue.bend)],
			HBondRess[0], HBondEnergies[0],
			HBondRess[1], HBondEnergies[1],
			HBondRess[2], HBondEnergies[2],
			HBondRess[3], HBondEnergies[3],
			Residue.TKAPPs[1],
		) //lo.Printf
	 } // print for 3 sequence 
	 out += "╚══════════╩═══════╩══════╩═══════════════════════════════════════════╩═══════╝\n"
	 lo.Print(out)
} //func PrintDsspResult 

func PrintSse(Protein []*residue) {
// REM                .         .         .         .         .               1EST
// SEQ  1    VVGGTEAQRNSWPSQISLQYRSGSSWAHTCGGTLIRQNWVMTAAHCVDRE   50          1EST
// STR       TBTTEE TTTTTTTEEEEEEEETTEEEEEEEEEEEETTEEEE GGGG TT               1EST
// REM                                                                        1EST
	if verbose { lo.StdErr("Print Secondary Structure ...\n") }
	failCount  := 0
	seqRes     := "" // sequence residue
	dssSse     := "" // dssp sceondary structure
	dssSse_314 := "" // dssp 3.1.4 version
	// strSse := "" // TODO: stride sceondary structure
	nLine     := 50
	protName4 := strings.Split(pdbFile, "\n")[0]
	protName4  = GetLastSlice( strings.Split(protName4, "/") )
	protName4  = strings.ToUpper(protName4[:4])
	lo.Printf("CHN  %-70s%s\n", pdbFile, protName4)
	for i, residue := range Protein {
		seqRes += string(residue.resName1)
		dssSse += string(residue.dsspSse)
		dssSse_314 += string(residue.dsspTest)
		if i%nLine == nLine-1 || i == len(Protein)-1 {
			to   := (i / nLine + 1) * nLine
			from := to - nLine + 1
			lo.Printf("REM                .         .         .         .         .               %s\n", protName4)
			lo.Printf("SEQ  %-5d%-50s%5d          %s\n", from , seqRes, to, protName4)
			// DSS begin
			lo.Printf("DSS       ")
			for j:=0; j<50; j++ {
				if j>len(dssSse)-1 {
					lo.Print(" ")
				} else if dssSse[j] == dssSse_314[j] {
					lo.Print(dssSse[j:j+1])
				} else if dssSse[j:j+1] == string(loop) {
					lo.Cprint(RED, "C")
					failCount++
				} else {
					lo.Cprint(RED, dssSse[j:j+1])
					failCount++					
				} //if 
			} //for dssSse loop
			lo.Printf("               %s\n", protName4)
			// DSS end
			lo.Printf("314       %-50s               %s\n", dssSse_314, protName4)
			lo.Printf("REM                                                                        %s\n", protName4)
			seqRes, dssSse, dssSse_314 = "", "", ""
		}
	} //for Residues loop
	if true { 
		successfulRate := float64(failCount) / float64(len(Protein))
		successfulRate  = 100 * (1 - successfulRate)
		lo.Print( lo.Sprintf("\nSuccessful Rate: %.1f%% ...\n", successfulRate) ) 
	} //if verbose
} //func PrintSse