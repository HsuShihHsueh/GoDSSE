package main

import (
	"lo"
)

/** TODO: Metge
	-     BW     <==>    SH    <==>   sarst
	- [ ] Protein        Prot         Residues+ResAtoms
	- [ ] []*residue     *[]residue
	- [ ] Residue        Res
	- [ ] *residue       *residue
	- [ ] haveHBond      Bond
	- [ ] HBondDonor     donor
	- [ ] HBondAcceptor  acceptor
	- [ ] Res            pair_id
	- [ ] TKAPPs         kappa
	- [ ] MAX_HBE        kMaxHBondEnergy
	- [ ]
/**/

type residue struct {
	// PDB info
	N, CA, C, O, H  *[3]float64
	resID,
	resName1		string
	chainName		string
	// hydrogen bond
	HBondDonor		[2]haveHBond //N-H-->O 
	HBondAcceptor	[2]haveHBond //O-->N-H
	TKAPPs			[5]float32
	// 	dssp needed
	betaPartner		[2]BridgePartner
	HelixFlags		[3]HelixFlag
	PPHelixFlag		HelixFlag
	sheet			int
	bend			bool
	dsspSse			DsspSse
	dsspTest		DsspSse
/***********************************************
 **	Residue Method:                           **
 ** ----------------------------------------- **
 ** GetIdx(Protein []*residue) int            **
 **	SetHelixFlag(stride int, flag string)     **
 **	GetHelixFlag(stride) string               **
 **	IsFlag(stride int, flag string) bool      **
 ***********************************************
 **	Protein function:                         **
 ** ----------------------------------------- **
 **	TestBond(ri int, rj int) bool             **
 **	TestBridge(ri int, rj int) BridgeType     **
 **	oChainBreak(from int, to int) bool        **
 ***********************************************/
} //Residue

type haveHBond struct {
	Res		 			*residue
	energy				float64
	// pair_idx			int               // strart from 0
} //HBond

type Bridge struct {
	bType		BridgeType
	iStrand		[]int
	jStrand		[]int
	ladder		int
	sheet		int
} // Bridge

type BridgePartner struct {
	parner_id	int
	ladder		int
	bType		BridgeType
}

// Begin BridgeType
type BridgeType string
const (
	NoBridge	 BridgeType = "NoBridge"
	Parallel	 BridgeType = "Parallel"
	AntiParallel BridgeType = "AntiParallel"
) //const
// End BridgeType

//begin HelixFlag
type HelixFlag string
const (
	helixNone        = " "
	helixStart       = ">"
	helixEnd         = "<"
	helixStartAndEnd = "X"
	helixMiddle      = "0"
)
//end HelixFlag

// begin SecondaryStructureElement
type DsspSse string
const (
	helix_3    = "G"
	helix_4    = "H"
	helix_5    = "I"
	helix_ppii = "P"
	betabridge = "B"
	strand     = "E"
	turn       = "T"
    bend       = "S"
	loop       = " "
)
//end SecondaryStructureElement


/**************  Residue  Method  *****************/
func (Residue *residue) GetIdx(Protein []*residue) int {
	for idx, _ := range Protein {
		if Protein[idx] == Residue {
			return idx
		}
	} //for Protein loop
	return -1
} //func GetResidue

func (Residue *residue) SetHelixFlag(stride int, flag HelixFlag) {
	Residue.HelixFlags[stride-3] = flag
} //func SetHelixFlag

func (Residue *residue) GetHelixFlag(stride int) HelixFlag {
	return Residue.HelixFlags[stride-3]
} //func GetHelixFlag

func (Residue *residue) IsFlag(stride int, Flags ...HelixFlag) bool {
	re := false
	for _, flag := range Flags {
		re = re ||  Residue.HelixFlags[stride-3] == flag
	} //for Flags loop
	return re
} //func IsFlag

/************** Protein  Function  *****************/
func TestBond(Protein []*residue, ri int, rj int) bool {
	re :=  (
		Protein[ri].HBondAcceptor[0].Res == Protein[rj] && 
		Protein[ri].HBondAcceptor[0].energy < MAX_HBE ) || (	
		Protein[ri].HBondAcceptor[1].Res == Protein[rj] && 
		Protein[ri].HBondAcceptor[1].energy < MAX_HBE ) 
	// if debug && re { lo.StdErr(ri, "---", rj, "\n") }
	if debug && ri==17 && rj==20 { lo.StdErr(ri, "---", rj, "\n") }
	if debug && ri==20 && rj==17 { lo.StdErr(ri, "---", rj, "\n") }
	return re
} //func TestBond

func TestBridge(Protein []*residue, ri int, rj int) BridgeType {

	if	1 > ri && ri > len(Protein)-1 && NoChainBreak(Protein, ri-1, rj+1) &&
		1 > rj && rj > len(Protein)-1 && NoChainBreak(Protein, ri-1, rj+1) {
		return NoBridge
	} // if out of range
	
	switch {
		case TestBond(Protein, rj, ri-1) && TestBond(Protein, ri+1, rj): return Parallel  
		//	i-1  i  i+1
		//     ↖   ↙
		//	j-1  j  j+1
		case TestBond(Protein, ri, rj-1) && TestBond(Protein, rj+1, ri): return Parallel  
		//	i-1  i  i+1
		//      ↙  ↖   
		//	j-1  j  j+1
		case TestBond(Protein, rj, ri) && TestBond(Protein, ri, rj): return AntiParallel
		//	i-1  i  i+1
		//       ⇅  
		//	j-1  j  j+1
		case TestBond(Protein, ri+1, rj-1) && TestBond(Protein, rj+1, ri-1): return AntiParallel
		//	i-1  i  i+1
		//   ↑       ↓
		//	j-1  j  j+1		
		default: return NoBridge
	} //switch bond
	return NoBridge
} //func TestBridge

func NoChainBreak(Protein []*residue, from int, to int) bool {
	isSameChain := Protein[from].chainName == Protein[to].chainName
	return isSameChain 
	if isSameChain {
		//TODO: check for missing residue
		return true
	} else {
		return false
	} //if isSameChain
} //func NoChainBreak
