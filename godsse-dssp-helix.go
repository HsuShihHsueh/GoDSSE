package main

import (
	"lo"
)

func CalculateAlphaHelices(Protein []*residue) {
/************************************************
**                                             **
**  Step of Calculating Helix                  **
**  1. Set Helix Flag                          **
**  2. Set Bend  Flag                          **
**  3. Set helix_4 (alpha-helix)               **
**  4. Set helix_3 (3.10-helix)                **
**  5. Set helix_5 (pi-helix)                  **
**  6. Set turn or bend                        **
**  7. Count Alpha Helix and Verbose Histogram **
**  8. Set helix_ppii (collagen)               **
**                                             **
*************************************************/
	if verbose { lo.StdErr("Calculate Alpha Helices ...\n") }
	// 1. Set Helix Flag
	if verbose { lo.StdErr("  1. Set Helix Flag ...\n") }
	for stride:=3; stride<=5; stride++ {
		if len(Protein) < stride { continue }	
		for i:=0; i<len(Protein)-stride; i++ {
			if TestBond(Protein, i+stride, i) && NoChainBreak(Protein, i, i+stride) {
				Protein[i+stride].SetHelixFlag(stride, helixEnd)
				for j:=i+1; j<i+stride; j++ {
					if Protein[j].GetHelixFlag(stride) == helixNone {
						Protein[j].SetHelixFlag(stride, helixMiddle)
					} //if flag = helixNone
				} //for j loop
				if Protein[i].GetHelixFlag(stride) == helixEnd {
					Protein[i].SetHelixFlag(stride, helixStartAndEnd)
				} else {
					Protein[i].SetHelixFlag(stride, helixStart)
				}// if 
			} //if TestBond and NoChainBreak
		} //for i loop
	} //for stride loop
	// 2. Set Bend Flag
	if verbose { lo.StdErr("  2. Set Bend Flag ...\n") }
	for i, _ := range Protein {
		kappa := Protein[i].TKAPPs[1]
		Protein[i].bend = ( 70 < kappa && kappa < 360  )
	} //for Residues loop
	//3. Set helix_4 (alpha-helix)
	if verbose { lo.StdErr("  3. Set helix_4 (alpha-helix) ...\n") }
	for i:=1; i<len(Protein)-4; i++ {
		if Protein[i  ].IsFlag(4, helixStart, helixStartAndEnd) && 
		   Protein[i-1].IsFlag(4, helixStart, helixStartAndEnd) {
			for j:=i; j<=i+3; j++ {
				Protein[j].dsspSse = helix_4
			} //for j loop
		} //if ">>" exist
	} //for i loop
	//4. Set helix_3 (3.10-helix)
	if verbose { lo.StdErr("  4. Set helix_3 (3.10-helix) ...\n") }
	for i:=1; i<len(Protein)-3; i++ {
		if Protein[i  ].IsFlag(3, helixStart, helixStartAndEnd) && 
		   Protein[i-1].IsFlag(3, helixStart, helixStartAndEnd) {
			empty := true
			for j:=i; j<i+3 && empty; j++ {
				empty = Protein[j].dsspSse == loop    ||
						Protein[j].dsspSse == helix_3
			} //for j loop
			if empty {
				for j:=i; j<i+3; j++ {
					Protein[j].dsspSse = helix_3
				} //for j loop
			} // if empty
		} //if ">>" exist
	} //for i loop
	//5. Set helix_5 (pi-helix)
	if verbose { lo.StdErr("  5. Set helix_5 (pi-helix) ...\n") }
	for i:=1; i<len(Protein)-5; i++ {
		if Protein[i  ].IsFlag(5, helixStart, helixStartAndEnd) && 
		   Protein[i-1].IsFlag(5, helixStart, helixStartAndEnd) {
			empty := true
			for j:=i; j<i+5 && empty; j++ {
				empty = Protein[j].dsspSse == loop    ||
						Protein[j].dsspSse == helix_5 ||
						Protein[j].dsspSse == helix_4
			} //for j loop
			if empty {
				for j:=i; j<i+5; j++ {
					Protein[j].dsspSse = helix_5
				} //for j loop
			} // if empty
		} //if ">>" exist
	} //for i loop
	//6. Set turn or bend
	if verbose { lo.StdErr("  6. Set turn or bend ...\n") }
	for i:=1; i<len(Protein)-1; i++ {
		if Protein[i].dsspSse == loop {
			isTurn := false
			for stride:=3; stride<=5 && !isTurn; stride++ {
				for k:=1; k<stride && !isTurn; k++ {
					isTurn = (i>=k) && Protein[i-k].IsFlag(stride, helixStart, helixStartAndEnd)
				} //for k loop
			} //for stride loop
			if isTurn {
				Protein[i].dsspSse = turn
			} else if Protein[i].bend {
				Protein[i].dsspSse = bend
			} //if isTurn
		} //if sse == loop
	} //for i loop
	//7. Count Alpha Helix and Verbose Histogram
	if verbose { lo.StdErr("  7. Count Alpha Helix and Verbose Histogram ...\n") }
	count_helix_4 := 0
	for _, residue := range Protein {
		if residue.dsspSse == helix_4 {
			count_helix_4++
		} else if count_helix_4 != 0{
			helix_length := lo.MinInt(count_helix_4-1, 29)
			mResiduesPerAlphaHelixHistogram[helix_length]++
			count_helix_4 = 0
		} //if count
	} //for Residues loop
	if verbose { 
		Slices := [30]int {}
		for i, _ := range Slices { Slices[i] = (i+1) % 10 }
		VerboseHistogram("*** Histograms of ***", Slices)
		VerboseHistogram("Residues Per Alpha Helix"       , mResiduesPerAlphaHelixHistogram    )
		VerboseHistogram("Parallel Bridges Per Ladder"    , mParallelBridgesPerLadderHistogram    )
		VerboseHistogram("Antiparallel Bridges Per Ladder", mAntiparallelBridgesPerLadderHistogram) 
		VerboseHistogram("Ladders Per Sheet"              , mLaddersPerSheetHistogram             )
	}
	//8. Set helix_ppii (collagen)
	if dsspVersion[0] < '4' { return } //calculate collagen for version 4.0 upper
	if verbose { lo.StdErr("  8. Set helix_ppii (collagen) ...\n") }
	const epsilon = 29;
	const phi_min = -75 - epsilon;
	const phi_max = -75 + epsilon;
	const psi_min = 145 - epsilon;
	const psi_max = 145 + epsilon;
	for i:=1; i<len(Protein)-3; i++ {
		// Filter out phi psi angle that are not in collagen 
		if	phi_min > Protein[i + 0].TKAPPs[3] || Protein[i + 0].TKAPPs[3] > phi_max ||
			phi_min > Protein[i + 1].TKAPPs[3] || Protein[i + 1].TKAPPs[3] > phi_max ||
			phi_min > Protein[i + 2].TKAPPs[3] || Protein[i + 2].TKAPPs[3] > phi_max { continue }

		if	psi_min > Protein[i + 0].TKAPPs[4] || Protein[i + 0].TKAPPs[4] > psi_max ||
			psi_min > Protein[i + 1].TKAPPs[4] || Protein[i + 1].TKAPPs[4] > psi_max ||
			psi_min > Protein[i + 2].TKAPPs[4] || Protein[i + 2].TKAPPs[4] > psi_max { continue }
		// Set hexliFalg
		if Protein[i].PPHelixFlag == helixNone {
			Protein[i].PPHelixFlag = helixStart
		} else if Protein[i].PPHelixFlag == helixEnd {
			Protein[i].PPHelixFlag = helixStartAndEnd
		} //if PPHelixFlag
		Protein[i + 1].PPHelixFlag = helixMiddle
		Protein[i + 2].PPHelixFlag = helixEnd
		for j:=i; j<i+3; j++ {
			if Protein[j].dsspSse == loop {
				Protein[j].dsspSse = helix_ppii
			} // if sse is loop
		}
	} //for i loop
} //func CalculateAlphaHelices







