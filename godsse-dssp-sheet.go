package main

import (
	"lo"
)

func CalculateBetaSheets(Protein []*residue) {
	/**************************************************
	 **                                               **
	 ** Step of Calculating Sheet                     **
	 ** 1. TestBridge   (Generating Bridge)           **
	 ** 2. ExtendLadder (Detecting beta-bugle)        **
	 ** 3. Sheet        (Bridges to Sheet)             **
	 ** 4. MarkStrands  (Set Strands Flag)           **
	 **                                               **
	 ***************************************************/
	if verbose {
		lo.StdErr("Calculate Beta Sheets ...\n")
	}
	//1. TestBridge   (Generating Bridge)
	if verbose {
		lo.StdErr("  1. TestBridge   (Generating Bridge) ...\n")
	}
	Bridges := []Bridge{}
	if len(Protein) > 4 {
		// if sequence length of Residues < 4 then skip
		for ri := 1; ri < len(Protein)-4; ri++ {
			for rj := ri + 3; rj < len(Protein)-1; rj++ {
				bType := TestBridge(Protein, ri, rj)
				if bType == NoBridge {
					continue
				}
				if verbose {
					out := lo.Sprintf("    %s: %3s,%3s\n",
						bType,
						Protein[ri].resID,
						Protein[rj].resID,
					)
					lo.StdErr(out)
				} //if verbose
				found := false
				for i_bridge, bridge := range Bridges {
					if bType != bridge.bType || ri != bridge.iStrand[len(bridge.iStrand)-1]+1 {
					} else if (bType == Parallel && rj == Bridges[i_bridge].jStrand[len(bridge.jStrand)-1]+1) {
						Bridges[i_bridge].iStrand = append(Bridges[i_bridge].iStrand, ri)
						Bridges[i_bridge].jStrand = append(Bridges[i_bridge].jStrand, rj)
						found = true
						break
					} else if (bType == AntiParallel && rj == Bridges[i_bridge].jStrand[0]-1) {
						Bridges[i_bridge].iStrand = append(Bridges[i_bridge].iStrand, ri)
						Bridges[i_bridge].jStrand = append([]int{rj}, Bridges[i_bridge].jStrand...)
					}//if
				} //for Bridges loop
				if !found {
					bridge := Bridge{
						bType:   bType,
						iStrand: []int{ri},
						jStrand: []int{rj},
						ladder:  -1,
						sheet:   -1,
					}
					Bridges = append(Bridges, bridge)
				} //if not found
			} //for j loop: 去頭去尾以符合TestBridge, 最大轉彎+3
		} //for i loop: 去頭去尾以符合TestBridge
	} // if length of protein > 4
	if verbose {
		VerboseBridge(Bridges)
	}
	//2. ExtendLadder (Detecting beta-bugle)
	if verbose {
		lo.StdErr("  2. ExtendLadder (Detecting beta-bugle) ...\n")
	}
	for b1 := 0; b1 < len(Bridges); b1++ {
		for b2 := b1 + 1; b2 < len(Bridges); b2++ {
			/**  Example: Two Parallel Strand
			 **       --jStrand--      b1     --iStrand--
			 **        b1_jS_head->  \\---\\  <-b1_iS_head
			 **                       \\---\\
			 **           b1_jS_tail-> \\---\\ <-b1_iS_tail
			 **  3 < shortTurnLength -> |    |  <- longTurnLength > 6
			 **           b2_jS_head-> //---// <-b2_iS_head
			 **                       //---//
			 **         b2_jS_tail-> //---// <-b2_iS_tail
			 **       	--jStrand--      b2     --iStrand--
			/**/
			const longTurnLength = 6
			const shortTurnLength = 3
			// b1_iS_head := Bridges[b1].iStrand[0]						// ibi in dssp TODO: fixed uint32 bug
			// b1_jS_head := Bridges[b1].jStrand[0]						// jbi in dssp
			// b2_iS_head := Bridges[b2].iStrand[0]						// ibj in dssp
			// b2_jS_head := Bridges[b2].jStrand[0]						// jbj in dssp
			// b1_iS_tail := Bridges[b1].iStrand[len(Bridges[b1].iStrand)-1]	// iei in dssp
			// b1_jS_tail := Bridges[b1].jStrand[len(Bridges[b1].jStrand)-1]	// jei in dssp
			// b2_iS_tail := Bridges[b2].iStrand[len(Bridges[b2].iStrand)-1]	// iej in dssp
			// b2_jS_tail := Bridges[b2].jStrand[len(Bridges[b2].jStrand)-1]	// jej in dssp
			b1_iS_head := uint32(Bridges[b1].iStrand[0])                          // ibi in dssp
			b1_jS_head := uint32(Bridges[b1].jStrand[0])                          // jbi in dssp
			b2_iS_head := uint32(Bridges[b2].iStrand[0])                          // ibj in dssp
			b2_jS_head := uint32(Bridges[b2].jStrand[0])                          // jbj in dssp
			b1_iS_tail := uint32(Bridges[b1].iStrand[len(Bridges[b1].iStrand)-1]) // iei in dssp
			b1_jS_tail := uint32(Bridges[b1].jStrand[len(Bridges[b1].jStrand)-1]) // jei in dssp
			b2_iS_tail := uint32(Bridges[b2].iStrand[len(Bridges[b2].iStrand)-1]) // iej in dssp
			b2_jS_tail := uint32(Bridges[b2].jStrand[len(Bridges[b2].jStrand)-1]) // jej in dssp
			isDiffbType := Bridges[b1].bType != Bridges[b2].bType
			isChainBreak1 := !NoChainBreak(Protein, lo.MinInt(int(b1_iS_head), int(b2_iS_head)), lo.MaxInt(int(b1_jS_tail), int(b2_jS_tail)))
			isChainBreak2 := !NoChainBreak(Protein, lo.MinInt(int(b1_jS_head), int(b2_jS_head)), lo.MaxInt(int(b1_jS_tail), int(b2_jS_tail)))
			isTooLong := (b2_iS_head - b1_iS_tail) >= longTurnLength
			isDiffDirect := (b1_iS_tail >= b2_iS_head && b1_iS_head <= b2_iS_tail)
			if debug {
				lo.Printf("%d, %d: %v %v %v %v %v\n", b1, b2, isDiffbType, isChainBreak1, isChainBreak2, isTooLong, isDiffDirect)
				lo.Printf("b2_iS_head:%v, b1_iS_tail:%v, b1_iS_head:%v, b2_iS_tail:%v\n", b2_iS_head+1, b1_iS_tail+1, b1_iS_head+1, b2_iS_tail+1)
				lo.Printf("b2_jS_head:%v, b1_jS_tail:%v, b1_jS_head:%v, b2_jS_tail:%v\n", b2_jS_head+1, b1_jS_tail+1, b1_jS_head+1, b2_jS_tail+1)
			}
			if isDiffbType || isChainBreak1 || isChainBreak2 || isTooLong || isDiffDirect {
				continue
			}
			var bugle bool
			if Bridges[b1].bType == Parallel {
				bugle = ((b2_jS_head-b1_jS_tail < 6 && b2_iS_head-b1_iS_tail < 3) || (b2_jS_head-b1_jS_tail < 3))
			} else {
				bugle = ((b1_jS_head-b2_jS_tail < 6 && b2_iS_head-b1_iS_tail < 3) || (b1_jS_head-b2_jS_tail < 3))
			}
			if bugle {
				Bridges[b1].iStrand = append(Bridges[b1].iStrand, Bridges[b2].iStrand...)
				if Bridges[b1].bType == Parallel {
					Bridges[b1].jStrand = append(Bridges[b1].jStrand, Bridges[b2].jStrand...)
				} else {
					Bridges[b1].jStrand = append(Bridges[b2].jStrand, Bridges[b1].jStrand...)
				} //determint Parallel or AntiParallel

				Bridges = append(Bridges[:b2], Bridges[b2+1:]...)
				if verbose {
					lo.StdErr("    Detected Beta Bugle ", b1, ", ", b2, "\n")
				}
				b2--
			} //if bugle
		} //for b2 loop
	} //for b1 loop
	if verbose {
		VerboseBridge(Bridges)
	}
	//3. Sheet        (Bridges to Sheet)
	if verbose {
		lo.StdErr("  3. Sheet        (Strnds to Sheet) ...\n")
	}
	Laddersets := []*Bridge{}
	for i_bridge, bridge := range Bridges {
		Laddersets = append(Laddersets, &Bridges[i_bridge])
		len_bridge := lo.MinInt(len(bridge.iStrand), kHistogramSize) // Begin
		if bridge.bType == Parallel {                                // this can delete
			mParallelBridgesPerLadderHistogram[len_bridge-1] += 1 // this can delete
		} else { // this can delete
			mAntiparallelBridgesPerLadderHistogram[len_bridge-1] += 1 // this can delete
		} // if Parallel else AntiParallel                                 // End
	} //for bridge loop
	sheet, ladder := 1, 0
	for len(Laddersets) != 0 {
		Sheetsets := []*Bridge{Laddersets[0]}
		Laddersets = Laddersets[1:]
		for done := false; !done; {
			done = true
			for i_s := 0; i_s < len(Sheetsets); i_s++ {
				for i_l := 0; i_l < len(Laddersets); i_l++ {
					if Linked(Sheetsets[i_s], Laddersets[i_l]) {
						Sheetsets = append(Sheetsets, Laddersets[i_l]) // set::insert in dssp, but does not effect
						if i_l == len(Laddersets)-1 {
							Laddersets = Laddersets[:i_l]
						} else {
							Laddersets = append(Laddersets[:i_l], Laddersets[i_l+1:]...)
						} //if i_l is the last of Laddersets
					} //if Linked
				} //for Laddersets loop
				if !done {
					break
				}
			} //for Sheetsets loop
		} //for done loop
		for i_s, _ := range Sheetsets {
			Sheetsets[i_s].ladder = ladder
			Sheetsets[i_s].sheet = sheet
			ladder++
		} //for Sheetsets loop
		sheet++
		nrOfLaddersPerSheet := lo.MinInt(len(Sheetsets), kHistogramSize) // Begin
		if nrOfLaddersPerSheet == 1 && len(Sheetsets[0].iStrand) > 1 {
			mLaddersPerSheetHistogram[0] += 1
		} else if nrOfLaddersPerSheet > 1 {
			mLaddersPerSheetHistogram[nrOfLaddersPerSheet-1] += 1
		} //if
		if verbose {
			VerboseSheet(Sheetsets)
		}
	} // while loop, continue when Laddersets isn't empty
	//4. MarkStrands  (Set Strands Flag)
	if verbose {
		lo.StdErr("  4. MarkStrands  (Set Strands Flage) ...\n")
	}
	betai, betaj := 0, 0
	for _, bridge := range Bridges {
		for _, i := range bridge.iStrand {
			if Protein[i].betaPartner[0].parner_id != -1 {
				betai = 1
				break
			} //if parner id exist
		} //for iStrand loop
		for _, j := range bridge.jStrand {
			if Protein[j].betaPartner[0].parner_id != -1 {
				betai = 1
				break
			} //if parner id exist
		} //for jStrand loop
		var ss DsspSse
		if len(bridge.iStrand) > 1 {
			ss = strand
		} else {
			ss = betabridge
		} //determine strand or betabridge
		switch bridge.bType {
		case Parallel:
			for j, i := range bridge.iStrand {
				Protein[i].betaPartner[betai] = BridgePartner{
					parner_id: j,
					ladder:    bridge.ladder,
					bType:     Parallel,
				} // betParnter
			} //for iStrand loop
			for j, i := range bridge.jStrand {
				Protein[i].betaPartner[betaj] = BridgePartner{
					parner_id: j,
					ladder:    bridge.ladder,
					bType:     Parallel,
				} // betaPartner
			} //for jStrand loop
		case AntiParallel:
			lenStrand := len(bridge.jStrand)
			for j, i := range bridge.iStrand {
				Protein[i].betaPartner[betai] = BridgePartner{
					parner_id: lenStrand - j,
					ladder:    bridge.ladder,
					bType:     AntiParallel,
				} // betParnter
			} //for iStrand loop
			for j, i := range bridge.jStrand {
				Protein[i].betaPartner[betaj] = BridgePartner{
					parner_id: lenStrand - j,
					ladder:    bridge.ladder,
					bType:     AntiParallel,
				} // betaPartner
			} //for jStrand loop
		} //switch
		for i := bridge.iStrand[0]; i <= bridge.iStrand[len(bridge.iStrand)-1]; i++ {
			if Protein[i].dsspSse != strand {
				Protein[i].dsspSse = ss
			} //if SSE is strand
			Protein[i].sheet = bridge.sheet
		} // for iStrand loop
		for j := bridge.jStrand[0]; j <= bridge.jStrand[len(bridge.jStrand)-1]; j++ {
			if Protein[j].dsspSse != strand {
				Protein[j].dsspSse = ss
			} //if SSE is strand
			Protein[j].sheet = bridge.sheet
		} // for iStrand loop
	} //for Bridges loop
} //func CalculateBetaSheets

var mResiduesPerAlphaHelixHistogram = [kHistogramSize]int{}
var mParallelBridgesPerLadderHistogram = [kHistogramSize]int{}
var mAntiparallelBridgesPerLadderHistogram = [kHistogramSize]int{}
var mLaddersPerSheetHistogram = [kHistogramSize]int{}

func Linked(s *Bridge, l *Bridge) bool {
	return IsIn(s.iStrand, l.iStrand) ||
		IsIn(s.iStrand, l.jStrand) ||
		IsIn(s.jStrand, l.iStrand) ||
		IsIn(s.jStrand, l.jStrand)
} //func Linked

func IsIn(Strand_1 []int, Strand_2 []int) bool {
	for _, s1 := range Strand_1 {
		for _, s2 := range Strand_2 {
			if s1 == s2 {
				return true
			} // if s1 == s2
		} //for Strand_2 loop
	} //for Strand_1 loop
	return false
}

func MergeBridge(Strand_1 []int, Strand_2 []int) []int {
	Strand_Merge := []int{}
	beg := Strand_1[0]
	end := Strand_2[len(Strand_2)-1]
	if beg < end {
		for i := beg; i <= end; i++ {
			Strand_Merge = append(Strand_Merge, i)
		} //for i loop
	} else {
		for i := beg; i >= end; i-- {
			Strand_Merge = append(Strand_Merge, i)
		} //for i loop
	} //if
	return Strand_Merge
} //func MergeBridge

func VerboseBridge(Bridges []Bridge) {
	out := ""
	for i_bridge, bridge := range Bridges {
		out += lo.Sprintf("    Bridge-%d, size=%d, type=%s", i_bridge, len(bridge.iStrand), string(bridge.bType))
		i_out, j_out := "\n      i: ", "\n      j: "
		for i_istrand := range bridge.iStrand {
			i_out += lo.Sprintf("%d,", bridge.iStrand[i_istrand]+1)
			j_out += lo.Sprintf("%d,", bridge.jStrand[i_istrand]+1)
			// out   += lo.Sprintf("  i: %v, j: %v\n", bridge.iStrand[i_istrand]+1, bridge.jStrand[i_istrand]+1)
		} //for i Strand loop
		out += i_out[:len(i_out)-1] + j_out[:len(j_out)-1] + "\n"
	} //for Bridges loop
	lo.StdErr(out)
}

func VerboseHistogram(name string, Histograms [kHistogramSize]int) {
	out := "    [ "
	for _, n := range Histograms {
		out += lo.Sprintf("%2v ", n)
	} //for Histograms loop
	out += lo.Sprintf("] %s\n", name)
	lo.StdErr(out)
} //func VerboseHistogram: for verbose

func VerboseSheet(Sheetsets []*Bridge) {
	out := ""
	for i, bridge := range Sheetsets {
		out += lo.Sprintf("    Bridge-%d, sheet:%2d, ladder:%2d, %s, ", i, bridge.sheet, bridge.ladder, bridge.bType)
		for _, iStrand := range bridge.iStrand {
			out += lo.Sprintf("%v ", iStrand+1)
		} //for iStrand loop
		out += lo.Sprintf("<=> ")
		for _, jStrand := range bridge.jStrand {
			out += lo.Sprintf("%v ", jStrand+1)
		} //for jStrand loop
		out += "\n"
	} //for Sheetsets loop
	lo.StdErr(out)
} //func VerboseSheet: for verbose
