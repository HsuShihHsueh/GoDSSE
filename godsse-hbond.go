package main

import (
	"lo"
	"lo/geom"
)

const (
	MIN_DIST	=  0.5
	MIN_CA_DIST =  9.0
	MIN_HBE 	= -9.9
	MAX_HBE		= -0.5 //+ 0.001 //TODO: delete 0.001 for reading dssp
	Q1Q2F		= -27.888 // = 0.42 * 0.2 * (-332)

	kHistogramSize  = 30             //VerboseHistogram
)

func CalculateHBondEnergies(Protein []*residue) {
	/**/
	Protein[0].H = Protein[0].N
	for i, Residue := range Protein[1:] {
		AssignHydrogen(Residue, Protein[i])
	}
	/**/
	CalHBondEs(Protein)
}

func AssignHydrogen(Res, PreRes *residue ) {
	//if Res.H != nil { return }
	
	XYZ   := *Res.N
	Res.H  = &XYZ
	
	if Res.resName1 != "P" {
		dCO := geom.Dist(PreRes.C, PreRes.O)
		
		Res.H[0] += (PreRes.C[0] - PreRes.O[0]) / dCO
		Res.H[1] += (PreRes.C[1] - PreRes.O[1]) / dCO
		Res.H[2] += (PreRes.C[2] - PreRes.O[2]) / dCO
		//lo.Exit(Res.H, Res.N)
	}
} //func AssignHydrogen

func CalHBondEs(Residues []*residue) {
	numResidues := len(Residues)
	
	for i, Residue1 := range Residues[:numResidues-1] {
		for _, Residue2 := range Residues[i+1:numResidues] {
			if geom.Dist(Residue1.CA, Residue2.CA) < MIN_CA_DIST {
				//lo.Println(Residue1.resName1, Residue2.resName1)
				CalHBondE(Residue1, Residue2)

				if Residue2 != Residues[i+1] {
					CalHBondE(Residue2, Residue1)
				}
			}
		} //for Residue2
	} //for Residue1
} //func CalHBondEs

func CalHBondE(Donor, Acceptor *residue) float64 {
	var energy float64
	
	if Donor.resName1 != "P" {
		dHO := geom.Dist(Donor.H, Acceptor.O)
		dHC := geom.Dist(Donor.H, Acceptor.C)
		dNC := geom.Dist(Donor.N, Acceptor.C)
		dNO := geom.Dist(Donor.N, Acceptor.O)
		
		//E = q1q2( 1/r(ON) + 1/r(CH) - 1/r(OH) - 1/r(CN) )*f
		if dHO < MIN_DIST || dHC < MIN_DIST || dNC < MIN_DIST || dNO < MIN_DIST { 
			energy = MIN_HBE 
		} else { 
			energy = Q1Q2F/dHO - Q1Q2F/dHC + Q1Q2F/dNC - Q1Q2F/dNO
		} 
		
		//lo.Println(energy)
		energy = lo.Round(energy*1000, 0) / 1000
		
		if energy < MIN_HBE { energy = MIN_HBE }
	}
	
	//update
	if energy < Donor.HBondAcceptor[0].energy {
		Donor.HBondAcceptor[1] 			  = Donor.HBondAcceptor[0]
		Donor.HBondAcceptor[0].Res    = Acceptor
		Donor.HBondAcceptor[0].energy = energy 
		
	} else if energy < Donor.HBondAcceptor[1].energy {
		Donor.HBondAcceptor[1].Res    = Acceptor
		Donor.HBondAcceptor[1].energy = energy
		
	}
	
	if energy < Acceptor.HBondDonor[0].energy {
		Acceptor.HBondDonor[1] 				= Acceptor.HBondDonor[0]
		Acceptor.HBondDonor[0].Res	  = Donor
		Acceptor.HBondDonor[0].energy = energy
		
	} else if energy < Acceptor.HBondDonor[1].energy {
		Acceptor.HBondDonor[1].Res	  = Donor
		Acceptor.HBondDonor[1].energy = energy
	}

	return energy
} //func CalHBondE
