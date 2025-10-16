package main

import (
	"math"
)

const (
	DEG180                 = 180.0
	DEG360         float32 = 360.0
	ARC2DEG        float64 = DEG180 / 3.14159265358979323846
)



func ResTKAPPs(ResAtoms []*residue) {
	numRes := len(ResAtoms)
	switch numRes {
	  case 0: 
	  	return 
	  case 1: 
	  	ResAtoms[0].TKAPPs = [5]float32{0, DEG360, DEG360, DEG360, DEG360} 
		return
	}
  
	TKAPPs		   := make([][5]float32, numRes)
	TKAPPs[0][0]  = 0  //模仿 DSSP 的做法：算不出角度的，填數值 360 (因為後續計算不可能出現 360)
	TKAPPs[0][1]  = DEG360
	  TKAPPs[0][2]  = DEG360
	  TKAPPs[0][3]  = DEG360
	  TKAPPs[0][4]  = DEG360
  
	  // TCO	: cosine of angle between Cprev, Oprev and Cthis, Othis
	  // KAPPA: vitrual bond defined by the three Ca atoms of CAprevprev, CAthis & CAnextnext
	  // ALPHA: vitrual torsion angle of CAprev, CAthis, CAnext & CAnextnext
	// phi	: the dihedral angle of Cprev, Nthis, CAthis & Cthis
	// psi	: the dihedral angle of Nthis, CAthis, Cthis & Nnext
	for i, Atoms := range ResAtoms[1:] {
		  /** /
	  if Atoms.C == nil && Atoms.CA == nil {
			  TKAPPs[i  ][0] = 0
			  TKAPPs[i  ][1] = DEG360
			  TKAPPs[i+2][1] = DEG360
			  TKAPPs[i  ][2] = DEG360
			  TKAPPs[i+1][2] = DEG360
		TKAPPs[i+1][3] = DEG360
		TKAPPs[i  ][4] = DEG360
		continue
	  }
		  /**/
  
		  //TCO, this res
		  if ResAtoms[i].C == nil || ResAtoms[i].O == nil || Atoms.C == nil || Atoms.O == nil {
			  TKAPPs[i+1][0] = 0
		  } else {
			  TKAPPs[i+1][0] = float32( CosAngle(ResAtoms[i].C, ResAtoms[i].O, Atoms.C, Atoms.O) )
		  }
		  
		  //KAPPA, this res
		  if i < 1 || i > numRes-4 {
			  TKAPPs[i+1][1] = DEG360
		  } else if ResAtoms[i-1].CA == nil || Atoms.CA == nil || ResAtoms[i+3].CA == nil{
			  TKAPPs[i+1][1] = DEG360
		  } else {
			  TKAPPs[i+1][1] = float32( math.Acos( CosAngle(ResAtoms[i-1].CA, Atoms.CA, Atoms.CA, ResAtoms[i+3].CA) ) * ARC2DEG )
		  }
		  /**/
		  //ALPHA this res
		  if i > numRes-4 {
			  TKAPPs[i+1][2] = DEG360
		  } else if ResAtoms[i].CA == nil || Atoms.CA == nil || ResAtoms[i+2].CA ==nil || ResAtoms[i+3].CA == nil {
			  TKAPPs[i+1][2] = DEG360
		  } else {
			  TKAPPs[i+1][2] = DihedralAngle(ResAtoms[i].CA, Atoms.CA, ResAtoms[i+2].CA, ResAtoms[i+3].CA)
		  }
		  /**/
	  //phi, this res
	  if ResAtoms[i].C == nil || Atoms.N == nil || Atoms.CA == nil || Atoms.C == nil {
		TKAPPs[i+1][3] = DEG360
	  } else {
		TKAPPs[i+1][3] = DihedralAngle(ResAtoms[i].C, Atoms.N, Atoms.CA, Atoms.C)
	  }
  
	  //psi, prev res
	  if ResAtoms[i].N == nil || ResAtoms[i].CA == nil || ResAtoms[i].C == nil || Atoms.N == nil{
		TKAPPs[i  ][4] = DEG360
	  } else {
		TKAPPs[i  ][4] = DihedralAngle(ResAtoms[i].N, ResAtoms[i].CA, ResAtoms[i].C, Atoms.N)
	  }
	} //for range ResAtoms
  
	TKAPPs[numRes-1][4] = DEG360
	
	for i, _ := range ResAtoms {
		ResAtoms[i].TKAPPs = TKAPPs[i] 
	} //for Protein loop: TKAPPs -> Protein
	// return TKAPPs
  } //func func ResTKAs(ResAtoms []backbone_NCaC) [][3]float32
  
  
  
  func CosAngle(Pa, Pb, Pc, Pd *[3]float64) float64 {
	  //Calculate vector AB, BC & CD
	Vab_x,  Vab_y,  Vab_z  :=  Pb[0] - Pa[0],  Pb[1] - Pa[1],  Pb[2] - Pa[2]
	Vcd_x,  Vcd_y,  Vcd_z  :=  Pd[0] - Pc[0],  Pd[1] - Pc[1],  Pd[2] - Pc[2]
  
	//Claulate the length of N1 & N2
	ll := math.Sqrt( Vab_x * Vab_x + Vab_y * Vab_y + Vab_z * Vab_z ) *
		  math.Sqrt( Vcd_x * Vcd_x + Vcd_y * Vcd_y + Vcd_z * Vcd_z )
				  
	  if ll == 0 {
			  return 1;
	  }
	  
	  return ( Vab_x * Vcd_x + Vab_y * Vcd_y + Vab_z * Vcd_z ) / ll
  } //func CosAngle(Pa, Pb, Pc, Pd *[3]float64) float32
  
  
  
  func DihedralAngle(Pa, Pb, Pc, Pd *[3]float64) float32 {
	//Calculate vector AB, BC & CD
	Vab_x,  Vab_y,  Vab_z  :=  Pb[0] - Pa[0],  Pb[1] - Pa[1],  Pb[2] - Pa[2]
	Vbc_x,  Vbc_y,  Vbc_z  :=  Pc[0] - Pb[0],  Pc[1] - Pb[1],  Pc[2] - Pb[2]
	Vcd_x,  Vcd_y,  Vcd_z  :=  Pd[0] - Pc[0],  Pd[1] - Pc[1],  Pd[2] - Pc[2]
  
	//Calculate normal vectors (N1 & N2) of the plane 1.abc & 2.bcd:
	//N1 = AB x BC, N2 = BC x CD
	  nulls  := &[3]float64{ 0, 0, 0}
	n1xyz  := &[3]float64{ Vab_y * Vbc_z  -  Vab_z * Vbc_y,
												   Vab_z * Vbc_x  -  Vab_x * Vbc_z,
												   Vab_x * Vbc_y  -  Vab_y * Vbc_x, }
  
	n2xyz  := &[3]float64{ Vbc_y * Vcd_z  -  Vbc_z * Vcd_y,
												   Vbc_z * Vcd_x  -  Vbc_x * Vcd_z,
												   Vbc_x * Vcd_y  -  Vbc_y * Vcd_x, }
													  
								  
	  
	  //Calculate the angle Theta between N1 & N2:
	//cos(theta) = (N1 . N2) / (|N1| * |N2|)
	//theta = acos( cos(theta) )
	cosTheta := CosAngle(n1xyz, nulls, n2xyz, nulls)
	  
	if cosTheta > 1.0 {
	  cosTheta =  1.0
	} else if cosTheta < -1.0 {
	  cosTheta = -1.0
	}
  
	/*Check the sign of theta
	sign := Vbc_x * (n1z * n2y - n1y * n2z) +
			Vbc_y * (n1x * n2z - n1z * n2x) +
			Vbc_z * (n1y * n2x - n1x * n2y)
	  */
	  
	  sign := Vbc_x * (n1xyz[2] * n2xyz[1] - n1xyz[1] * n2xyz[2]) +
			Vbc_y * (n1xyz[0] * n2xyz[2] - n1xyz[2] * n2xyz[0]) +
			Vbc_z * (n1xyz[1] * n2xyz[0] - n1xyz[0] * n2xyz[1])
					  
	//return theta
	if sign < 0.0 {
	  return float32(  math.Acos(cosTheta) * ARC2DEG )
	} else {
	  return float32( -math.Acos(cosTheta) * ARC2DEG )
	}
  } //func DihedralAngle