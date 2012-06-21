MODULE YOMFPDIM

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! === Full-POS DIMENSIONNING ====

! NFPGT1 : number of fields out of vertical post-processing
! NFPAUXB: number of vertically post-processed fields to remain unfited (Both 2D and 3D)
! NFPVEC : number of vector fields to be fitted
! NFPVECG: global number of vector fields to be fitted
! NFPSCA : number of scalar fields to be fitted
! NFPSCAG: global number of scalar fields to be fitted
! NFPSPD : number of derived vertically pp. fields to be fited, for one horizontal subdomain.
! NFPSPB : number of derived vertically pp. fields to be fited, for the max. number of horizontal domains.
! NFPGT0B: number of fields to be horizontally post-processed (Both 2D and 3D)
! NFPDYNB: number of post-processed dynamic fields.
! NFPPHYB: number of post-processed physical fields.
! NFPCFUB: number of post-processed cumulated fluxes
! NFPXFUB: number of post-processed instantaneous fluxes
! NFPFBUF: number of fileds in current post-processing buffer (physical fields for the time being)
! NFPIVEC: number of spectral vector fields to be transformed in gridpoints
! NFPISCA: number of spectral scalar fields to be transformed in gridpoints
! NFPIVECG: global number of spectral vector fields to be transformed in gridpoints
! NFPISCAG: global number of spectral scalar fields to be transformed in gridpoints
! NAFPOS : number of primitive fields for post-processing on surface-dependent levels

! NB : NFPSPD,NFPSPB,NFPSCA,NFPVEC,NFPISCA,NFPIVEC  are local per V-set.

INTEGER_M :: NFPGT1
INTEGER_M :: NFPAUXB
INTEGER_M :: NFPVEC
INTEGER_M :: NFPSCA
INTEGER_M :: NFPSPD
INTEGER_M :: NFPSPB
INTEGER_M :: NFPGT0B
INTEGER_M :: NFPDYNB
INTEGER_M :: NFPPHYB
INTEGER_M :: NFPCFUB
INTEGER_M :: NFPXFUB
INTEGER_M :: NFPSCAG
INTEGER_M :: NFPVECG
INTEGER_M :: NFPFBUF
INTEGER_M :: NFPIVEC
INTEGER_M :: NFPISCA
INTEGER_M :: NFPIVECG
INTEGER_M :: NFPISCAG
INTEGER_M :: NAFPOS

!     ------------------------------------------------------------------
END MODULE YOMFPDIM
