MODULE YOMFP4


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions for Full-POS on one-level-type dynamic fields

! === NUMBER OF FIELDS IN EACH ARRAY/BUFFER FOR DYNAMIC ===

!     NGT1FP : number of fields in GT1 (fields to be fited)
!     NAUXFPB: number of fields in GAUXBUF (fields to remain unfited)
!     NAUX3FP: number of 3D fields in GAUXBUF (fields to remain unfited)
!     NSPAFP : number of useful fields in SPAFP
!     NSPBFP : number of useful fields in SPBFP
!     NSPDFP : number of useful fields in SPDFP
!     NGT0FPB: number of fields in GT0BUF during an horizontal pp. time step
!     NGT03FP: number of 3D fields in GT0BUF during an horizontal pp. time step
!     NDYNFPB: number of fields in GDFPBUF

! === DIMENSIONS FOR DYNAMIC POST-PROCESSING ===

!     NOFP3F : total number of 3D fields
!     NOFP3A(NFPXLEV,NFP3DF) : total number of subdomains for
!                              each level of each field
!     NOFPLEV(NFP3DF): total number of levels for each field

!     NAVECFP: number of vectorial underived vertically pp. fields to be fited
!     NBVECFP: number of vectorial derived vertically pp. fields to be fited
!     NASCAFP: number of scalar underived vertically pp. fields to be fited
!     NBSCAFP: number of scalar derived vertically pp. fields to be fited,

!     NLEIFP : number of fields in the working arrays for the inverse
!          Legendre transforms.
!     NLEDFP : number of fields in the working arrays for the direct
!          Legendre transforms.

! === DIMENSIONS FOR PHYSIC AND FLUXES POST-PROCESSING ===

!     NPHYFPB : number of physical fields
!     NCFUFPB : number of cumulated fluxes
!     NXFUFPB : number of instantaneous fluxes




INTEGER_M,ALLOCATABLE:: NOFPLEV(:)
INTEGER_M,ALLOCATABLE:: NOFP3A(:,:)


INTEGER_M :: NGT1FP
INTEGER_M :: NAUXFPB
INTEGER_M :: NSPAFP
INTEGER_M :: NSPBFP
INTEGER_M :: NSPDFP
INTEGER_M :: NGT0FPB
INTEGER_M :: NDYNFPB
INTEGER_M :: NOFP3F
INTEGER_M :: NAVECFP
INTEGER_M :: NBVECFP
INTEGER_M :: NASCAFP
INTEGER_M :: NBSCAFP
INTEGER_M :: NLEIFP
INTEGER_M :: NLEDFP
INTEGER_M :: NPHYFPB
INTEGER_M :: NCFUFPB
INTEGER_M :: NXFUFPB
INTEGER_M :: NAUX3FP
INTEGER_M :: NGT03FP

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMFP4
