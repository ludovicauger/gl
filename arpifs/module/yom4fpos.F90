MODULE YOM4FPOS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS working arrays - level 4

! === DYNAMIC POST-PROCESSING ===

!     DIMENSIONING :

!     NTFPP  : total number of fields in P levels
!     NTFPH  : total number of fields in H levels
!     NTFPTH : total number of fields in THETA levels
!     NTFPPV : total number of fields in PV levels
!     NTFPS  : total number of fields in eta levels

!     NOFPP  : total number of P levels for each field
!     NOFPH  : total number of H levels for each field
!     NOFPTH : total number of THETA levels for each field
!     NOFPPV : total number of PV levels for each field
!     NOFPS  : total number of eta levels for each field

!     NAFPP  : total number of subdomains for each P level of each field
!     NAFPH  : total number of subdomains for each H level of each field
!     NAFPT  : total number of subdomains for each THETA level of each field
!     NAFPV  : total number of subdomains for each PV level of each field
!     NAFPS  : total number of subdomains for each eta level of each field

!     NOFP2F : total number of 2D fields
!     NOFP2A : total number of subdomains for each 2D field

!     INDEX ARRAYS :

!     NCPFP : field pointers in P levels
!     NCHFP : field pointers in H levels
!     NCTFP : field pointers in THETA levels
!     NCVFP : field pointers in PV levels
!     NCSFP : field pointers in eta levels

!     NPFP : P     level pointers for each field
!     NHFP : H     level pointers for each field
!     NTFP : THETA level pointers for each field
!     NVFP : PV    level pointers for each field
!     NSFP : eta   level pointers for each field

!     NIPFP : subdomain index for each P level of each field
!     NIHFP : subdomain index for each H level of each field
!     NITFP : subdomain index for each THETA level of each field
!     NIVFP : subdomain index for each PV level of each field
!     NISFP : subdomain index for each eta level of each field

!     NC2FP : 2-D field pointers
!     NI2FP : subdomain index for each 2D field

! === PHYSICAL POST-PROCESSING ===

!     NFPOSPHY: number of fields
!     NCPHYFP : Fields codes
!     NAPHYFP : Number of subdomains for each field
!     NIPHYFP : Subdomains pointers for each field

INTEGER_M,ALLOCATABLE:: NOFPP(:)
INTEGER_M,ALLOCATABLE:: NOFPH(:)
INTEGER_M,ALLOCATABLE:: NOFPS(:)
INTEGER_M,ALLOCATABLE:: NOFPPV(:)
INTEGER_M,ALLOCATABLE:: NOFPTH(:)
INTEGER_M,ALLOCATABLE:: NCPFP(:)
INTEGER_M,ALLOCATABLE:: NCHFP(:)
INTEGER_M,ALLOCATABLE:: NCTFP(:)
INTEGER_M,ALLOCATABLE:: NCVFP(:)
INTEGER_M,ALLOCATABLE:: NCSFP(:)
INTEGER_M,ALLOCATABLE:: NAFPP(:,:)
INTEGER_M,ALLOCATABLE:: NAFPH(:,:)
INTEGER_M,ALLOCATABLE:: NAFPT(:,:)
INTEGER_M,ALLOCATABLE:: NAFPV(:,:)
INTEGER_M,ALLOCATABLE:: NAFPS(:,:)
INTEGER_M,ALLOCATABLE:: NIPFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NIHFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NITFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NIVFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NISFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NPFP(:,:)
INTEGER_M,ALLOCATABLE:: NHFP(:,:)
INTEGER_M,ALLOCATABLE:: NTFP(:,:)
INTEGER_M,ALLOCATABLE:: NVFP(:,:)
INTEGER_M,ALLOCATABLE:: NSFP(:,:)

INTEGER_M,ALLOCATABLE:: NOFP2A(:)
INTEGER_M,ALLOCATABLE:: NC2FP(:)
INTEGER_M,ALLOCATABLE:: NI2FP(:,:)

INTEGER_M :: NOFP2F
INTEGER_M :: NTFPP
INTEGER_M :: NTFPH
INTEGER_M :: NTFPTH
INTEGER_M :: NTFPPV
INTEGER_M :: NTFPS

INTEGER_M,ALLOCATABLE:: NCPHYFP(:)
INTEGER_M,ALLOCATABLE:: NAPHYFP(:)
INTEGER_M,ALLOCATABLE:: NIPHYFP(:,:)

INTEGER_M :: NFPOSPHY

!     ------------------------------------------------------------------
END MODULE YOM4FPOS
