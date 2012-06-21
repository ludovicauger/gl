MODULE PTRFP4


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Pointers for Full-POS on one-level-type dynamic fields

!     NC3FP : field pointers
!     X3FP  : level values per field
!     NI3FP : subdomain index for each level of each field


! === HORIZONTALLY POST-PROCESSED DYNAMIC ARRAY ===

!     NFLDFPD: field pointer
!     RLEVFPD: level value
!     NBITFPD: number of bit when writing output file
!     NDOMFPD: number of subdomains for each field
!     NINDFPD: indexes of subdomains for each field

! === PHYSICS AND FLUXES ===

!     NFLDFPP : field pointer
!     NBITFPP : number of bit when writing output file
!     NDOMFPP : number of subdomains for each field
!     NINDFPP : indexes of subdomains for each field

! === SPECTRAL ARRAYS ===

!     NFLDAFP : field pointers in SPAFP
!     NFLDDFP : field pointers in SPDFP
!     RLEVAFP : level values in SPAFP
!     RLEVDFP : level values in SPDFP
!     NCSPAFP : number of bit when writing out SPAFP
!     NCSPDFP : number of bit when writing out SPDFP

! === GRID POINT ARRAY ===

!     NFLDFPX : field pointers in GAUXBUF
!     RLEVFPX : level values in GAUXBUF
!     NBITFPX : number of bit when writing out GAUXBUF

!     INTEGER NC3FP(NFP3DF)
!     INTEGER NI3FP(NFPDOM,NFPXLEV,NFP3DF)
!     REAL X3FP(NFPXLEV,NFP3DF)

!     INTEGER NBITFPP(NFPPHYB)
!     INTEGER NFLDFPP(NFPPHYB)
!     INTEGER NDOMFPP(NFPPHYB),
!     INTEGER NINDFPP(NFPDOM,NFPPHYB)

!     INTEGER NFLDFPD(NFPDYNB)
!     INTEGER NBITFPD(NFPDYNB)
!     INTEGER NDOMFPD(NFPDYNB)
!     INTEGER NINDFPD(NFPDOM,NFPDYNB)
!     REAL RLEVFPD(NFPDYNB)

!     INTEGER NFLDAFP(NFPSPA)
!     INTEGER NFLDDFP(NFPSPD)
!     INTEGER NFLDFPX(NFPAUXB)
!     REAL    RLEVAFP(NFPSPA)
!     REAL    RLEVDFP(NFPSPD)
!     REAL    RLEVFPX(NFPAUXB)
!     INTEGER NBITFPX(NFPAUXB)

INTEGER_M,ALLOCATABLE:: NC3FP(:)
INTEGER_M,ALLOCATABLE:: NI3FP(:,:,:)
REAL_B,ALLOCATABLE:: X3FP(:,:)

INTEGER_M,ALLOCATABLE:: NBITFPP(:)
INTEGER_M,ALLOCATABLE:: NFLDFPP(:)
INTEGER_M,ALLOCATABLE:: NDOMFPP(:)
INTEGER_M,ALLOCATABLE:: NINDFPP(:,:)

INTEGER_M,ALLOCATABLE:: NFLDFPD(:)
INTEGER_M,ALLOCATABLE:: NBITFPD(:)
INTEGER_M,ALLOCATABLE:: NDOMFPD(:)
INTEGER_M,ALLOCATABLE:: NINDFPD(:,:)
REAL_B,ALLOCATABLE:: RLEVFPD(:)

INTEGER_M,ALLOCATABLE:: NFLDAFP(:)
INTEGER_M,ALLOCATABLE:: NFLDDFP(:)
INTEGER_M,ALLOCATABLE:: NFLDFPX(:)
REAL_B,ALLOCATABLE:: RLEVAFP(:)
REAL_B,ALLOCATABLE:: RLEVDFP(:)
REAL_B,ALLOCATABLE:: RLEVFPX(:)
INTEGER_M,ALLOCATABLE:: NCSPAFP(:)
INTEGER_M,ALLOCATABLE:: NCSPDFP(:)
INTEGER_M,ALLOCATABLE:: NBITFPX(:)


!      containing pointers


!     ------------------------------------------------------------------
END MODULE PTRFP4
