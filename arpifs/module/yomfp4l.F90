MODULE YOMFP4L


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    "lagged" variables needed to write out post-processed fields


! === HORIZONTALLY POST-PROCESSED DYNAMIC ARRAY ===

!     NDYNFPL: number of fields in GDFPBUF
!     NFLDFPL: field pointer
!     RLEVFPL: level value
!     NBITFPL: number of bit when writing output file
!     NDOMFPL: number of subdomains for each field
!     NINDFPL: indexes of subdomains for each field
!     NAUXFPL: number of fields in GAUXBUF (fields to remain unfited)
!     NAUX3FPL: number of 3D fields in GAUXBUF (fields to remain unfited)
!     NGT0FPL: number of fields in GT0BUF during an horizontal pp. time step
!     NGT03FPL: number of 3D fields in GT0BUF during an horizontal pp. time step

! === SPECTRAL ARRAYS ===

!     NSPAFPL : number of fields in SPAFP
!     NSPDFPL : number of fields in SPDFP
!     NFLDAFPL : field pointers in SPAFP
!     NFLDDFPL : field pointers in SPDFP
!     RLEVAFPL : level values in SPAFP
!     RLEVDFPL : level values in SPDFP
!     NCSPAFPL : number of bit when writing out SPAFP
!     NCSPDFPL : number of bit when writing out SPDFP

! === GRID POINT ARRAY ===

!     NFLDFPXL : field pointers in GAUXBUF
!     RLEVFPXL : level values in GAUXBUF
!     NBITFPXL : number of bit when writing out GAUXBUF

!     INTEGER NFLDFPL(NFPDYNB), NBITFPL(NFPDYNB), NDOMFPL(NFPDYNB)
!     INTEGER NINDFPL(NFPDOM,NFPDYNB)
!     REAL    RLEVFPL(NFPDYNB)

!     INTEGER NFLDAFPL(NFPSPA), NFLDDFPL(NFPSPD), NFLDFPXL(NFPAUXB)
!     REAL    RLEVAFPL(NFPSPA), RLEVDFPL(NFPSPD), RLEVFPXL(NFPAUXB)
!     INTEGER NBITFPXL(NFPAUXB)


INTEGER_M,ALLOCATABLE:: NFLDFPL(:)
INTEGER_M,ALLOCATABLE:: NBITFPL(:)
INTEGER_M,ALLOCATABLE:: NDOMFPL(:)
INTEGER_M,ALLOCATABLE:: NINDFPL(:,:)
REAL_B,ALLOCATABLE:: RLEVFPL(:)

INTEGER_M,ALLOCATABLE:: NFLDAFPL(:)
INTEGER_M,ALLOCATABLE:: NFLDDFPL(:)
INTEGER_M,ALLOCATABLE:: NFLDFPXL(:)
REAL_B,ALLOCATABLE:: RLEVAFPL(:)
REAL_B,ALLOCATABLE:: RLEVDFPL(:)
REAL_B,ALLOCATABLE:: RLEVFPXL(:)
INTEGER_M,ALLOCATABLE:: NBITFPXL(:)
INTEGER_M,ALLOCATABLE:: NCSPAFPL(:)
INTEGER_M,ALLOCATABLE:: NCSPDFPL(:)

INTEGER_M :: NDYNFPL
INTEGER_M :: NAUXFPL
INTEGER_M :: NAUX3FPL
INTEGER_M :: NGT0FPL
INTEGER_M :: NGT03FPL
INTEGER_M :: NSPAFPL
INTEGER_M :: NSPDFPL

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMFP4L
