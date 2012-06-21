      MODULE YOMFP4L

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


      INTEGER,ALLOCATABLE:: NFLDFPL(:) 
      INTEGER,ALLOCATABLE:: NBITFPL(:) 
      INTEGER,ALLOCATABLE:: NDOMFPL(:) 
      INTEGER,ALLOCATABLE:: NINDFPL(:,:) 
      REAL,ALLOCATABLE:: RLEVFPL(:) 

      INTEGER,ALLOCATABLE:: NFLDAFPL(:) 
      INTEGER,ALLOCATABLE:: NFLDDFPL(:) 
      INTEGER,ALLOCATABLE:: NFLDFPXL(:) 
      REAL,ALLOCATABLE:: RLEVAFPL(:) 
      REAL,ALLOCATABLE:: RLEVDFPL(:) 
      REAL,ALLOCATABLE:: RLEVFPXL(:) 
      INTEGER,ALLOCATABLE:: NBITFPXL(:) 
      INTEGER,ALLOCATABLE:: NCSPAFPL(:)
      INTEGER,ALLOCATABLE:: NCSPDFPL(:)

      INTEGER NDYNFPL 
      INTEGER NAUXFPL 
      INTEGER NAUX3FPL 
      INTEGER NGT0FPL 
      INTEGER NGT03FPL 
      INTEGER NSPAFPL 
      INTEGER NSPDFPL 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMFP4L
