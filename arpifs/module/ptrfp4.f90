      MODULE PTRFP4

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

      INTEGER,ALLOCATABLE:: NC3FP(:) 
      INTEGER,ALLOCATABLE:: NI3FP(:,:,:) 
      REAL,ALLOCATABLE:: X3FP(:,:) 

      INTEGER,ALLOCATABLE:: NBITFPP(:) 
      INTEGER,ALLOCATABLE:: NFLDFPP(:) 
      INTEGER,ALLOCATABLE:: NDOMFPP(:) 
      INTEGER,ALLOCATABLE:: NINDFPP(:,:) 

      INTEGER,ALLOCATABLE:: NFLDFPD(:) 
      INTEGER,ALLOCATABLE:: NBITFPD(:) 
      INTEGER,ALLOCATABLE:: NDOMFPD(:) 
      INTEGER,ALLOCATABLE:: NINDFPD(:,:) 
      REAL,ALLOCATABLE:: RLEVFPD(:) 

      INTEGER,ALLOCATABLE:: NFLDAFP(:) 
      INTEGER,ALLOCATABLE:: NFLDDFP(:) 
      INTEGER,ALLOCATABLE:: NFLDFPX(:) 
      REAL,ALLOCATABLE:: RLEVAFP(:) 
      REAL,ALLOCATABLE:: RLEVDFP(:) 
      REAL,ALLOCATABLE:: RLEVFPX(:) 
      INTEGER,ALLOCATABLE:: NCSPAFP(:)
      INTEGER,ALLOCATABLE:: NCSPDFP(:)
      INTEGER,ALLOCATABLE:: NBITFPX(:) 


!      containing pointers


!     ------------------------------------------------------------------
      END MODULE PTRFP4
