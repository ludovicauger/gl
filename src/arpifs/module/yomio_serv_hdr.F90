MODULE YOMIO_SERV_HDR

!**** *YOMIO_SERV_HDR*  - Defines field header for io_serv messages

!     Author. 
!     ------- 
!      Philippe Marguinaud  *METEO-FRANCE*
!      Original : 01-01-2011

USE PARKIND1, ONLY : JPIM, JPIB

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_HDR_TYPE_NON = 0, &
                               & NIO_SERV_HDR_TYPE_FLD = 1, &
                               & NIO_SERV_HDR_TYPE_STO = 2

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_HDR_IDOM_FPA = 99, & ! All Fullpos domains
                               & NIO_SERV_HDR_IDOM_MDL = 0     ! Model domain

!                                                      12345678
CHARACTER(LEN=8),   PARAMETER :: CIO_SERV_HDR_MAGIC = "IO_SERV_"



! Derived type size must be a multiple of 8 bytes, so that
! it can be TRANSFERed into double precision arrays
TYPE IO_SERV_HDR
  SEQUENCE
  CHARACTER(LEN=8)   :: CMAGIC = CIO_SERV_HDR_MAGIC !   8 ! Magic string
  INTEGER(KIND=JPIM) :: NTYPE = -1_JPIM             !  12 ! NIO_SERV_HDR_TYPE_FLD (field) 
                                                    !    or NIO_SERV_HDR_TYPE_STO (stop)
  INTEGER(KIND=JPIM) :: NFLDS = -1_JPIM             !  16 ! Number of fields to be send
  INTEGER(KIND=JPIM) :: NHDSZ = -1_JPIM             !  20 ! Header size
  INTEGER(KIND=JPIM) :: NFLSZ = -1_JPIM             !  24 ! Field size
  CHARACTER(LEN=4)   :: CPREF = "XXXX"              !  28 ! Field prefix
  CHARACTER(LEN=16)  :: CSUFF = "XXXXXXXXXXXXXXXX"  !  44 ! Field suffix
  INTEGER(KIND=JPIM) :: NLEVL = -1_JPIM             !  48 ! Field level
! field specific
  LOGICAL            :: LSPEC = .FALSE.             !  52 ! Spectral field
  LOGICAL            :: LGEOP = .FALSE.             !  56 ! Geopotential
  INTEGER(KIND=JPIM) :: NSIZPK = -1_JPIM            !  60 ! Packed field size
  INTEGER(KIND=JPIM) :: NNBPDG = -1_JPIM            !  64 ! Bits used for packing
  LOGICAL            :: LNBPDG = .FALSE.            !  68 ! Pack?
  INTEGER(KIND=JPIM) :: NGRIBL = -1                 !  72 ! Grib level

  INTEGER(KIND=JPIM) :: ISTEP                       !  76 ! Model step
  INTEGER(KIND=JPIM) :: IDATEF (11)                 ! 120 ! Date
  INTEGER(KIND=JPIM) :: IDOM    = 0                 ! 124 ! Domain, 0=model, 1=Fullpos first domain, etc...
  INTEGER(KIND=JPIB) :: IFPMASK = 0                 ! 132 ! Fullpos mask
  INTEGER(KIND=JPIM) :: IHH     = 0                 ! 136 ! Hour   (for output file)
  INTEGER(KIND=JPIM) :: IMM     = 0                 ! 140 ! Minute (for output file)
  INTEGER(KIND=JPIM) :: ISPARE
END TYPE IO_SERV_HDR

INTEGER(KIND=JPIM) :: NIO_SERV_HDR_SIZE = 0

SAVE

END MODULE YOMIO_SERV_HDR


