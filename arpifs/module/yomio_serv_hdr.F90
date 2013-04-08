MODULE YOMIO_SERV_HDR

!**** *YOMIO_SERV_HDR*  - Defines field header for io_serv messages

!     Author. 
!     ------- 
!      Philippe Marguinaud  *METEO-FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Refactor using IOFLDDESC_MOD

USE PARKIND1, ONLY : JPIM, JPRB
USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_HDR_TYPE_NON = 0, &
                               & NIO_SERV_HDR_TYPE_FLD = 1, &
                               & NIO_SERV_HDR_TYPE_STO = 2

INTEGER(KIND=JPIM), PARAMETER :: NIO_SERV_HDR_IDOM_FPA = 99, & ! All Fullpos domains (full)
                               & NIO_SERV_HDR_IDOM_MDL = 0     ! Model domain (full)

!                                                      12345678
CHARACTER(LEN=8),   PARAMETER :: CIO_SERV_HDR_MAGIC = "IO_SERV_"

TYPE IO_SERV_HDR1
  SEQUENCE
  CHARACTER(LEN=8)   :: CMAGIC = CIO_SERV_HDR_MAGIC !  Magic string
! Field specific
! General
  INTEGER(KIND=JPIM) :: NTYPE = -1_JPIM             !  NIO_SERV_HDR_TYPE_FLD (field) 
                                                    !  NIO_SERV_HDR_TYPE_STO (stop)
  INTEGER(KIND=JPIM) :: ISTEP                       !  Model step
  INTEGER(KIND=JPIM) :: IDATEF (11)                 !  Date
  INTEGER(KIND=JPIM) :: IDOM    = 0                 !  Domain, 0=model, 99=Fullpos domains
  INTEGER(KIND=JPIM) :: IPART   = 0                 !  Field part
  INTEGER(KIND=JPIM) :: IHH     = 0                 !  Hour   (for output file)
  INTEGER(KIND=JPIM) :: IMM     = 0                 !  Minute (for output file)
  INTEGER(KIND=JPIM) :: ISPARE  = 0
END TYPE IO_SERV_HDR1

TYPE IO_SERV_HDR2
  SEQUENCE
  CHARACTER(LEN=8)   :: CMAGIC    = CIO_SERV_HDR_MAGIC !  Magic string
  INTEGER(KIND=JPIM) :: NFLDS     = -1_JPIM            !  Number of fields to be send
  INTEGER(KIND=JPIM) :: NSIZEG    =  0_JPIM            !  Global field size
  INTEGER(KIND=JPIM) :: NSIZEL    =  0_JPIM            !  Local field size
  INTEGER(KIND=JPIM) :: MYSETW    =  0_JPIM            !  YOMMP
  INTEGER(KIND=JPIM) :: MYSETV    =  0_JPIM            !  YOMMP
  INTEGER(KIND=JPIM) :: MYPROC    =  0_JPIM            !  YOMMP
  INTEGER(KIND=JPIM) :: MYSETA    =  0_JPIM            !  YOMMP
  INTEGER(KIND=JPIM) :: MYSETB    =  0_JPIM            !  YOMMP
  INTEGER(KIND=JPIM) :: IHASFLDSC =  0_JPIM            !  Field headers present
  INTEGER(KIND=JPIM) :: ISSPEC    =  0_JPIM            !  Spectral field
  INTEGER(KIND=JPIM) :: ITAG      =  0_JPIM            !  Tag
  INTEGER(KIND=JPIM) :: NPETOT    =  0_JPIM            !  Number of processing elements involved
                                                       !  to create this field
  INTEGER(KIND=JPIM) :: NPELOC    =  0_JPIM            !  Rank of processing element
  INTEGER(KIND=JPIM) :: ISPARE    =  0_JPIM
END TYPE IO_SERV_HDR2

! Derived type size must be a multiple of 8 bytes, so that
! it can be TRANSFERed into double precision arrays
TYPE IO_SERV_HDRF
  SEQUENCE
  TYPE (IO_SERV_HDR1) :: YH1
  TYPE (IOFLDDESC)    :: YFLDSC
END TYPE IO_SERV_HDRF

TYPE IO_SERV_HDRG
  SEQUENCE
  TYPE (IO_SERV_HDR1) :: YH1
  TYPE (IO_SERV_HDR2) :: YH2
  INTEGER(KIND=JPIM)  :: IPAD      =  0_JPIM        !  Skip words after header
  INTEGER(KIND=JPIM)  :: ISPARE    =  0_JPIM
END TYPE IO_SERV_HDRG

INTEGER(KIND=JPIM) :: NIO_SERV_HDRF_SIZE = 0, &
                    & NIO_SERV_HDRG_SIZE = 0, &
                    & NIO_SERV_HDR1_SIZE = 0, &
                    & NIO_SERV_HDR2_SIZE = 0

SAVE

END MODULE YOMIO_SERV_HDR


