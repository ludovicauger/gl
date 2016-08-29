SUBROUTINE IO_SERV_DIST_FLDDESC (YDIOS, YDHDR, KNIO, KIO_FLDSC_MIN, KIO_FLDSC_MAX)

!**** *IO_SERV_DIST_FLDDESC*  - 

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE* 
!      Original : 01-10-2014


USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK

USE YOMIO_SERV, ONLY : IO_SERV
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRG

IMPLICIT NONE

TYPE (IO_SERV),          INTENT (INOUT)           :: YDIOS           ! IO server
TYPE (IO_SERV_HDRG),     INTENT (INOUT)           :: YDHDR 
INTEGER (KIND=JPIM),     INTENT (IN)              :: KNIO
INTEGER (KIND=JPIM),     INTENT (OUT)             :: KIO_FLDSC_MIN
INTEGER (KIND=JPIM),     INTENT (OUT)             :: KIO_FLDSC_MAX

#include "io_serv_make_chunks.intfb.h"

INTEGER (KIND=JPIM), POINTER     :: IPE_FLDSC  (:) ! Processing element index
INTEGER (KIND=JPIM), POINTER     :: IIO_FLDSC  (:) ! Number of IO server ranks
INTEGER (KIND=JPIM), POINTER     :: IIO_FLDSB  (:) 
INTEGER (KIND=JPIM)              :: IIO_FLDSC_MIN  ! Min IO rank to send field descriptors
INTEGER (KIND=JPIM)              :: IIO_FLDSC_MAX  ! Max IO rank to send field descriptors
INTEGER (KIND=JPIM)              :: IIPE        
INTEGER (KIND=JPIM)              :: INIO           ! Number of IO ranks involved

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_DIST_FLDDESC',0,ZHOOK_HANDLE)

INIO = KNIO

! Plan distribution of field descriptors by model procs on IO server tasks :
! a single model task should send the field descriptors on IO #1,
! another single model task should send the field descriptors on IO #2,
! etc ...

CALL IO_SERV_MAKE_CHUNKS (KNVG_B=YDHDR%YH2%NPETOT, KNVG_A=YDIOS%NPROC_IO, &
                        & KVAL_B=IPE_FLDSC, KNVL_B=IIO_FLDSC)

ALLOCATE (IIO_FLDSB (SIZE (IPE_FLDSC)))

IIO_FLDSB (1) = 1
DO IIPE = 2, SIZE (IPE_FLDSC)
  IIO_FLDSB (IIPE) = IIO_FLDSC (IIPE-1) + IIO_FLDSB (IIPE-1)
ENDDO
DO IIPE = 2, SIZE (IPE_FLDSC)
  IIO_FLDSC (IIPE) = IIO_FLDSC (IIPE-1) + IIO_FLDSC (IIPE)
ENDDO

! IIO_FLDSB contains now the lower bound
! IIO_FLDSC contains now the upper bound

IIO_FLDSC_MIN = INIO+1
IIO_FLDSC_MAX = 0

! Search min & max IO ranks to send headers to for current PE

DO IIPE = 1, SIZE (IPE_FLDSC)
  IF (YDHDR%YH2%NPELOC == IPE_FLDSC (IIPE)) THEN
    IIO_FLDSC_MIN = MIN (IIO_FLDSC_MIN, IIO_FLDSB (IIPE))
    IIO_FLDSC_MAX = MAX (IIO_FLDSC_MAX, IIO_FLDSC (IIPE))
  ENDIF
ENDDO

DEALLOCATE (IPE_FLDSC, IIO_FLDSC, IIO_FLDSB)
NULLIFY (IPE_FLDSC, IIO_FLDSC, IIO_FLDSB)

KIO_FLDSC_MIN = IIO_FLDSC_MIN
KIO_FLDSC_MAX = IIO_FLDSC_MAX

IF (LHOOK) CALL DR_HOOK ('IO_SERV_DIST_FLDDESC',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_DIST_FLDDESC


