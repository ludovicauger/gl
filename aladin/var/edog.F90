SUBROUTINE EDOG(PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,&
 & KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KLEVG,LDABORT)  

!**** *EDOG*    -  check the background error covariance
!                  matrix file. 


!     PURPOSE.
!     --------

!        Aborts if there is an inconsistency between
!        model setup and file header. If LDABORT=.false
!        will only send a warning message.
 

!**   INTERFACE.
!     ----------

!        *CALL* *EDOG(...)

!     EXPLICIT ARGUMENTS
!     ------------------

!          PLON0,PLAT0              : reference point of the domain
!          PLON1,PLON2,PLAT1,PLAT2  : corners of domain from file
!          KDGL,KDLON               : dimension of extension zone from file
!          KDGUX,KDLUX              : dimension of C+I zone from file
!          KSMAX,KMSMAX             : truncation numbers from file
!          KLEVG                    : number of levels from file
!          LDABORT                  : if false, does not abort if model ~=file

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!      G. Gregoric GMAP/stage
!      Original: 97-05-24

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      B. Chapnik   : 09-sep-2008 : introduces the LABORT optional argument
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YEMGEO   , ONLY : YREGEO

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON0 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT0 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON2 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVG 
LOGICAL, OPTIONAL, INTENT(IN)    :: LDABORT

!     ------------------------------------------------------------------

LOGICAL :: LLOK
LOGICAL :: LLABORT

REAL(KIND=JPRB) :: ZEPS, ZRAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE( &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NDGLG=>YRDIM%NDGLG, NDLON=>YRDIM%NDLON, NDGUXG=>YRDIM%NDGUXG, &
 & NDLUXG=>YRDIM%NDLUXG, NSMAX=>YRDIM%NSMAX, NMSMAX=>YRDIM%NMSMAX, &
 & ELON0=>YREGEO%ELON0, ELAT0=>YREGEO%ELAT0, ELON1=>YREGEO%ELON1, &
 & ELON2=>YREGEO%ELON2, ELAT1=>YREGEO%ELAT1, ELAT2=>YREGEO%ELAT2)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EDOG',0,ZHOOK_HANDLE)

LLOK=.TRUE.

IF (PRESENT(LDABORT))THEN
LLABORT=LDABORT
ELSE
LLABORT=.TRUE.
ENDIF

ZEPS=0.001_JPRB

!  convert degrees to radians


ZRAD=180._JPRB/(ATAN(1.0_JPRB)*4._JPRB)

PLON0=PLON0/ZRAD
PLON1=PLON1/ZRAD
PLON2=PLON2/ZRAD
PLAT0=PLAT0/ZRAD
PLAT1=PLAT1/ZRAD
PLAT2=PLAT2/ZRAD

LLOK=( (ABS(ELON0-PLON0) < ZEPS).AND.&
 & (ABS(ELON1-PLON1) < ZEPS).AND.&
 & (ABS(ELON2-PLON2) < ZEPS).AND.&
 & (ABS(ELAT0-PLAT0) < ZEPS).AND.&
 & (ABS(ELAT1-PLAT1) < ZEPS).AND.&
 & (ABS(ELAT2-PLAT2) < ZEPS) )  

IF (LLOK) THEN
  LLOK=( (KSMAX == NSMAX).AND.(KMSMAX == NMSMAX).AND.&
   & (KLEVG == NFLEVG).AND.(KDGL == NDGLG).AND.&
   & (KDLON == NDLON).AND.(KDGUX == NDGUXG).AND.&
   & (KDLUX == NDLUXG) )  
ENDIF

!!      ZEPSA=0.1
!!      ZEPSB=0.0001
!!      DO JL=1,NFLEVG
!!         IF ( (ABS(DVALH(JL)-DLLVALH(JL)).GT.ZEPSA).OR.
!!     &        (ABS(DVBH(JL)-DLLVBH(JL)).GT.ZEPSB) ) LLOK=.FALSE.
!!      ENDDO

IF (LLOK) THEN
  WRITE (NULOUT,*) 'EDOG -- FILE CHECKED'
ELSE
  WRITE (NULOUT,*) '**** EDOG -- ERROR ****'
  WRITE (NULOUT,*)'INCONSISTENCY BETWEEN MODEL AND FILE '
  WRITE (NULOUT,*) '--------------------------------------'
  WRITE (NULOUT,'(10X,5HMODEL,T30,5HFILE )')
  WRITE (NULOUT,'(6HLAT1: ,T10,F13.8,T30,F13.8)') ELAT1,PLAT1
  WRITE (NULOUT,'(6HLAT2: ,T10,F13.8,T30,F13.8)') ELAT2,PLAT2
  WRITE (NULOUT,'(6HLON1: ,T10,F13.8,T30,F13.8)') ELON1,PLON1
  WRITE (NULOUT,'(6HLON2: ,T10,F13.8,T30,F13.8)') ELON2,PLON2
  WRITE (NULOUT,'(7HNSMAX: ,T10,I4,T30,I4)') NSMAX,KSMAX
  WRITE (NULOUT,'(8HNMSMAX: ,T10,I4,T30,I4)') NMSMAX,KMSMAX
  WRITE (NULOUT,'(6HNDGLG: ,T10,I4,T30,I4)') NDGLG,KDGL
  WRITE (NULOUT,'(7HNDLON: ,T10,I4,T30,I4)') NDLON,KDLON
  WRITE (NULOUT,'(7HNDGUXG: ,T10,I4,T30,I4)') NDGUXG,KDGUX
  WRITE (NULOUT,'(7HNDLUXG: ,T10,I4,T30,I4)') NDLUXG,KDLUX
  WRITE (NULOUT,'(8HNFLEVG: ,T10,I4,T30,I4)') NFLEVG,KLEVG
!!        DO JL=1,NFLEVG
!!         WRITE (NULOUT,'(5HVALH(,I2,2H)=,T10,F14.6,T30,F14.6)')
!!     &          JL,DVALH(JL),DLLVALH(JL)
!!        ENDDO
!!        DO JL=1,NFLEVG
!!         WRITE (NULOUT,'(4HVBH(,I2,2H)=,T10,F13.10,T30,F13.10)')
!!     &          JL,DVBH(JL),DLLVBH(JL)
!!        ENDDO
ENDIF
IF (.NOT. LLOK .AND. LLABORT) CALL ABOR1 ('ABORT CALLED BY EDOG')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EDOG',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE EDOG
