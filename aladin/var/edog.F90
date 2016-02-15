SUBROUTINE EDOG(YDGEOMETRY,PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,&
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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN) :: PLON0 
REAL(KIND=JPRB)   ,INTENT(IN) :: PLAT0 
REAL(KIND=JPRB)   ,INTENT(IN) :: PLON1 
REAL(KIND=JPRB)   ,INTENT(IN) :: PLAT1 
REAL(KIND=JPRB)   ,INTENT(IN) :: PLON2 
REAL(KIND=JPRB)   ,INTENT(IN) :: PLAT2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVG 
LOGICAL, OPTIONAL, INTENT(IN)    :: LDABORT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLON0 
REAL(KIND=JPRB) :: ZLAT0 
REAL(KIND=JPRB) :: ZLON1 
REAL(KIND=JPRB) :: ZLAT1 
REAL(KIND=JPRB) :: ZLON2 
REAL(KIND=JPRB) :: ZLAT2 
LOGICAL :: LLOK
LOGICAL :: LLABORT

REAL(KIND=JPRB) :: ZEPS, ZRAD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EDOG',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, &
 & NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & ELON0=>YDGEOMETRY%YREGEO%ELON0, ELAT0=>YDGEOMETRY%YREGEO%ELAT0, ELON1=>YDGEOMETRY%YREGEO%ELON1, &
 & ELON2=>YDGEOMETRY%YREGEO%ELON2, ELAT1=>YDGEOMETRY%YREGEO%ELAT1, ELAT2=>YDGEOMETRY%YREGEO%ELAT2)
!     ------------------------------------------------------------------

LLOK=.TRUE.

IF (PRESENT(LDABORT))THEN
LLABORT=LDABORT
ELSE
LLABORT=.TRUE.
ENDIF

ZEPS=0.001_JPRB

!  convert degrees to radians


ZRAD=180._JPRB/(ATAN(1.0_JPRB)*4._JPRB)

ZLON0=PLON0/ZRAD
ZLON1=PLON1/ZRAD
ZLON2=PLON2/ZRAD
ZLAT0=PLAT0/ZRAD
ZLAT1=PLAT1/ZRAD
ZLAT2=PLAT2/ZRAD

LLOK=( (ABS(ELON0-ZLON0) < ZEPS).AND.&
 & (ABS(ELON1-ZLON1) < ZEPS).AND.&
 & (ABS(ELON2-ZLON2) < ZEPS).AND.&
 & (ABS(ELAT0-ZLAT0) < ZEPS).AND.&
 & (ABS(ELAT1-ZLAT1) < ZEPS).AND.&
 & (ABS(ELAT2-ZLAT2) < ZEPS) )  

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
  WRITE (NULOUT,'(6HLAT1: ,T10,F13.8,T30,F13.8)') ELAT1,ZLAT1
  WRITE (NULOUT,'(6HLAT2: ,T10,F13.8,T30,F13.8)') ELAT2,ZLAT2
  WRITE (NULOUT,'(6HLON1: ,T10,F13.8,T30,F13.8)') ELON1,ZLON1
  WRITE (NULOUT,'(6HLON2: ,T10,F13.8,T30,F13.8)') ELON2,ZLON2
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

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EDOG',1,ZHOOK_HANDLE)
END SUBROUTINE EDOG
