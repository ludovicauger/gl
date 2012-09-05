SUBROUTINE SUVV1

!**** *SUVV1*  - Routine to initialize the vertical coordinate

!     Purpose.
!     --------
!           Read namelist NAMVV1 and control it.

!**   Interface.
!     ----------

!     *CALL* SUVV1

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib  *Meteo-France*
!      Original : 26-Jul-2012 from SUVERT

!     Modifications.
!     --------------
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM   , ONLY : JPMXLE
USE YOMARG   , ONLY : NARGS    ,UVALH    ,UVBH
USE YOMDIM   , ONLY : NFLEVG   ,NIOLEVG
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMCT0   , ONLY : LFPART2  ,LECMWF
USE YOMGEM   , ONLY : YRVAB
USE YOMVV1   , ONLY : VVP00    ,DVALH    ,DVBH
USE YOMDYNCORE, ONLY: LDYNCORE, LVERTINI

!-------------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZVALH(0:NIOLEVG), ZVBH(0:NIOLEVG)
INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(ZVALH)

INTEGER(KIND=JPIM) :: I, JLEV

REAL(KIND=JPRB) :: ZABOT, ZATOP, ZBBOT, ZBTOP, ZEPS
LOGICAL :: LLFORCE_READ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

NAMELIST /NAMVV0/ LLFORCE_READ
#include "namvv1.h"

#include "abor1.intfb.h"
#include "sudefo_vv1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVV1',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*         1. READ NAMELISTS.
!          ------------------

!      1.1 Set default values and read namelist

LLFORCE_READ=.FALSE.
ZVALH=0._JPRB
ZVBH=0._JPRB
IF(NIOLEVG > JPMXLE) THEN
  WRITE(NULOUT,*) '*** SUVV1: NIOLEVG BIGGER THAN EXPECTED LIMIT'
  WRITE(NULOUT,*) JPMXLE,' LEVELS. IF YOUR NIOLEVG IS O.K., INCREASE'
  WRITE(NULOUT,*) 'PARAMETER JPMXLE IN PARDIM'
  CALL ABOR1('SUVV1')
ENDIF
CALL SUDEFO_VV1(LECMWF,NIOLEVG,ZVALH,ZVBH,VVP00)
DO JLEV=0,NIOLEVG
  DVALH(JLEV)=ZVALH(JLEV)
  DVBH(JLEV)=ZVBH(JLEV)
ENDDO
YRVAB%VP00 = VVP00
YRVAB%TOPPRES=0.1_JPRB
CALL POSNAM(NULNAM,'NAMVV0')
READ(NULNAM,NAMVV0)
WRITE(NULOUT,*) 'LLFORCE_READ = ',LLFORCE_READ
IF(LLFORCE_READ) THEN
  CALL POSNAM(NULNAM,'NAMVV1')
  READ(NULNAM,NAMVV1)
ELSEIF ((NARGS /= 0.OR.LFPART2).AND..NOT.(LDYNCORE.AND.LVERTINI)) THEN
  DO JLEV=0,NIOLEVG
    DVALH(JLEV)=UVALH(JLEV)
    DVBH(JLEV)=UVBH(JLEV)
  ENDDO
ELSE
  IF (NIOLEVG > 1) THEN
    CALL POSNAM(NULNAM,'NAMVV1')
    READ(NULNAM,NAMVV1)
  ENDIF
ENDIF

!        1.2 Controls 

ZEPS=EPSILON(1.0_JPRB)*100._JPRB
IF(NIOLEVG > 1) THEN
  IF ((NARGS /= 0.OR.LFPART2) .AND. .NOT. LLFORCE_READ) THEN
    I=0
    DO JLEV=0,NIOLEVG
      IF (ABS(REAL(DVALH(JLEV),JPKS)-UVALH(JLEV)) > ZEPS) THEN
        I=1
        DVALH(JLEV)=UVALH(JLEV)
      ENDIF
    ENDDO
    IF(I == 1)WRITE(NULERR,*) 'DVALH OVERWRITTEN BY COMAND LINE'
    I=0
    DO JLEV=0,NIOLEVG
      IF (ABS(REAL(DVBH(JLEV),JPKS)-UVBH(JLEV)) > ZEPS) THEN
        I=1
        DVBH(JLEV)=UVBH(JLEV)
      ENDIF
    ENDDO
    IF(I == 1)WRITE(NULERR,*) ' DVBH OVERWRITTEN BY COMAND LINE'
  ENDIF

  ZATOP=REAL(DVALH(0),JPKS)
  ZABOT=REAL(DVALH(NIOLEVG),JPKS)
  ZBTOP=REAL(DVBH(0),JPKS)
  ZBBOT=REAL(DVBH(NIOLEVG),JPKS)
  IF ((ABS(ZABOT) > ZEPS).OR.&
     & (ABS(ZBTOP) > ZEPS).OR.(ABS(ZBBOT-1.0_JPRB) > ZEPS)) THEN  
    WRITE(NULOUT,*) '*** SUVV1: LIMIT VALUES FOR VERTICAL'
    WRITE(NULOUT,*) 'FUNCTIONS A OR B ARE WRONG. PLEASE CHECK'
    WRITE(NULOUT,*) 'THEM. MAYBE THEN NUMBER OF LEVELS'
    WRITE(NULOUT,*) 'NIOLEVG DOES NOT MATCH WITH THE VALUES OF'
    WRITE(NULOUT,*) 'THE FUNCTION A AND B IN NAMELIST'
    CALL ABOR1('SUVV1')
  ENDIF

  WRITE(UNIT=NULOUT,FMT='(1X,''VP00 = '',E13.7)') YRVAB%VP00
  ! Here below we consider only the lowest NFLEVG levels :
  !* The division by VP00 is here just for continuity with ECMWF archives
  DO JLEV=0,NFLEVG
    YRVAB%VAH(JLEV)=REAL(DVALH(JLEV+NIOLEVG-NFLEVG),JPKS)
    YRVAB%VALH(JLEV)=REAL(DVALH(JLEV+NIOLEVG-NFLEVG),JPKS)/YRVAB%VP00
    YRVAB%VBH(JLEV)=REAL(DVBH(JLEV+NIOLEVG-NFLEVG),JPKS)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVV1',1,ZHOOK_HANDLE)
END SUBROUTINE SUVV1
