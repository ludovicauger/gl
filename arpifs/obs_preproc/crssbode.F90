SUBROUTINE CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
 & KPOINT  ,&
 & KDATEV2 ,&
 & PCHCEFR ,PCHBAWI ,PANTPO             )  

!**** SUBROUTINE CRSSBODE - BODY ENTRY (SSMI DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SSMI DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KDATEV2 ,
!                      PCHCEFR ,PCHBAWI ,PANTPO            )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = BODY ENTRY POINTER
!            KDATEV2 = DATUM EVENTS (PART 2)
!            PCHCEFR = FREQUENCY
!            PCHBAWI = BANDWIDTH
!            PANTPO  = POLARISATION

!        CRSSBODE IS CALLED BY SUBROUTINE SSMIBE

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.

!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCOCTP , ONLY : NSATEM   ,NSSMI
USE YOMDB
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBTYP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCDTYP 
INTEGER(KIND=JPIM)               :: KOBSQNO ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDSQNO ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOINT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDATEV2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHCEFR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHBAWI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PANTPO 
INTEGER(KIND=JPIM) :: IPOS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (SSMI DEPENDENT PART)
!                       ------------------------------------------

!*          1.1         GET A BODY ENTRY POSITION
 
IF (LHOOK) CALL DR_HOOK('CRSSBODE',0,ZHOOK_HANDLE)
IPOS = KPOINT

!*          1.2         SSMI

IF(KOBTYP == NSATEM .AND. KCDTYP == NSSMI )      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  MOBODY(IPOS,MDBDEV2) = KDATEV2

!*          1.2.2       FREQUENCY

  ROBODY(IPOS,MDBSSCCF) = PCHCEFR

!*          1.2.3       BANDWIDTH

  ROBODY(IPOS,MDBSSCBW)= PCHBAWI

!*          1.2.4       POLARISATION

  ROBODY(IPOS,MDBSSANP)= PANTPO

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NULOUT,'(''0ERROR IN SUBROUTINE CRSSBODE'')')
  WRITE(NULOUT,'('' OBS. OR CODE TYPE NOT SSMI:'',2(I10,1x))') &
   & KOBTYP,KCDTYP  
  CALL ABOR1('SUBROUTINE CRSSBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

IF (LHOOK) CALL DR_HOOK('CRSSBODE',1,ZHOOK_HANDLE)
END SUBROUTINE CRSSBODE
