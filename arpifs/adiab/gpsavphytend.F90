SUBROUTINE GPSAVPHYTEND(LFIRST,KST,KEND,PTSPHY,PEXTRA,KLEVX,KFLDX &
 &,PSLB2U1,PSLB2V1,PSLB2T1,PSLB2Q1,PSLB2L1,PSLB2I1,PSLB2A1 &
 &,PSLB2O31,PVDIFU,PVDIFV,PVDIFT,PVDIFQ,PLITOT)

#include "tsmbkind.h"

USE YOEVDF   , ONLY : RVDIFTS
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPL     ,LGPI     ,&
            &LGPA     ,LGPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMSLPHY , ONLY : RSLWX

#ifdef DOC
!**** *GPSAVPHYTEND - save physic. tendencies in extra fields buffer

!     Purpose. save physic. tendencies in extra fields buffer
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *SAVTEND(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Nils Wedi  *ECMWF*

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFLDX
INTEGER_M :: KLEVX
INTEGER_M :: KST

!     DUMMY LOGICAL SCALARS
LOGICAL LFIRST

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY


REAL_B :: PSLB2U1(NPROMA,KLEVX)
REAL_B :: PSLB2V1(NPROMA,KLEVX)
REAL_B :: PSLB2T1(NPROMA,KLEVX)
REAL_B :: PSLB2Q1(NPROMA,KLEVX)
REAL_B :: PSLB2L1(NPROMA,KLEVX)
REAL_B :: PSLB2I1(NPROMA,KLEVX)
REAL_B :: PSLB2A1(NPROMA,KLEVX)
REAL_B :: PSLB2O31(NPROMA,KLEVX)

REAL_B :: PVDIFU(NPROMA,KLEVX),PVDIFV(NPROMA,KLEVX),&
     &PVDIFQ(NPROMA,KLEVX),PVDIFT(NPROMA,KLEVX),&
     &PLITOT(NPROMA,KLEVX)
REAL_B :: PEXTRA(NPROMA,KLEVX,KFLDX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

! weight for the addition of physic. tendencies 

IF( KLEVX /= NFLEVG ) THEN
  CALL ABOR1('GPGETTEND: KLEVX /= NFLEVG')
ENDIF

DO JLEV=1,KLEVX
  DO JROF=KST,KEND
    PEXTRA(JROF,JLEV,1)=(_ONE_-RSLWX)*&
     &(PSLB2U1(JROF,JLEV)-PEXTRA(JROF,JLEV,1)-PVDIFU(JROF,JLEV))
    PEXTRA(JROF,JLEV,2)=(_ONE_-RSLWX)*&
     &(PSLB2V1(JROF,JLEV)-PEXTRA(JROF,JLEV,2)-PVDIFV(JROF,JLEV))
    PEXTRA(JROF,JLEV,3)=(_ONE_-RSLWX)*&
     &(PSLB2T1(JROF,JLEV)-PEXTRA(JROF,JLEV,3)-PVDIFT(JROF,JLEV))
    PEXTRA(JROF,JLEV,4)=(_ONE_-RSLWX)*&
     &(PSLB2Q1(JROF,JLEV)-PEXTRA(JROF,JLEV,4)-PVDIFQ(JROF,JLEV))

    IF(LSPL.OR.LGPL) THEN
      PEXTRA(JROF,JLEV,5)=PLITOT(JROF,JLEV)
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      PEXTRA(JROF,JLEV,6)=PLITOT(JROF,JLEV)
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      PEXTRA(JROF,JLEV,7)=(_ONE_-RSLWX)*(PSLB2A1(JROF,JLEV)-PEXTRA(JROF,JLEV,7))
    ENDIF
    IF(LGPO3) THEN
      PEXTRA(JROF,JLEV,8)=(_ONE_-RSLWX)*(PSLB2O31(JROF,JLEV)-PEXTRA(JROF,JLEV,8))
    ENDIF
  ENDDO
ENDDO

! modify the tendencies to add only RSLWX of the phy. tend. 
! to the values at the future time step

IF(.NOT.LFIRST) THEN
  DO JLEV=1,KLEVX
    DO JROF=KST,KEND
      PSLB2U1(JROF,JLEV)=PSLB2U1(JROF,JLEV)-PEXTRA(JROF,JLEV,1)
      PSLB2V1(JROF,JLEV)=PSLB2V1(JROF,JLEV)-PEXTRA(JROF,JLEV,2)
      PSLB2T1(JROF,JLEV)=PSLB2T1(JROF,JLEV)-PEXTRA(JROF,JLEV,3)
      PSLB2Q1(JROF,JLEV)=PSLB2Q1(JROF,JLEV)-PEXTRA(JROF,JLEV,4)

!            IF(LSPL.OR.LGPL) THEN
!              PSLB2L1(JROF,JLEV)=PSLB2L1(JROF,JLEV)
!            ENDIF
!            IF(LSPI.OR.LGPI) THEN
!              PSLB2I1(JROF,JLEV)=PSLB2I1(JROF,JLEV)
!            ENDIF
      IF(LSPA.OR.LGPA) THEN
        PSLB2A1(JROF,JLEV)=PSLB2A1(JROF,JLEV)-PEXTRA(JROF,JLEV,7)
      ENDIF
      IF(LGPO3) THEN
        PSLB2O31(JROF,JLEV)=PSLB2O31(JROF,JLEV)-PEXTRA(JROF,JLEV,8)
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPSAVPHYTEND
