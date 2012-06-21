SUBROUTINE GPSAVTEND(KST,KEND,PEXTRA,KLEVX,KFLDX &
 &,PSLB2U1,PSLB2V1,PSLB2T1 &
 &,PSLB2Q1,PSLB2L1,PSLB2I1 &
 &,PSLB2A1,PSLB2O31)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPL     ,LGPI     ,&
            &LGPA     ,LGPO3    ,LSPL     ,LSPI     ,LSPA

#ifdef DOC
!**** *GPSAVTEND - save dynam. tendencies in extra fields buffer

!     Purpose. save dynam. tendencies in extra fields buffer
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


REAL_B :: PSLB2U1(NPROMA,KLEVX)
REAL_B :: PSLB2V1(NPROMA,KLEVX)
REAL_B :: PSLB2T1(NPROMA,KLEVX)
REAL_B :: PSLB2Q1(NPROMA,KLEVX)
REAL_B :: PSLB2L1(NPROMA,KLEVX)
REAL_B :: PSLB2I1(NPROMA,KLEVX)
REAL_B :: PSLB2A1(NPROMA,KLEVX)
REAL_B :: PSLB2O31(NPROMA,KLEVX)
REAL_B :: PEXTRA(NPROMA,KLEVX,KFLDX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

IF( KLEVX /= NFLEVG ) THEN
  CALL ABOR1('GPGETTEND: KLEVX /= NFLEVG')
ENDIF

DO JLEV=1,KLEVX
  DO JROF=KST,KEND
    PEXTRA(JROF,JLEV,1)=PSLB2U1(JROF,JLEV)
    PEXTRA(JROF,JLEV,2)=PSLB2V1(JROF,JLEV)
    PEXTRA(JROF,JLEV,3)=PSLB2T1(JROF,JLEV)
    PEXTRA(JROF,JLEV,4)=PSLB2Q1(JROF,JLEV)
    IF(LSPL.OR.LGPL) THEN
      PEXTRA(JROF,JLEV,5)=PSLB2L1(JROF,JLEV)
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      PEXTRA(JROF,JLEV,6)=PSLB2I1(JROF,JLEV)
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      PEXTRA(JROF,JLEV,7)=PSLB2A1(JROF,JLEV)
    ENDIF
    IF(LGPO3) THEN
      PEXTRA(JROF,JLEV,8)=PSLB2O31(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPSAVTEND
