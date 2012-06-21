SUBROUTINE GPGETTEND(LDFIRST,KST,KEND,PEXTRA,KLEVX,KFLDX &
 &,PSLB2U1,PSLB2V1,PSLB2T1 &
 &,PSLB2Q1,PSLB2L1,PSLB2I1 &
 &,PSLB2A1,PSLB2O31)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPL     ,LGPI     ,&
            &LGPA     ,LGPO3    ,LSPL     ,LSPI     ,LSPA

#ifdef DOC
!**** *GPGETTEND - get dynam. tendencies from extra fields buffer

!     Purpose. get dynam. tendencies in extra fields buffer
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPGETTEND(...)*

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
LOGICAL LDFIRST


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
INTEGER_M :: JLEV, JROF,IFLD


!     ------------------------------------------------------------------

IF( KLEVX /= NFLEVG ) THEN
  CALL ABOR1('GPGETTEND: KLEVX /= NFLEVG')
ENDIF

IF(.NOT.LDFIRST) THEN

  IFLD=1
  PSLB2U1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
  PSLB2V1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
  PSLB2T1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  IFLD=IFLD+1
  PSLB2Q1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
! jump one, as this field contains the surplus water from the 
! supersaturation check which is rained out in the next time step
  IFLD=IFLD+1
  IF(LGPO3) THEN
    IFLD=IFLD+1
    PSLB2O31(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  ENDIF
  IF(LSPL.OR.LGPL) THEN
    IFLD=IFLD+1
    PSLB2L1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  ENDIF
  IF(LSPI.OR.LGPI) THEN
    IFLD=IFLD+1
    PSLB2I1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  ENDIF
  IF(LSPA.OR.LGPA) THEN
    IFLD=IFLD+1
    PSLB2A1(KST:KEND,1:KLEVX)=PEXTRA(KST:KEND,1:KLEVX,IFLD)
  ENDIF
ELSE
  DO JLEV=1,KLEVX
    DO JROF=KST,KEND
      PSLB2U1(JROF,JLEV)=_ZERO_
      PSLB2V1(JROF,JLEV)=_ZERO_
      PSLB2T1(JROF,JLEV)=_ZERO_
      PSLB2Q1(JROF,JLEV)=_ZERO_
      IF(LSPL.OR.LGPL) THEN
        PSLB2L1(JROF,JLEV)=_ZERO_
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        PSLB2I1(JROF,JLEV)=_ZERO_
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        PSLB2A1(JROF,JLEV)=_ZERO_
      ENDIF
      IF(LGPO3) THEN
        PSLB2O31(JROF,JLEV)=_ZERO_
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGETTEND
