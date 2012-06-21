SUBROUTINE PMVARC


!      *PMVARC*  - Compute variances and covariances (Local Predictability Model).

!     Purpose.
!     --------
!           Compute variances and covariances.

!     Interface.
!     ----------
!        *CALL* *PMVARC*

!        Explicit arguments :
!        --------------------
!                      none

!        Implicit arguments :
!        --------------------
!         YOMPM3A
!         YOMPM3B

!     Method.
!     -------
!        Pvar = (RtHt)t * P0 * RtHt

!     Externals.
!     ----------


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup and Rachid Sebbari  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-09-30

!----------------------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULUSR1
USE YOMCVA   , ONLY : NVADIM
USE YOMPM3A  , ONLY : NCORR
USE YOMPM3B  , ONLY : RH



IMPLICIT NONE
REAL_B :: ZP0(NVADIM),ZCOUP(NVADIM)
REAL_B :: ZRESU(NCORR,NCORR),ZTEMP(NVADIM,NCORR)
REAL_B :: ZSIG(NCORR),ZRH(NVADIM,NCORR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFORMA, IIH, IPOINT, JC, JC1, JC2, JVA




IIH=0
DO JC=1,NCORR
  DO JVA=1,NVADIM
    IIH=IIH+1
    ZRH(JVA,JC)=RH(IIH)
  ENDDO
ENDDO

!       Reading of initial covariances matrix (P0)

REWIND(NULUSR1)
READ(NULUSR1) ZP0

!       Initialisation of shape function (not used !)

!     CALL SUSPE0
!     IF (JLEV.LE.NFLEV) THEN
!         DO 210 JSE=1,NSPEC2
!         SPT(JLEV,JSE)=1.
!         CALL CAININ (ZCOUP)
!     ELSE
DO JVA=1,NVADIM
  ZCOUP(JVA)=_ONE_
ENDDO
!     ENDIF

!       Computing of  P0 X RtHt

DO JC=1,NCORR
  IPOINT=(JC-1)*NVADIM
  DO JVA=1,NVADIM
    ZTEMP(JVA,JC)=ZP0(JVA)*ZRH(JVA,JC)
  ENDDO
ENDDO

!       Computing of  (RtHt)t X (P0 X RtHt)

DO JC1=1,NCORR
  DO JC2=1,NCORR
    ZRESU(JC1,JC2)=_ZERO_
  ENDDO
ENDDO
DO JC1=1,NCORR
  IPOINT=(JC1-1)*NVADIM
  DO JC2=1,NCORR
    DO JVA=1,NVADIM
      ZRESU(JC1,JC2)=ZRESU(JC1,JC2)+ZTEMP(JVA,JC2)*ZRH(JVA,JC1)
    ENDDO
  ENDDO
ENDDO

!       Write results

WRITE(0,*) '  '
DO JC=1,NCORR
  ZSIG(JC) = SQRT(ZRESU(JC,JC))
  WRITE(0,*) ' JC  ZSIG : ',JC,' ',ZSIG(JC)
ENDDO
DO JC1=1,NCORR
  DO JC2=1,NCORR
    IF (ZSIG(JC1) == _ZERO_.OR.ZSIG(JC2) == _ZERO_) THEN
      ZRESU(JC1,JC2)=_ZERO_
    ELSE
      ZRESU(JC1,JC2) = ZRESU(JC1,JC2) / ZSIG(JC1) / ZSIG(JC2)
    ENDIF
  ENDDO
ENDDO
WRITE(0,*) '  '
IFORMA=2000+NCORR
DO JC1=1,NCORR
  WRITE(0,2007) (ZRESU(JC1,JC2),JC2=1,NCORR)
ENDDO
WRITE(0,*) '  '

2006 FORMAT('  ',6(F6.3,'  '))
2007 FORMAT('  ',7(F6.3,'  '))

!        End

RETURN
END SUBROUTINE PMVARC



