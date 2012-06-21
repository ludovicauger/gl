SUBROUTINE EDIGFILAD(KSTEP, KDIGLST, PSPA3, PSPA2, PSPA1, LDIAB)

#ifdef DOC


!     PURPOSE
!     -------
!      Adjoint of EDIGFIL used to compute the gradient of Jc-DFI

!     INTERFACE
!     ---------
!        *CALL* EDIGFILAD(...)*

!     EXPLICIT ARGUMENTS
!     ------------------
!        KSTEP: actual timestep
!        KDIGLST: number of integration steps in one direction
!        PDSPA3...: QNORM *B_n
!        LDIAB: .TRUE. (kept

!     IMPLICIT ARGUMENTS : none
!     ------------------

!     EXTERNALS:
!     ----------
!        ADD2SPA3

!     REFERENCE
!     ---------
!            ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!       P. Gauthier GMAP/CNRM

!     MODIFICATIONS
!     -------------
!         Original: 1999-01-12
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   ,LRECURS
USE YOMVAR   , ONLY : LUSEJCDFI
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMSP    , ONLY: SPA3, SPA2
USE YEMSP    , ONLY: SPA1

IMPLICIT NONE


INTEGER_M :: KSTEP, KDIGLST
LOGICAL LDIAB
REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D),PSPA2(NSPEC2,NFD2D),PSPA1(NFLEVL,2)

!     Local variables

REAL_B :: ZH, ZONE
INTEGER_M :: JK, JF, J

IF(.NOT.LUSEJCDFI) THEN
  WRITE(NULOUT,*)' DFI used only for diagnostic purpose',KSTEP &
   &,' KDIGLST = ', KDIGLST
  RETURN
ENDIF

!     Actual value of filter weights

IF(KSTEP > KDIGLST) THEN
  ZH = _ZERO_
ELSE
  IF (LDIAB) THEN
    ZH = - HWOPF(KDIGLST+1-KSTEP)
  ELSE
    ZH = - HWOPFA(KDIGLST+1-KSTEP)
  ENDIF
ENDIF
IF(KSTEP == KDIGLST/2) THEN
  ZH = _ONE_ + ZH
ENDIF
!WRITE(NULOUT,*)' EDIGFILAD- No. Time Step: ',KSTEP,' KDIGLST = '&
!     &, KDIGLST,' Weight = ',ZH

!     Add the contribution to SPA3 and SPA2

ZONE = _ONE_

IF (LELAM) THEN
  DO JK=1,NFLEVL
    SPA1(JK,1) = ZONE*SPA1(JK,1)+ ZH*PSPA1(JK,1)
    SPA1(JK,2) = ZONE*SPA1(JK,2)+ ZH*PSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      SPA2(J,JF) = ZONE*SPA2(J,JF)+ ZH*PSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

CALL GSTATS(1095,0)
DO JF=1,NS3D
!$OMP PARALLEL PRIVATE(J,JK)
!$OMP DO SCHEDULE(STATIC)
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      SPA3(JK,J,JF) = ZONE*SPA3(JK,J,JF)+ ZH*PSPA3(JK,J,JF)
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
ENDDO
CALL GSTATS(1095,1)

RETURN
END SUBROUTINE EDIGFILAD
