SUBROUTINE ZODIF0(KFLEV,KGL1,KGL2)


#include "tsmbkind.h"

USE YOMZDI   , ONLY : AZDIFCQ  ,AZDIFCS  ,AZDIFTQ  ,AZDIFTS  ,&
            &AZFPLCL  ,AZFPLCN  ,AZFPLSL  ,AZFPLSN  ,AZFRSO   ,&
            &AZFRTH   ,AZSTRCU  ,AZSTRCV  ,AZSTRDU  ,AZSTRDV  ,&
            &AZSTRTU  ,AZSTRTV  ,AZFCQNG  ,AZFCHOZ  ,AZFHP    ,&
            &AZFDIS   ,AZSTRMU  ,AZSTRMV  ,AZFRMH   ,AZIGM
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *ZODIF0* - ZONAL DIAGNOSTICS OF PHYSICAL FLUXES: INITIAL SET TO 0.
!                + ZONAL AVERAGE OF (1/MAP FACTOR)**2

!     Purpose. ZONAL DIAGNOSTICS OF PHYSICAL FLUXES: INITIAL SET TO 0.
!     --------  + ZONAL AVERAGE OF (1/MAP FACTOR)**2

!**   Interface.
!     ----------
!        *CALL* *ZODIF0(KFLEV,KGL1,KGL2)

!        Explicit arguments :
!        --------------------

!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)

!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by CNT4.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (EERM/CRMD).

!     Modifications.
!     --------------
!        Original : 91-01-03
!        Modified 91-06-10 by A.Lasserre-Bigorry (middle atmosphere model)
!        Modified 91-06-25 by A.Lasserre-Bigorry (ozone chemistry)
!        Modified 92-05-25 by C.Dreveton
!        Modified 93-12-31 by K. YESSAD (zonal average of map factor).
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KGL1
INTEGER_M :: KGL2



!     LOCAL INTEGER SCALARS
INTEGER_M :: JGL, JLEV, JLON



!     1: ZONAL DIAGNOSTICS:


DO JLEV=0,KFLEV
  DO JGL=KGL1,KGL2
    AZDIFCQ(JLEV,JGL)=_ZERO_
    AZDIFCS(JLEV,JGL)=_ZERO_
    AZDIFTQ(JLEV,JGL)=_ZERO_
    AZDIFTS(JLEV,JGL)=_ZERO_
    AZFCQNG(JLEV,JGL)=_ZERO_
    AZFPLCL(JLEV,JGL)=_ZERO_
    AZFPLCN(JLEV,JGL)=_ZERO_
    AZFPLSL(JLEV,JGL)=_ZERO_
    AZFPLSN(JLEV,JGL)=_ZERO_
    AZFRSO (JLEV,JGL)=_ZERO_
    AZFRTH (JLEV,JGL)=_ZERO_
    AZSTRCU(JLEV,JGL)=_ZERO_
    AZSTRCV(JLEV,JGL)=_ZERO_
    AZSTRDU(JLEV,JGL)=_ZERO_
    AZSTRDV(JLEV,JGL)=_ZERO_
    AZSTRTU(JLEV,JGL)=_ZERO_
    AZSTRTV(JLEV,JGL)=_ZERO_
    AZSTRMU(JLEV,JGL)=_ZERO_
    AZSTRMV(JLEV,JGL)=_ZERO_
    AZFRMH (JLEV,JGL)=_ZERO_
    AZFCHOZ(JLEV,JGL)=_ZERO_
    AZFHP  (JLEV,JGL)=_ZERO_
    AZFDIS (JLEV,JGL)=_ZERO_
  ENDDO
ENDDO

DO JGL=KGL1,KGL2
  AZIGM(JGL)=_ZERO_
  DO JLON=1,NLOEN(JGL)
    AZIGM(JGL)=AZIGM(JGL)+(_ONE_/GM(JLON+NSTAGP(JGL))**2)
  ENDDO
  AZIGM(JGL)=AZIGM(JGL)/REAL(NLOEN(JGL),JPRB)
ENDDO

RETURN
END SUBROUTINE ZODIF0
