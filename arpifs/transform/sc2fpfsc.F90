SUBROUTINE SC2FPFSC(KGL1,KGL2,PU,PV,KLEV)

!**** *SC2FPFSC* - Division by a*cos(theta) for post-processed wind

!     Purpose.
!     --------
!        In Fourier space divide u and v by a*cos(theta).

!**   Interface.
!     ----------
!        CALL SC2FPFSC(..)

!        Explicit arguments :  KGL1   - first latitude
!        --------------------  KGL2   - last latitude
!                              PU     - u-wind                  (input/output)
!                              PV     - v-wind                  (input/output)
!                              KLEV   - number of post-processing levels

!        Implicit arguments :  RACTHE (YOMLAP) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NPROMAG
USE YOMLEG   , ONLY : RACTHE
USE YOMGEM   , ONLY : NMEN
USE YOMSC2   , ONLY : NSTABUF
USE YOMMP    , ONLY : NPTRLS, MYSETA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KLEV


REAL_B :: PU  (NPROMAG,KLEV)
REAL_B :: PV  (NPROMAG,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLOFF, JGL, JLEV, JLON


!     ------------------------------------------------------------------

!*       1.    DIVIDE U V BY A*COS(THETA)
!              --------------------------

IF (LMESSP) THEN
  IGLOFF=NPTRLS(MYSETA)-KGL1
ELSE
  IGLOFF=0
ENDIF

DO JGL=KGL1,KGL2

  DO JLEV=1,KLEV
    DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
      PU(JLON,JLEV)=PU(JLON,JLEV)*RACTHE(JGL+IGLOFF)
      PV(JLON,JLEV)=PV(JLON,JLEV)*RACTHE(JGL+IGLOFF)
    ENDDO
  ENDDO

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2FPFSC
