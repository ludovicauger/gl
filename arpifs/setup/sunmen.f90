SUBROUTINE SUNMEN(KSMAX,KHTYP,KDGL,KLOEN,PSQM2,KDGSA,KDGEN,KMEN,PNLGINC)

#ifdef DOC

!**** *SUNMEN*  - Initialize maximum zonal wave number for each latitude

!     Purpose.
!     --------
!           Initialize maximum zonal wave number for each latitude

!**   Interface.
!     ----------
!        *CALL* *SUNMEN( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!               KSMAX : truncation
!               KHTYP : regular or reduced grid
!               KDGL  : number of latitudes
!               KLOEN : number of points on each latitude row
!               PSQM2 : square root of 1-Mu**2
!               KDGSA : first bound of arrays KLOEN,PSQM2
!               KDGEN : last bound of arrays KLOEN,PSQM2
!               PNLGINC : increment to get non-linear grid 
!        OUTPUT :
!               KMEN  : maximum zonal wave number for each latitude

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        none.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-04-29 from SUGEM1
!        Modified by M. Tolstykh: 94-08-31 Set-up for CUD interpolation
!        Modified by K. YESSAD (MARCH 1995): Extra-latitudes computations
!                 according to value of NDGSUR and LDPOLE only.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE and code under LDPOLE.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGEN
INTEGER_M :: KDGL
INTEGER_M :: KDGSA
INTEGER_M :: KHTYP
INTEGER_M :: KSMAX

!     DUMMY REAL SCALARS
REAL_B :: PNLGINC



INTEGER_M :: KLOEN(KDGSA:KDGEN), KMEN(KDGSA:KDGEN)
REAL_B :: PSQM2(KDGSA:KDGEN)
REAL_B :: ZSQM2(KDGSA:KDGEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDGNH, IDGSUR, JGL, JGLSUR

!     ------------------------------------------------------------------

!*       1.    Initialize KMEN for regular grid
!              --------------------------------

IF(KHTYP == 0)THEN
  DO JGL=KDGSA,KDGEN
    KMEN (JGL)=KSMAX
  ENDDO
ENDIF

!*       2.    Initialize KMEN for reduced grid
!              --------------------------------


IF(KHTYP /= 0)THEN

  IDGNH=(KDGL+1)/2
  DO JGL=KDGSA,KDGEN
    ZSQM2(JGL)=PSQM2(JGL)*PNLGINC
  ENDDO

!       * Northern hemisphere :
  KMEN(1)=MIN(KSMAX,INT(REAL(KLOEN(1)-1,JPRB)/(_TWO_+ZSQM2(1))))
  DO JGL=2,IDGNH
    KMEN(JGL)=MIN(KSMAX,MAX(KMEN(JGL-1),&
     &INT(REAL(KLOEN(JGL)-1,JPRB)/(_TWO_+ ZSQM2(JGL)))))
  ENDDO
!       * Southern hemisphere :
  KMEN(KDGL)=MIN(KSMAX,INT(REAL(KLOEN(KDGL)-1,JPRB)/(_TWO_+ZSQM2(KDGL))))
  DO JGL=KDGL-1, IDGNH+1, -1
    KMEN(JGL)=MIN(KSMAX,MAX(KMEN(JGL+1),&
     &INT(REAL(KLOEN(JGL)-1,JPRB)/(_TWO_+ ZSQM2(JGL)))))
  ENDDO
!       * Extrapolar latitudes :
  IDGSUR=KDGEN-KDGL
  IF (IDGSUR > 0) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JGLSUR=1,IDGSUR
      KMEN(1-JGLSUR)=KMEN(JGLSUR)
    ENDDO
!DIR$ IVDEP
!OCL NOVREC
    DO JGLSUR=1,IDGSUR
      KMEN(KDGL+JGLSUR)=KMEN(KDGL+1-JGLSUR)
    ENDDO
  ENDIF

ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUNMEN



