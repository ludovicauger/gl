SUBROUTINE CORDON(KDGL1,KDGSA1,KDGEN1,KXLON1,KNLOP1,PSINLA1,&
                  &KTYP1,PSLAP1,PCLOP1,PSLOP1,PCDIL1,&
                  &KDGL2,KDGSA2,KDGEN2,KXLON2,KNLOP2,PSINLA2,&
                  &KTYP2,PSLAP2,PCLOP2,PSLOP2,PCDIL2,&
                  &PLAT,PLONG,KLEN)

!**** *CORDON*  - CORDON of coordinates of the output grid

!     Purpose.
!     --------
!           Computes positioning of the output grid points in the
!       input grid point network. It is preparation for horizontal
!       interpolation ARPEGE - ARPEGE: input information for routine
!       HORIBL.

!**   Interface.
!     ----------
!     *CALL      CORDON(...)

!        Explicit arguments :
!        --------------------
!        Input:  first geometry:

!        KDGL1      :     Number of latitudes
!        KDGSA1     :     Index of the first latitude in *FA*
!        KDGEN1     :     Index of the last latitude in *FA*
!        KXLON1     :     Maximal number of longitudes on a parallel
!        KNLOP1     :     Number of longitudes on parallel
!        PSINLA1    :     Sinus of latitudes
!        KTYP1      :     Type of transform
!        PSLAP1     :     Sinus of latitude of pole of dilatation
!        PCLOP1     :     Cosinus of longitude of pole of dilatation
!        PSLOP1     :     Sinus of longitude of pole of dilatation
!        PCDIL1     :     Stretching factor

!        Input:  second geometry:

!        KDGL2      :     Number of latitudes
!        KDGSA2     :     Index of the first latitude in *FA*
!        KDGEN2     :     Index of the last latitude in *FA*
!        KXLON2     :     Maximal number of longitudes on a parallel
!        KNLOP2     :     Number of longitudes on parallel
!        PSINLA2    :     Sinus of latitudes
!        KTYP2      :     Type of transform
!        PSLAP2     :     Sinus of latitude of pole of dilatation
!        PCLOP2     :     Cosinus of longitude of pole of dilatation
!        PSLOP2     :     Sinus of longitude of pole of dilatation
!        PCDIL2     :     Stretching factor

!        Output:

!        PLAT       :     Latitudes of output points
!                         in first geometry
!        PLONG      :     Longitudes of "output" points
!                         in first geometry
!        KLEN       :     Real length of the vector carrying the
!                         sequence of "output" points

!        Implicit arguments :
!        --------------------
!        YOMCST
!        YOMCT0
!        YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        TRACARE
!        TRARECA

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGEN1
INTEGER_M :: KDGEN2
INTEGER_M :: KDGL1
INTEGER_M :: KDGL2
INTEGER_M :: KDGSA1
INTEGER_M :: KDGSA2
INTEGER_M :: KLEN
INTEGER_M :: KTYP1
INTEGER_M :: KTYP2
INTEGER_M :: KXLON1
INTEGER_M :: KXLON2

!     DUMMY REAL SCALARS
REAL_B :: PCDIL1
REAL_B :: PCDIL2
REAL_B :: PCLOP1
REAL_B :: PCLOP2
REAL_B :: PSLAP1
REAL_B :: PSLAP2
REAL_B :: PSLOP1
REAL_B :: PSLOP2




REAL_B ::     PSINLA1(KDGSA1:KDGEN1)
INTEGER_M ::  KNLOP1 (KDGSA1:KDGEN1)

REAL_B ::     PSINLA2(KDGSA2:KDGEN2)
INTEGER_M ::  KNLOP2 (KDGSA2:KDGEN2)

REAL_B ::     PLAT(KDGL2*KXLON2),   PLONG(KDGL2*KXLON2)

!*    Local arrays:


REAL_B :: ZSLAC (KDGL2*KXLON2),       ZSLOC(KDGL2*KXLON2)
REAL_B :: ZCLOC (KDGL2*KXLON2)

REAL_B :: ZSLAR (KDGL2*KXLON2),       ZSLOR(KDGL2*KXLON2)
REAL_B :: ZCLOR (KDGL2*KXLON2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, INDEX, ITYP, JL, JLAT, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZCLAP, ZCLOP, ZCODIL, ZRAD, ZSLAP, ZSLOP, ZXX



!     ZSLAC         Sinus of latitudes at the virtual sphere
!     ZSLOC         Sinus of longitudes       - " -
!     ZCLOC         Cosinus of longitudes     - " -

!     ZSLAR         Sinus of latitudes at the "real" sphere
!     ZSLOR         Sinus of longitudes       - " -
!     ZCLOR         Cosinus of longitudes     - " -

!      -----------------------------------------------------------

!*       1.    Compute coordinates.
!              --------------------


!*             Prepare arguments for TRACARE and TRARECA

INDEX = 1
DO JLAT = 1, KDGL2
  DO JLON = 1, KNLOP2(JLAT)
    ZXX = REAL(JLON-1,JPRB)*2*RPI/REAL(KNLOP2(JLAT),JPRB)
    ZSLAC(INDEX) = PSINLA2(JLAT)
    ZSLOC(INDEX) = SIN(ZXX)
    ZSLOC(INDEX) = MAX(-_ONE_,MIN(_ONE_,ZSLOC(INDEX)))
    ZCLOC(INDEX) = COS(ZXX)
    ZCLOC(INDEX) = MAX(-_ONE_,MIN(_ONE_,ZCLOC(INDEX)))
    INDEX = INDEX+1
  ENDDO
ENDDO

ILEN = INDEX - 1


ZSLAP = PSLAP2
ZCLAP = COS(ASIN(PSLAP2))
ZSLOP = PSLOP2
ZCLOP = PCLOP2
ZCODIL= PCDIL2
ITYP  = KTYP2

!*             Compute coordinates

CALL TRACARE(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,ILEN &
            &,ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZCODIL,ITYP)

ZSLAP = PSLAP1
ZCLAP = COS(ASIN(PSLAP1))
ZSLOP = PSLOP1
ZCLOP = PCLOP1
ZCODIL= PCDIL1
ITYP  = KTYP1

CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,ILEN &
            &,ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZCODIL,ITYP)

DO JL=1,ILEN
  ZRAD=ASIN(ZSLOC(JL))
  IF(ZCLOC(JL) < _ZERO_) ZRAD=RPI-ZRAD
  IF(ZRAD < _ZERO_) ZRAD=ZRAD+2*RPI
  PLONG(JL)=ZRAD
  PLAT(JL)=ASIN(ZSLAC(JL))
ENDDO
KLEN=ILEN

RETURN
END SUBROUTINE CORDON
