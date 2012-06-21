SUBROUTINE SUFRAME(CDMCA,PMUCEN,PLOCEN,PSTRET,KSTTYP,KSMAX,&
                   &KDGL,KDLON,KLOEN,KMEN,PMU,LDGARD,KFLEV,PVP00,&
                   &PVALH,PVBH)

#ifdef DOC

!**** *SUFRAME* - Set up the frame of ARPEGE file

!     Purpose.   Initialize the frame of ARPEGE file
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUFRAME*

!        Explicit arguments :
!        --------------------
!     CDMCA : name of the frame
!     PMUCEN: Sine of the latitude of the pole of interest
!     PLOCEN: longitude of the pole of interest
!     PSTRET: stretching factor
!     KSTTYP: type of transformation
!     KSMAX : truncation
!     KDGL  : number of latitudes
!     KDLON : number of longitude
!     KLOEN : number of points on each latitude row
!     KMEN  : max. zonal wave number for each latitude row
!     PMU   : Sine of latitudes of the Gaussian grid
!     LDGARD: .TRUE. if the frame should be kept after closing the last file
!     KFLEV : number of vertical levels
!     PVP00 : ref. pressure
!     PVALH : vertical function A
!     PVBH  : vertical function B

!        Implicit arguments : None.
!        --------------------

!     Method.
!     -------

!     Externals : FACADE
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-04-29 from SUOPH
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE and of code under LDPOLE.
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGL
INTEGER_M :: KDLON
INTEGER_M :: KFLEV
INTEGER_M :: KSMAX
INTEGER_M :: KSTTYP

!     DUMMY LOGICAL SCALARS
LOGICAL LDGARD

!     DUMMY REAL SCALARS
REAL_B :: PLOCEN
REAL_B :: PMUCEN
REAL_B :: PSTRET
REAL_B :: PVP00



CHARACTER*16 CDMCA
INTEGER_M :: KLOEN((KDGL+1)/2),KMEN((KDGL+1)/2)
REAL_B :: PMU((KDGL+1)/2), PVALH(0:KFLEV), PVBH(0:KFLEV)

REAL_B :: ZSINLA((KDGL+1)/2)
INTEGER_M :: INLOPA((KDGL+1)/2),INOZPA((KDGL+1)/2)
REAL_B :: ZSINLB(0:(KDGL+1)/2)
INTEGER_M :: INLOPB(0:(KDGL+1)/2),INOZPB(0:(KDGL+1)/2)
REAL_B :: ZVALH(2),ZVBH(2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDGNH, INLATI, INXLON, ITRONC, ITYPTR, JGL

!     LOCAL REAL SCALARS
REAL_B :: ZCLOPO, ZCODIL, ZSLAPO, ZSLOPO


!*       1.   DEFINE THE FRAME

ZSLAPO = PMUCEN
ZCLOPO = COS(PLOCEN)
ZSLOPO = SIN(PLOCEN)
ZCODIL = PSTRET
ITYPTR = KSTTYP
ITRONC = KSMAX
INLATI = KDGL
INXLON = KDLON
IDGNH  = (KDGL+1)/2
DO JGL=1,IDGNH
  INLOPA(JGL) = KLOEN(JGL)
  INOZPA(JGL) = KMEN(JGL)
  ZSINLA(JGL) = PMU(JGL)
ENDDO
IF (KFLEV > 1) THEN
  CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
   &INLATI,INXLON,INLOPA,INOZPA,ZSINLA,KFLEV,PVP00,&
   &PVALH,PVBH,LDGARD)
ELSE
  ZVALH(1) = 0._JPRB
  ZVALH(2) = 0._JPRB
  ZVBH(1) = 0._JPRB
  ZVBH(2) = 1._JPRB
  CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
   &INLATI,INXLON,INLOPA,INOZPA,ZSINLA,KFLEV,PVP00,&
   &ZVALH,ZVBH,LDGARD)
ENDIF

! -------------------------------------------------------------------

RETURN
END SUBROUTINE SUFRAME



