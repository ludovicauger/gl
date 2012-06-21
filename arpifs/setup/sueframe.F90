SUBROUTINE SUEFRAME(CDMCA,PEBETA,LDMAP,KMSMAX,KSMAX,KDGL,KDLON,&
                    &LDGARD,KROTEQ,PELONR,PELATR,PELON1,PELAT1,&
                    &PELON2,PELAT2,PELON0,PELAT0,PERPK,KSOTRP,&
                    &KGIV0,PELX,PELY,PEDELX,PEDELY,PEXWN,PEYWN,&
                    &KDLUN,KDLUX,KDGUN,KDGUX,KBZONL,KBZONG,KFLEV,&
                    &PVP00,PVALH,PVBH,KDOM,KS)

#ifdef DOC

!**** *SUEFRAME* - Set up the frame of ARPEGE/ALADIN file

!     Purpose.   Initialize the frame of ARPEGE/ALADIN file
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUEFRAME*

!        Explicit arguments :
!        --------------------
!     CDMCA : name of the frame
!     PEBETA: angle of rotation
!     LDMAP : .T./.F. if coordinates/wavelenghts define the domain
!     KMSMAX: truncation in y direction
!     KSMAX : truncation in x direction
!     KDGL  : number of latitude rows in C+I+E
!     KDLON : number of longitude rows in C+I+E
!     LDGARD: .TRUE. if the frame should be kept after closing the last file
!     KROTEQ: parameter for the rotation
!     PELONR: LAR geographic longitude of reference point of rotation
!     PELATR: FIR geographic latitude of reference point of rotation
!     PELON1: LA1G geographic longitude of the SW corner of useful domain
!     PELAT1: FI1G geographic latitude of the SW corner of useful domain
!     PELON2: LA1G geographic longitude of the NE corner of useful domain
!     PELAT2: FI1G geographic latitude of the NE corner of useful domain
!     PELON0: LA0 geographic longitude of reference for the projection
!     PELAT0: FI0 geographic latitude of reference for the projection
!     PERPK : K projection parameter and definition
!     KSOTRP: isotropy parameter under projection
!     KGIV0 : choice of reference point for projection
!     PELX  : wavelenght of the domain in x direction
!     PELY  : wavelenght of the domain in y direction
!     PEDELX: grid size along x
!     PEDELY: grid size along y
!     PEXWN : wavenumber in x direction
!     PEYWN : wavenumber in y direction
!     KDLUN : lower first dimension of the domain of interest
!     KDLUX : upper first dimension of the domain of interest
!     KDGUN : lower second dimension of the domain of interest
!     KDGUX : upper second dimension of the domain of interest
!     KBZONL: half-size of I zone in x
!     KBZONG: half-size of I zone in y
!     KFLEV : number of vertical levels
!     PVP00 : ref. pressure
!     PVALH : vertical function A
!     PVBH  : vertical function B
!     KDOM  : how the area C+I and E are computed
!     KS    : unpacked undertruncation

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
!        Original : 94-04-29 from SUEOPH
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBZONG
INTEGER_M :: KBZONL
INTEGER_M :: KDGL
INTEGER_M :: KDGUN
INTEGER_M :: KDGUX
INTEGER_M :: KDLON
INTEGER_M :: KDLUN
INTEGER_M :: KDLUX
INTEGER_M :: KDOM
INTEGER_M :: KFLEV
INTEGER_M :: KGIV0
INTEGER_M :: KMSMAX
INTEGER_M :: KROTEQ
INTEGER_M :: KS
INTEGER_M :: KSMAX
INTEGER_M :: KSOTRP

!     DUMMY LOGICAL SCALARS
LOGICAL LDGARD
LOGICAL LDMAP

!     DUMMY REAL SCALARS
REAL_B :: PEBETA
REAL_B :: PEDELX
REAL_B :: PEDELY
REAL_B :: PELAT0
REAL_B :: PELAT1
REAL_B :: PELAT2
REAL_B :: PELATR
REAL_B :: PELON0
REAL_B :: PELON1
REAL_B :: PELON2
REAL_B :: PELONR
REAL_B :: PELX
REAL_B :: PELY
REAL_B :: PERPK
REAL_B :: PEXWN
REAL_B :: PEYWN
REAL_B :: PVP00



CHARACTER*16 CDMCA
REAL_B :: ZGEOM(18)
INTEGER_M :: IDOM(8),ISUBTR(1)
REAL_B :: ZVALH(2),ZVBH(2), PVALH(0:KFLEV), PVBH(0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INLATI, INXLON, ITRONC, ITYPTR

!     LOCAL REAL SCALARS
REAL_B :: ZCLOPO, ZCODIL, ZSLAPO, ZSLOPO


!*       1.   DEFINE THE FRAME

ZSLAPO = PEBETA
ZCLOPO = 0._JPRB
ZSLOPO = 0._JPRB
IF (LDMAP) THEN
  ZCODIL = 0._JPRB
ELSE
  ZCODIL = -_ONE_
ENDIF
ITYPTR = -KMSMAX
ITRONC = KSMAX
INLATI = KDGL
INXLON = KDLON

ZGEOM (1)  = REAL(KROTEQ,JPRB)
ZGEOM (2)  = PELONR
ZGEOM (3)  = PELATR
ZGEOM (4)  = PELON1
ZGEOM (5)  = PELAT1
ZGEOM (6)  = PELON2
ZGEOM (7)  = PELAT2
ZGEOM (8)  = PELON0
ZGEOM (9)  = PELAT0
ZGEOM (10) = PERPK
ZGEOM (11) = REAL(KSOTRP,JPRB)
ZGEOM (12) = REAL(KGIV0,JPRB)
ZGEOM (13) = PELX
ZGEOM (14) = PELY
ZGEOM (15) = PEDELX
ZGEOM (16) = PEDELY
ZGEOM (17) = PEXWN
ZGEOM (18) = PEYWN

IDOM  (1)  = KS
IDOM  (2)  = KDOM
IDOM  (3)  = KDLUN
IDOM  (4)  = KDLUX
IDOM  (5)  = KDGUN
IDOM  (6)  = KDGUX
IDOM  (7)  = KBZONL
IDOM  (8)  = KBZONG

IF (KFLEV > 1) THEN
  CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
   &INLATI,INXLON,IDOM,ISUBTR,ZGEOM,KFLEV,PVP00,PVALH,PVBH,LDGARD)
ELSE
  ZVALH(1) = 0._JPRB
  ZVALH(2) = 0._JPRB
  ZVBH(1) = 0._JPRB
  ZVBH(2) = 1._JPRB
  CALL FACADE(CDMCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
   &INLATI,INXLON,IDOM,ISUBTR,ZGEOM,KFLEV,PVP00,ZVALH,ZVBH,LDGARD)
ENDIF


! -------------------------------------------------------------------

RETURN
END SUBROUTINE SUEFRAME



