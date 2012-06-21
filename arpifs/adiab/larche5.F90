! This directive is necessary to stop pre-computing the reciprocal of PCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHE5(KPROMA,KSTART,KPROF,KFLEV,KLEV &
                 &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
                 &,PLOCEN,PMUCEN,PCOLON,PSILON &
                 &,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
                 &,KROT,PLON5,PLAT5,PO5,PQ5 &
                 &,PCOSLR5,PCOSLA5,PXX5,PYY5,PZW5,PZA5,PDECO5,P1ST5)

#ifdef DOC
!**** *LARCHE  -  semi-LAgrangian scheme:
!                 Research of the Coordinates (of the medium or origin
!                 point).

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.

!**   Interface.
!     ----------
!        *CALL* *LARCHE(KPROMA,KSTART,KPROF,KFLEV
!                      ,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI
!                      ,PLOCEN,PMUCEN,PCOLON,PSILON
!                      ,PGEMU,PGSQM2,PGECLO,PGESLO
!                      ,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5
!                      ,KROT,PLON,PLAT,PO,PQ)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KLEV    - current level
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PLOCEN  - geographic longitude of the stretching pole.
!          PMUCEN  - sinus of the geographic latitude of the stretching
!                    pole.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PCOSCO5  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5  - sinus of the interpolation point geographic latitude.
!          PCOPHI5  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT:


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCIN.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KROT
INTEGER_M :: KSTART
INTEGER_M :: KSTTYP
INTEGER_M :: KLEV

!     DUMMY REAL SCALARS
REAL_B :: PC2M1
REAL_B :: PC2P1
REAL_B :: PDEPI
REAL_B :: PDSTRET
REAL_B :: PI
REAL_B :: PLOCEN
REAL_B :: PMUCEN

REAL_B :: PCOLON(KPROMA)
REAL_B :: PSILON(KPROMA)
REAL_B :: PGEMU (KPROMA)
REAL_B :: PGSQM2(KPROMA)
REAL_B :: PGECLO(KPROMA)
REAL_B :: PGESLO(KPROMA)
REAL_B :: PCOSCO5(KPROMA,KFLEV)
REAL_B :: PSINCO5(KPROMA,KFLEV)
REAL_B :: PSINLA5(KPROMA,KFLEV)
REAL_B :: PCOPHI5(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: PCOSLR5(KPROMA)
REAL_B :: PCOSLA5(KPROMA)
REAL_B :: PXX5(KPROMA)
REAL_B :: PYY5(KPROMA)
REAL_B :: PZW5(KPROMA)
REAL_B :: PZA5(KPROMA)
REAL_B :: PDECO5(KPROMA)
REAL_B :: P1ST5(KPROMA)
REAL_B :: PLAT5(KPROMA,KFLEV)
REAL_B :: PLON5(KPROMA,KFLEV)
REAL_B :: PO5(KPROMA,KFLEV)
REAL_B :: PQ5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROF

!     LOCAL REAL SCALARS

REAL_B :: ZEPS,ZMU5

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------


ZEPS=1.E-14_JPRB

IF(KSTTYP == 1.AND.ABS(PC2M1) < ZEPS) THEN

!        NO POLE STRETCHING, NO POLE TILTING.

  DO JROF=KSTART,KPROF
    PCOSLR5(JROF)=SQRT(PCOSCO5(JROF,KLEV)*PCOSCO5(JROF,KLEV)&
     &+PSINCO5(JROF,KLEV)*PSINCO5(JROF,KLEV))
    PCOSLR5(JROF)=MAX(PCOSLR5(JROF),ZEPS)
    PCOSLA5(JROF)=PCOSLR5(JROF)
    PXX5(JROF)=PCOLON(JROF)*PCOSCO5(JROF,KLEV)&                    
     &-PSILON(JROF)*PSINCO5(JROF,KLEV)
    PYY5(JROF)=PSILON(JROF)*PCOSCO5(JROF,KLEV)&
     &+PCOLON(JROF)*PSINCO5(JROF,KLEV)
    ZMU5=PSINLA5(JROF,KLEV)
    IF (ABS(ZMU5) >= _ONE_) THEN
      ZMU5=SIGN(_ONE_,ZMU5)
    ENDIF
    PLAT5(JROF,KLEV)=ASIN(ZMU5)
    PZW5(JROF)=PXX5(JROF)/PCOSLA5(JROF)
    IF (ABS(PZW5(JROF)) >= _ONE_) THEN
      PZW5(JROF) = SIGN(_ONE_,PZW5(JROF))
    ENDIF
    
    PLON5(JROF,KLEV)=MOD(PI+SIGN(_ONE_,PYY5(JROF))*&
     & (ACOS(PZW5(JROF))-PI),PDEPI)
    
    PZA5(JROF)=PYY5(JROF)/PCOSLA5(JROF)
    IF (ABS(PZA5(JROF)) >= _ONE_) THEN
      PZA5(JROF) = SIGN(_ONE_,PZA5(JROF))
    ENDIF
  ENDDO
    
  IF (KROT == 1) THEN
    DO JROF=KSTART,KPROF
      PDECO5(JROF)=_ONE_/(_ONE_+PCOPHI5(JROF,KLEV))
      P1ST5(JROF) = _ONE_/PCOSLA5(JROF)
      PO5(JROF,KLEV)=(PGSQM2(JROF)*PCOSLA5(JROF) &
       &+(_ONE_+PGEMU(JROF)*PSINLA5(JROF,KLEV))&
       &*PCOSCO5(JROF,KLEV)*P1ST5(JROF))*PDECO5(JROF)
      PQ5(JROF,KLEV)=-(PGEMU(JROF)+PSINLA5(JROF,KLEV))&
       &*PSINCO5(JROF,KLEV)*P1ST5(JROF)*PDECO5(JROF)
    ENDDO
  ENDIF

ELSE

!        POLE STRETCHING
  CALL ABOR1('LARCHE5:POLE STRETCHING  NOT CODED')  

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCHE5



