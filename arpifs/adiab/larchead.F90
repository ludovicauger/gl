! This directive is necessary to stop pre-computing the reciprocal of ZCOSLA5
! leads to bad test of adjoint /MH
!OCL NOEVAL
SUBROUTINE LARCHEAD(KPROMA,KSTART,KPROF,KFLEV &
                 &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
                 &,PLOCEN,PMUCEN,PCOLON,PSILON &
                 &,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PCOSCO,PSINCO,PSINLA,PCOPHI &
                 &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
                 &,KROT,PLON,PLAT,PO,PQ &
                 &,PLON5,PLAT5,PO5,PQ5)

#ifdef DOC
!**** *LARCHEAD - semi-LAgrangian scheme:   (adjoint version)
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
!        *CALL* *LARCHEAD(........)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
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
!          PLON    - longitude of the interpolation point in the
!                    work sphere.
!          PLAT    - latitude of the interpolation point in the
!                    work sphere.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
! ----------------------- trajectory variables -------------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographic latitude.
!          PCOPHI5 - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
! ----------------------------------------------------------------------
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT:
! ----------------------- trajectory variables -------------------------
!          PLON5   - longitude of the interpolation point in the
!                    work sphere.
!          PLAT5   - latitude of the interpolation point in the
!                    work sphere.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
! ----------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD, LARCIN2AD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!      Original : 98/10/20
!      Modified 00-06-13 by C. Temperton: More careful treatment of    
!                  strange angles (to match modifications in LARCHETL).
!      Modified 00-11-10 by C. Temperton: bugfix (compatibility with TL)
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
REAL_B :: PLON(KPROMA,KFLEV)
REAL_B :: PLAT(KPROMA,KFLEV)
REAL_B :: PO  (KPROMA,KFLEV)
REAL_B :: PQ  (KPROMA,KFLEV)
REAL_B :: PCOSCO5(KPROMA,KFLEV)
REAL_B :: PSINCO5(KPROMA,KFLEV)
REAL_B :: PSINLA5(KPROMA,KFLEV)
REAL_B :: PCOPHI5(KPROMA,KFLEV)
!     OUTPUT:
REAL_B :: PLON5(KPROMA,KFLEV)
REAL_B :: PLAT5(KPROMA,KFLEV)
REAL_B :: PO5 (KPROMA,KFLEV)
REAL_B :: PQ5 (KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PCOSCO(KPROMA,KFLEV)
REAL_B :: PSINCO(KPROMA,KFLEV)
REAL_B :: PSINLA(KPROMA,KFLEV)
REAL_B :: PCOPHI(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCOSLA5(KPROMA)
REAL_B :: ZXX5(KPROMA)
REAL_B :: ZYY5(KPROMA)
REAL_B :: ZZW5(KPROMA)
REAL_B :: ZZA5(KPROMA)
REAL_B :: ZCOSLR5(KPROMA)
REAL_B :: ZCOSLR(KPROMA)
REAL_B :: ZDECO5(KPROMA)
REAL_B :: Z1ST5(KPROMA)
REAL_B :: Z1ST, Z1STT, ZCA, ZCOSCO, &
          &ZCOSL2, ZCOSLA,  &
          &ZDECO, ZDI, ZEPS, ZFACT,  &
          &ZMU, ZP, ZPCLAP, ZPCLOP, ZPSLAP, ZPSLOP, &
          &ZQ, ZSA, ZSINCO, ZSINCO5, ZSINLA, &
          &ZXX, ZYY,  ZYYY, ZZA,  ZZP, &
          &ZZW, ZZX, ZZY, ZZZ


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

!        POLE STRETCHING, NO POLE TILTING.

  DO JLEV=1,KFLEV

    CALL LARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
     &,PLOCEN,PMUCEN,PCOLON,PSILON &
     &,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5 &
     &,KROT,PLON5,PLAT5,PO5,PQ5 &
     &,ZCOSLR5,ZCOSLA5,ZXX5,ZYY5,ZZW5,ZZA5,ZDECO5,Z1ST5)

    ZCOSLR(:) = _ZERO_

    IF (KROT == 1) THEN
      DO JROF=KSTART,KPROF

        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         &-PSINCO5(JROF,JLEV)*Z1ST5(JROF)*ZDECO5(JROF)*PQ(JROF,JLEV)
        ZDECO=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         &PSINCO5(JROF,JLEV)*Z1ST5(JROF)*PQ(JROF,JLEV)
        Z1ST=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         &PSINCO5(JROF,JLEV)*ZDECO5(JROF)*PQ(JROF,JLEV)
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)&
         &-(PGEMU(JROF)+PSINLA5(JROF,JLEV))&
         &*Z1ST5(JROF)*ZDECO5(JROF)*PQ(JROF,JLEV)
        ZDECO=ZDECO+(PGSQM2(JROF)*ZCOSLR5(JROF) &
         &+(_ONE_+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         &*PCOSCO5(JROF,JLEV)*Z1ST5(JROF))*PO(JROF,JLEV)
        ZCOSLR(JROF)=ZCOSLR(JROF)+ZDECO5(JROF)*PGSQM2(JROF)*PO(JROF,JLEV)
        Z1ST=Z1ST+ZDECO5(JROF)*(_ONE_+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         &*PCOSCO5(JROF,JLEV)*PO(JROF,JLEV)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)&
         &+ZDECO5(JROF)*Z1ST5(JROF)*(_ONE_+PGEMU(JROF)*&
         &PSINLA5(JROF,JLEV))*PO(JROF,JLEV)
        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         &+ZDECO5(JROF)*Z1ST5(JROF)*PCOSCO5(JROF,JLEV)*PGEMU(JROF)&
         &*PO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)-ZDECO5(JROF)*ZDECO5(JROF)*ZDECO
        ZCOSLR(JROF)=ZCOSLR(JROF)-Z1ST5(JROF)*Z1ST5(JROF)*Z1ST
        PO(JROF,JLEV)=_ZERO_
        PQ(JROF,JLEV)=_ZERO_
      ENDDO
    ENDIF

    DO JROF=KSTART,KPROF

      IF (ABS(ZZA5(JROF)) >= SQRT(_HALF_)) THEN
        ZZW = -PLON(JROF,JLEV)/ZZA5(JROF)
        ZXX = ZZW/ZCOSLA5(JROF)
        ZCOSLA = -(ZXX5(JROF)*ZZW/ZCOSLA5(JROF))/ZCOSLA5(JROF)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PCOLON(JROF)*ZXX
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)-PSILON(JROF)*ZXX
      ELSE
        ZZA = PLON(JROF,JLEV)/ZZW5(JROF)
        ZYY = ZZA/ZCOSLA5(JROF)
        ZCOSLA = -(ZYY5(JROF)*ZZA/ZCOSLA5(JROF))/ZCOSLA5(JROF)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PSILON(JROF)*ZYY
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+PCOLON(JROF)*ZYY
      ENDIF

      ZMU=PLAT(JROF,JLEV)/ZCOSLA5(JROF)
        
      PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)+ZMU
      ZCOSLR(JROF)=ZCOSLR(JROF)+ZCOSLA
      PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PCOSCO5(JROF,JLEV)*&
       & ZCOSLR(JROF)/ZCOSLR5(JROF)
      PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+PSINCO5(JROF,JLEV)*&
       & ZCOSLR(JROF)/ZCOSLR5(JROF)
      PLON(JROF,JLEV)=_ZERO_
      PLAT(JROF,JLEV)=_ZERO_

    ENDDO
  ENDDO

ELSEIF(KSTTYP == 1.AND.ABS(PC2M1) >= ZEPS) THEN

!        POLE STRETCHING, NO POLE TILTING.   !!!!! TEMPORARILY SUPPRESSED !!!!

  CALL ABOR1('LARCHEAD:POLE STRETCHING NOT CODED')  

ELSEIF(KSTTYP == 2) THEN

!        POLE STRETCHING AND TILTING. **** AD NOT YET DONE FOR THIS CASE ****

  CALL ABOR1('LARCHEAD:POLE STRETCHING AND TILTING NOT CODED')  

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCHEAD
