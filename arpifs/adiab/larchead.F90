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
REAL_B :: Z1ST, Z1ST5, Z1STT, ZCA, ZCOSCO, ZCOSCO5,&
          &ZCOSL2, ZCOSLA, ZCOSLA5, ZCOSLR, ZCOSLR5, &
          &ZDECO, ZDECO5, ZDI, ZEPS, ZFACT, ZFACT5, &
          &ZMU, ZMU5, ZP, ZPCLAP, ZPCLOP, ZPSLAP, ZPSLOP, &
          &ZQ, ZSA, ZSINCO, ZSINCO5, ZSINLA, ZSINLA5, &
          &ZXX, ZXX5, ZYY, ZYY5, ZYYY, ZZA, ZZA5, ZZP, &
          &ZZW, ZZW5, ZZX, ZZY, ZZZ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL1, LL2, LL3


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

IF(KSTTYP == 1) THEN

!        POLE STRETCHING, NO POLE TILTING.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      LL1=.TRUE.
      LL2=.TRUE.
      LL3=.TRUE.

      ZCOSLR5=SQRT(PCOSCO5(JROF,JLEV)*PCOSCO5(JROF,JLEV)&
       &+PSINCO5(JROF,JLEV)*PSINCO5(JROF,JLEV))
      IF (ZCOSLR5 <= ZEPS) THEN
        ZCOSLR5=ZEPS
        LL1=.FALSE.
      ENDIF
      ZFACT5 = PDSTRET/(PC2P1-PC2M1*PSINLA5(JROF,JLEV))
      ZCOSCO5= PCOSCO5(JROF,JLEV)*ZFACT5
      ZSINCO5= PSINCO5(JROF,JLEV)*ZFACT5
      ZCOSLA5= ZCOSLR5*ZFACT5
      ZSINLA5= (PC2P1*PSINLA5(JROF,JLEV)-PC2M1)&
       &/(PC2P1-PC2M1*PSINLA5(JROF,JLEV))
      ZXX5  = PCOLON(JROF)*ZCOSCO5-PSILON(JROF)*ZSINCO5
      ZYY5  = PSILON(JROF)*ZCOSCO5+PCOLON(JROF)*ZSINCO5
      IF (ZSINLA5 >= _ONE_) THEN
        ZMU5=_ONE_
        LL2=.FALSE.
      ELSEIF (ZSINLA5 <= -_ONE_) THEN
        ZMU5=-_ONE_
        LL2=.FALSE.
      ELSE
        ZMU5=ZSINLA5
      ENDIF
      ZZW5  = ZXX5/ZCOSLA5
      IF (ZZW5 >= _ONE_) THEN
        ZZW5 = _ONE_
        LL3  = .FALSE.
      ELSEIF (ZZW5 <= -_ONE_) THEN
        ZZW5 = -_ONE_
        LL3  = .FALSE.
      ENDIF
      ZZA5  = ZYY5/ZCOSLA5
      IF (ZZA5 >= _ONE_) THEN
        ZZA5 = _ONE_
        LL3  = .FALSE.
      ELSEIF (ZZA5 <= -_ONE_) THEN
        ZZA5 = -_ONE_
        LL3  = .FALSE.
      ENDIF
      PLAT5(JROF,JLEV)=ASIN(ZMU5)
      PLON5(JROF,JLEV)=MOD(PI+SIGN(_ONE_,ZYY5)*(ACOS(ZZW5)-PI),PDEPI)

      ZCOSLR=_ZERO_

      IF (KROT == 1) THEN

        ZDECO5=_ONE_/(_ONE_+PCOPHI5(JROF,JLEV))
        Z1ST5 =_ONE_/ZCOSLR5

        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         &-PSINCO5(JROF,JLEV)*Z1ST5*ZDECO5*PQ(JROF,JLEV)
        ZDECO=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         &PSINCO5(JROF,JLEV)*Z1ST5*PQ(JROF,JLEV)
        Z1ST=-(PGEMU(JROF)+PSINLA5(JROF,JLEV))*&
         &PSINCO5(JROF,JLEV)*ZDECO5*PQ(JROF,JLEV)
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)&
         &-(PGEMU(JROF)+PSINLA5(JROF,JLEV))&
         &*Z1ST5*ZDECO5*PQ(JROF,JLEV)
        ZDECO=ZDECO+(PGSQM2(JROF)*ZCOSLR5 &
         &+(_ONE_+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         &*PCOSCO5(JROF,JLEV)*Z1ST5)*PO(JROF,JLEV)
        ZCOSLR=ZCOSLR+ZDECO5*PGSQM2(JROF)*PO(JROF,JLEV)
        Z1ST=Z1ST+ZDECO5*(_ONE_+PGEMU(JROF)*PSINLA5(JROF,JLEV))&
         &*PCOSCO5(JROF,JLEV)*PO(JROF,JLEV)
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)&
         &+ZDECO5*Z1ST5*(_ONE_+PGEMU(JROF)*&
         &PSINLA5(JROF,JLEV))*PO(JROF,JLEV)
        PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)&
         &+ZDECO5*Z1ST5*PCOSCO5(JROF,JLEV)*PGEMU(JROF)&
         &*PO(JROF,JLEV)
        PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)-ZDECO5*ZDECO5*ZDECO
        ZCOSLR=ZCOSLR-Z1ST5*Z1ST5*Z1ST
        PO(JROF,JLEV)=_ZERO_
        PQ(JROF,JLEV)=_ZERO_

      ENDIF

      ZMU=PLAT(JROF,JLEV)/ZCOSLR5
      IF (ABS(ZZA5) > SQRT(_HALF_)) THEN
        ZZW=-PLON(JROF,JLEV)/ZZA5
        ZZA=_ZERO_
      ELSE
        ZZA=PLON(JROF,JLEV)/ZZW5
        ZZW=_ZERO_
      ENDIF

      ZSINLA = _ZERO_
      IF (LL2) THEN
        ZSINLA = ZMU
      ENDIF
      ZXX = _ZERO_
      ZYY = _ZERO_
      IF (LL3) THEN
        ZXX = ZZW/ZCOSLA5
        ZYY = ZZA/ZCOSLA5
      ENDIF
      ZCOSLA = -(ZXX5*ZZW+ZYY5*ZZA)/(ZCOSLA5*ZCOSLA5)
      ZCOSCO= PCOLON(JROF)*ZXX+PSILON(JROF)*ZYY
      ZSINCO= PCOLON(JROF)*ZYY-PSILON(JROF)*ZXX
      PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)+PC2P1*ZSINLA &
       &/(PC2P1-PC2M1*PSINLA5(JROF,JLEV))&
       &+ (PC2P1*PSINLA5(JROF,JLEV)-PC2M1)*PC2M1*ZSINLA &
       &/((PC2P1-PC2M1*PSINLA5(JROF,JLEV))**2)
      ZCOSLR=ZCOSLR+ZFACT5*ZCOSLA
      ZFACT=ZCOSLR5*ZCOSLA
      PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+ZFACT5*ZCOSCO
      PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+ZFACT5*ZSINCO
      ZFACT=ZFACT+PCOSCO5(JROF,JLEV)*ZCOSCO+PSINCO5(JROF,JLEV)*ZSINCO
      PSINLA(JROF,JLEV)=PSINLA(JROF,JLEV)+PDSTRET*PC2M1*ZFACT/&
       &((PC2P1-PC2M1*PSINLA5(JROF,JLEV))**2)
      IF (LL1) THEN
        PCOSCO(JROF,JLEV)=PCOSCO(JROF,JLEV)+PCOSCO5(JROF,JLEV)*ZCOSLR/ZCOSLR5
        PSINCO(JROF,JLEV)=PSINCO(JROF,JLEV)+PSINCO5(JROF,JLEV)*ZCOSLR/ZCOSLR5
      ENDIF
      PLON(JROF,JLEV)=_ZERO_
      PLAT(JROF,JLEV)=_ZERO_

    ENDDO
  ENDDO


ELSEIF(KSTTYP == 2) THEN

!        POLE STRETCHING AND TILTING. **** AD NOT YET DONE FOR THIS CASE ****

! ZPSLAP = PMUCEN
! ZPCLAP = SQRT(_ONE_-PMUCEN*PMUCEN)
! ZPSLOP = SIN(PLOCEN)
! ZPCLOP = COS(PLOCEN)

! DO JLEV=1,KFLEV
!   DO JROF=KSTART,KPROF

!     ZZY   = PGESLO(JROF)*PCOSCO(JROF,JLEV)+PGECLO(JROF)*PSINCO(JROF,JLEV)
!     ZZX   = PGECLO(JROF)*PCOSCO(JROF,JLEV)-PGESLO(JROF)*PSINCO(JROF,JLEV)
!     ZCOSL2= ZZY*ZZY+ZZX*ZZX
!     ZCOSLR= SQRT(ZCOSL2)
!     ZCOSLR= MAX(ZEPS,ZCOSLR)
!     ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
!     ZZP   = ZPSLAP*PSINLA(JROF,JLEV)+ZPCLAP*ZZZ
!     ZDI= _ONE_/(PC2P1-PC2M1*ZZP)
!     ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
!     ZXX   = PDSTRET*ZDI*(ZPCLAP*PSINLA(JROF,JLEV)-ZPSLAP*ZZZ)
!     ZYYY=ZYY
!     ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
!     ZCOSLA= MAX(ZEPS,ZCOSLA)
!     ZSINLA=-(PC2M1-PC2P1*ZZP)*ZDI
!     ZMU   = MAX(-_ONE_,MIN(_ONE_,ZSINLA))
!     ZZW   = MAX(-_ONE_,MIN(_ONE_,ZXX/ZCOSLA))

!     PLAT(JROF,JLEV)=ASIN(ZMU)
!     PLON(JROF,JLEV)=MOD(PI+SIGN(_ONE_,ZYY)*(ACOS(ZZW)-PI),PDEPI)

!     IF (KROT == 1) THEN

!       ZDECO =_ONE_/(_ONE_+PCOPHI(JROF,JLEV))
!       Z1ST  =_ONE_/ZCOSLR
!       Z1STT =Z1ST/ZCOSLA

!       ZP = (PGSQM2(JROF)*ZCOSLR &
!        &+(_ONE_+PGEMU(JROF)*PSINLA(JROF,JLEV))&
!        &*PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
!       ZQ =-(PGEMU(JROF)+PSINLA(JROF,JLEV))*(PSINCO(JROF,JLEV)*Z1ST )*ZDECO
!       ZCA=PDSTRET*ZDI*(ZPSLAP*ZCOSL2-ZPCLAP*PSINLA(JROF,JLEV)*ZZZ)*Z1STT
!       ZSA=-ZYYY*ZPCLAP*Z1STT
!       PO(JROF,JLEV)=ZP*ZCA+ZQ*ZSA
!       PQ(JROF,JLEV)=ZQ*ZCA-ZP*ZSA


!     ENDIF
!   ENDDO
! ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LARCHEAD



