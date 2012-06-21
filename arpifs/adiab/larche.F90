SUBROUTINE LARCHE(KPROMA,KSTART,KPROF,KFLEV &
                 &,KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI &
                 &,PLOCEN,PMUCEN,PCOLON,PSILON &
                 &,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PCOSCO,PSINCO,PSINLA,PCOPHI &
                 &,KROT,PLON,PLAT,PO,PQ)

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
!                      ,PCOSCO,PSINCO,PSINLA,PCOPHI
!                      ,KROT,PLON,PLAT,PO,PQ)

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
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographic longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographic latitude.
!          PCOPHI  - cosinus of the geographic angle between the
!                    interpolation point and the grid-point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.

!        OUTPUT:
!          PLON    - longitude of the interpolation point in the
!                    work sphere.
!          PLAT    - latitude of the interpolation point in the
!                    work sphere.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.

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
!        J. HAGUE : JANUARY  2003.   MASS Vector Functions       
!        D.SALMOND : JUNE  2003.    Remove vdiv for adjoint test
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMJFH, ONLY : N_VMASS

IMPLICIT NONE

!     ------------------------------------------------------------------

! * INPUT:
INTEGER_M,INTENT(IN)   :: KPROMA
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFLEV
INTEGER_M,INTENT(IN)   :: KSTTYP
REAL_B,INTENT(IN)      :: PDSTRET
REAL_B,INTENT(IN)      :: PC2M1
REAL_B,INTENT(IN)      :: PC2P1
REAL_B,INTENT(IN)      :: PI
REAL_B,INTENT(IN)      :: PDEPI
REAL_B,INTENT(IN)      :: PLOCEN
REAL_B,INTENT(IN)      :: PMUCEN
REAL_B,INTENT(IN)      :: PCOLON(KPROMA)
REAL_B,INTENT(IN)      :: PSILON(KPROMA)
REAL_B,INTENT(IN)      :: PGEMU (KPROMA)
REAL_B,INTENT(IN)      :: PGSQM2(KPROMA)
REAL_B,INTENT(IN)      :: PGECLO(KPROMA)
REAL_B,INTENT(IN)      :: PGESLO(KPROMA)
REAL_B,INTENT(IN)      :: PCOSCO(KPROMA,KFLEV)
REAL_B,INTENT(IN)      :: PSINCO(KPROMA,KFLEV)
REAL_B,INTENT(IN)      :: PSINLA(KPROMA,KFLEV)
REAL_B,INTENT(IN)      :: PCOPHI(KPROMA,KFLEV)
INTEGER_M,INTENT(IN)   :: KROT

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PLON(KPROMA,KFLEV)
REAL_B,INTENT(OUT)     :: PLAT(KPROMA,KFLEV)
REAL_B,INTENT(OUT)     :: PO  (KPROMA,KFLEV)
REAL_B,INTENT(OUT)     :: PQ  (KPROMA,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS for VMASS:
REAL_B :: ZTMP1(KPROMA+N_VMASS)
REAL_B :: ZTMP2(KPROMA+N_VMASS)
REAL_B :: ZTMP3(KPROMA+N_VMASS)
REAL_B :: ZTMP4(KPROMA+N_VMASS)
REAL_B :: ZTMP5(KPROMA+N_VMASS)
REAL_B :: ZTMP6(KPROMA+N_VMASS)
REAL_B :: ZTMP7(KPROMA+N_VMASS)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF, ILEN

! * LOCAL REAL SCALARS:
REAL_B :: Z1ST, Z1STT, ZCA, ZCOSCO, ZCOSL2, ZCOSLA,&
          &ZCOSLR, ZDECO, ZDI, ZEPS, ZFACT, ZMU, ZP, &
          &ZPCLAP, ZPCLOP, ZPSLAP, ZPSLOP, ZQ, ZSA, &
          &ZSINCO, ZSINLA, ZXX, ZYY, ZYYY, ZZP, ZZW, &
          &ZZX, ZZY, ZZZ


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

  IF(N_VMASS <= 0) THEN

!   ---- Not using MASS library vector routines

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PCOSCO(JROF,JLEV)*PCOSCO(JROF,JLEV)&
         &+PSINCO(JROF,JLEV)*PSINCO(JROF,JLEV))
        ZCOSLR=MAX(ZEPS,ZCOSLR)
        ZFACT = PDSTRET/(PC2P1-PC2M1*PSINLA(JROF,JLEV))
        ZCOSCO= PCOSCO(JROF,JLEV)*ZFACT
        ZSINCO= PSINCO(JROF,JLEV)*ZFACT
        ZCOSLA= ZCOSLR*ZFACT
        ZSINLA= (PC2P1*PSINLA(JROF,JLEV)-PC2M1)/(PC2P1-PC2M1*PSINLA(JROF,JLEV))
        ZXX   = PCOLON(JROF)*ZCOSCO-PSILON(JROF)*ZSINCO
        ZYY   = PSILON(JROF)*ZCOSCO+PCOLON(JROF)*ZSINCO
        ZMU   = MAX(-_ONE_,MIN(_ONE_,ZSINLA))
        ZZW   = MAX(-_ONE_,MIN(_ONE_,ZXX/ZCOSLA))
        PLAT(JROF,JLEV)=ASIN(ZMU)
        PLON(JROF,JLEV)=MOD(PI+SIGN(_ONE_,ZYY)*(ACOS(ZZW)-PI),PDEPI)
        IF (KROT == 1) THEN
          ZDECO =_ONE_/(_ONE_+PCOPHI(JROF,JLEV))
          Z1ST  =_ONE_/ZCOSLR
          PO(JROF,JLEV)=(PGSQM2(JROF)*ZCOSLR &
           &+(_ONE_+PGEMU(JROF)*PSINLA(JROF,JLEV))&
           &*PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
          PQ(JROF,JLEV)=-(PGEMU(JROF)+PSINLA(JROF,JLEV))&
           &*(PSINCO(JROF,JLEV)*Z1ST)*ZDECO
        ENDIF
      ENDDO
    ENDDO

  ELSE

!   ---- Using MASS library vector routines

    ILEN=KPROF-KSTART+N_VMASS-MOD(KPROF-KSTART,N_VMASS)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZTMP1(JROF-KSTART+1)=PC2P1-PC2M1*PSINLA(JROF,JLEV)
      ENDDO

      IF(KPROF-KSTART+1 /= ILEN) THEN
         ZTMP1(KPROF+1:ILEN)=_HALF_
      ENDIF
      CALL VREC(ZTMP2,ZTMP1,ILEN)

      DO JROF=KSTART,KPROF
        ZCOSLR=SQRT(PCOSCO(JROF,JLEV)*PCOSCO(JROF,JLEV)&
         &+PSINCO(JROF,JLEV)*PSINCO(JROF,JLEV))
        ZCOSLR=MAX(ZEPS,ZCOSLR)
        ZFACT = PDSTRET*ZTMP2(JROF-KSTART+1)
        ZCOSCO= PCOSCO(JROF,JLEV)*ZFACT
        ZSINCO= PSINCO(JROF,JLEV)*ZFACT
        ZCOSLA= ZCOSLR*ZFACT
        ZSINLA= (PC2P1*PSINLA(JROF,JLEV)-PC2M1)*ZTMP2(JROF-KSTART+1)
        ZXX   = PCOLON(JROF)*ZCOSCO-PSILON(JROF)*ZSINCO
        ZYY   = PSILON(JROF)*ZCOSCO+PCOLON(JROF)*ZSINCO
        PLON(JROF,JLEV)=SIGN(_ONE_,ZYY)
        ZTMP2(JROF-KSTART+1)   =ZSINLA 
        ZTMP7(JROF-KSTART+1)  = ZXX/ZCOSLA
! Note: replacing ZXX/ZCOSLA by vdiv not good for adjoint test
        IF(KROT == 1) THEN
           ZTMP4(JROF-KSTART+1) = _ONE_+PCOPHI(JROF,JLEV)
           ZTMP5(JROF-KSTART+1) = ZCOSLR
        ENDIF
      ENDDO

      IF(KPROF-KSTART+1 /= ILEN) THEN
        ZTMP2(KPROF+1:ILEN)=_HALF_
        ZTMP7(KPROF+1:ILEN)=_HALF_
      ENDIF

      CALL JFH_VIF2(ZTMP2,KSTART-KPROF+1)
      CALL VASIN(ZTMP6,ZTMP2,ILEN)
      CALL JFH_VIF2(ZTMP7,ILEN)
      CALL VACOS(ZTMP1,ZTMP7,ILEN)

      DO JROF=KSTART,KPROF
        PLAT(JROF,JLEV)=ZTMP6(JROF-KSTART+1)
        PLON(JROF,JLEV)=PI+PLON(JROF,JLEV)*(ZTMP1(JROF-KSTART+1)-PI)
      ENDDO

      CALL JFH_VMOD(PLON(KSTART,JLEV),PDEPI,KPROF-KSTART+1)

      IF (KROT == 1) THEN

        IF(KPROF-KSTART+1 /= ILEN) THEN
          ZTMP4(KPROF+1:ILEN)=_HALF_
          ZTMP5(KPROF+1:ILEN)=_HALF_
        ENDIF
        CALL VREC(ZTMP1,ZTMP4,ILEN)
        CALL VREC(ZTMP2,ZTMP5,ILEN)

        DO JROF=KSTART,KPROF
          ZCOSLR=ZTMP5(JROF-KSTART+1)
          ZDECO =ZTMP1(JROF-KSTART+1)
          Z1ST  =ZTMP2(JROF-KSTART+1)
          PO(JROF,JLEV)=(PGSQM2(JROF)*ZCOSLR &
           &+(_ONE_+PGEMU(JROF)*PSINLA(JROF,JLEV))&
           &*PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
          PQ(JROF,JLEV)=-(PGEMU(JROF)+PSINLA(JROF,JLEV))&
           &*(PSINCO(JROF,JLEV)*Z1ST)*ZDECO

        ENDDO
      ENDIF
    ENDDO
  ENDIF !End using MASS library vector routines


ELSEIF(KSTTYP == 2) THEN

!        POLE STRETCHING AND TILTING.

  ZPSLAP = PMUCEN
  ZPCLAP = SQRT(_ONE_-PMUCEN*PMUCEN)
  ZPSLOP = SIN(PLOCEN)
  ZPCLOP = COS(PLOCEN)

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ZZY   = PGESLO(JROF)*PCOSCO(JROF,JLEV)+PGECLO(JROF)*PSINCO(JROF,JLEV)
      ZZX   = PGECLO(JROF)*PCOSCO(JROF,JLEV)-PGESLO(JROF)*PSINCO(JROF,JLEV)
      ZCOSL2= ZZY*ZZY+ZZX*ZZX
      ZCOSLR= SQRT(ZCOSL2)
      ZCOSLR= MAX(ZEPS,ZCOSLR)
      ZZZ   = ZZX*ZPCLOP+ZPSLOP*ZZY
      ZZP   = ZPSLAP*PSINLA(JROF,JLEV)+ZPCLAP*ZZZ
      ZDI= _ONE_/(PC2P1-PC2M1*ZZP)
      ZYY   = PDSTRET*ZDI*(-ZPCLOP*ZZY+ZPSLOP*ZZX)
      ZXX   = PDSTRET*ZDI*(ZPCLAP*PSINLA(JROF,JLEV)-ZPSLAP*ZZZ)
      ZYYY=ZYY
      ZCOSLA= SQRT(ZXX*ZXX+ZYY*ZYY)
      ZCOSLA= MAX(ZEPS,ZCOSLA)
      ZSINLA=-(PC2M1-PC2P1*ZZP)*ZDI
      ZMU   = MAX(-_ONE_,MIN(_ONE_,ZSINLA))
      ZZW   = MAX(-_ONE_,MIN(_ONE_,ZXX/ZCOSLA))

      PLAT(JROF,JLEV)=ASIN(ZMU)
      PLON(JROF,JLEV)=MOD(PI+SIGN(_ONE_,ZYY)*(ACOS(ZZW)-PI),PDEPI)

      IF (KROT == 1) THEN

        ZDECO =_ONE_/(_ONE_+PCOPHI(JROF,JLEV))
        Z1ST  =_ONE_/ZCOSLR
        Z1STT =Z1ST/ZCOSLA

        ZP = (PGSQM2(JROF)*ZCOSLR &
         &+(_ONE_+PGEMU(JROF)*PSINLA(JROF,JLEV))&
         &*PCOSCO(JROF,JLEV)*Z1ST )*ZDECO
        ZQ =-(PGEMU(JROF)+PSINLA(JROF,JLEV))*(PSINCO(JROF,JLEV)*Z1ST )*ZDECO
        ZCA=PDSTRET*ZDI*(ZPSLAP*ZCOSL2-ZPCLAP*PSINLA(JROF,JLEV)*ZZZ)*Z1STT
        ZSA=-ZYYY*ZPCLAP*Z1STT
        PO(JROF,JLEV)=ZP*ZCA+ZQ*ZSA
        PQ(JROF,JLEV)=ZQ*ZCA-ZP*ZSA


      ENDIF
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE LARCHE

