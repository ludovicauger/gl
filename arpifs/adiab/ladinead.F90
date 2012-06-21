SUBROUTINE LADINEAD(KSTART,KPROF,KASLB1,KPROMA,KFLDN,KFLDX,KBUF &
                 &,KBUFP,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO &
                 &,PGESLO,PGNORDL,PGNORDM,PINDX,PINDY &
                 &,PSLBUF1,PURL0,PVRL0,PURL,PVRL &
                 &,PUL0,PVL0,PCL0,PUL9,PVL9,PCL9 &
                 &,PURL05,PVRL05,PURL5,PVRL5 &
                 &,PUL05,PVL05,PCL05,PUL95,PVL95,PCL95 &
                 &,PUSI,PVSI,PUSI5,PVSI5 &
                 &,PUT1,PVT1,PSPT1,PUT15,PVT15)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,&
            &NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NDGSAH   ,&
            &NDGENH
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE  ,LMESSP
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NITMP    ,&
            &VMAX1    ,VMAX2    ,LADVF    ,LCORAN   ,LQMHW    ,&
            &LQMHP    ,LSETTLS  ,L2TLFF   ,LELTRA   ,LCUTRA
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,&
            &RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,&
            &RC2M1
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSTABUF  ,NSLWIDE  ,NFLDSLB1 ,NSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF

#ifdef DOC
!**** *LADINEAD* - semi-LAgrangian scheme:   (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).
!                2D Shallow water.

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!**   Interface.
!     ----------
!        *CALL* *LADINEAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          KBUF    - number of buffers.
!          KBUFP   - position of the latitudes in the buffer.
!          PCOLON  - cosinus of the grid-point longitude on the
!                    work sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    work sphere.
!          PGEMU   - sinus of the grid-point geographic latitude.
!          PGSQM2  - cosinus of the grid-point geographic latitude.
!          PGECLO  - cosinus of the grid-point geographic longitude.
!          PGESLO  - sinus of the grid-point geographic longitude.
!          PGNORDL - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PGNORDM - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
! ---------------------------- trajectory variables ----------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PUL05   - Quantity to interpolate at the medium point in the
!                    U-component of the wind equation.
!          PVL05   - Quantity to interpolate at the medium point in the
!                    V-component of the wind equation.
!          PCL05   - Quantity to interpolate at the medium point in the
!                    continuity equation.
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL95   - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUSI5   - Semi-implicit term in the U-equation  ) needed for
!          PVSI5   - Semi-implicit term in the V-equation  ) L2TLFF
!          PUT15   - t+dt U-wind                           )
!          PVT15   - t+dt V-wind                           )
! ------------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          PSLBUF1 - semi-Lagrangian buffers for interpolations.
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PSPT1   - t+dt equivalent height.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PUL0    - Quantity to interpolate at the medium point in the
!                    U-component of the wind equation.
!          PVL0    - Quantity to interpolate at the medium point in the
!                    V-component of the wind equation.
!          PCL0    - Quantity to interpolate at the medium point in the
!                    continuity equation.
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PCL9    - Quantity to interpolate at the origin point in the
!                    continuity equation.
!          PUSI    - Semi-implicit term in the U-equation  ) needed for
!          PVSI    - Semi-implicit term in the V-equation  ) L2TLFF

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    SLADJTR2 -Computes the medium point coordinates then
!     ----------              interpolations at this point. (repeat of
!                             LARMES2, intermediate results saved)
!                   LAINOR2  -Computes the origin point coordinates then
!                             interpolations at this point.
!                   LARMES2AD-Computes the medium point coordinates then
!                             interpolations at this point.
!                   LAINOR2AD-Computes the origin point coordinates then
!                             interpolations at this point.
!                   Called by CPG2LGAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/10/22
!        Modified 98-12-22 by C.Temperton: Cleaning, following LADINE.
!        Modified 99-01-07 by C.Temperton: LCORAN option added.
!        Modified 99-01-15 by C.Temperton: Introduction of SLADJTR2.
!        Modified 99-03-15 by C.Temperton: allow LELTRA for trajectory
!         together with LSETTLS for RHS; fixes for LCUTRA and LMESSP=TRUE.
!        Modified 99-06-23 by C.Temperton: L2TLFF option added.
!        Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                          of 3-D semi-Lagrangian adjoint.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



!     INPUT:
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KBUFP(NDGSAG:NDGENG)
REAL_B,INTENT(IN) ::  PCOLON (KPROMA )
REAL_B,INTENT(IN) ::  PSILON (KPROMA )
REAL_B,INTENT(IN) ::  PGEMU  (KPROMA )
REAL_B,INTENT(IN) ::  PGSQM2 (KPROMA )
REAL_B,INTENT(IN) ::  PGECLO (KPROMA )
REAL_B,INTENT(IN) ::  PGESLO (KPROMA )
REAL_B,INTENT(IN) ::  PGNORDL(KPROMA )
REAL_B,INTENT(IN) ::  PGNORDM(KPROMA )
REAL_B,INTENT(IN) ::  PINDX  (KPROMA )
REAL_B,INTENT(IN) ::  PINDY  (KPROMA )
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5 (KPROMA)
REAL_B,INTENT(IN) ::  PVRL5 (KPROMA)
REAL_B,INTENT(IN) ::  PUL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PCL95 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PUSI5 (KPROMA)
REAL_B,INTENT(IN) ::  PVSI5 (KPROMA)
REAL_B,INTENT(IN) ::  PUT15 (KPROMA)
REAL_B,INTENT(IN) ::  PVT15 (KPROMA)

!     INPUT AND OUTPUT:
REAL_B,INTENT(INOUT) ::  PSLBUF1(KASLB1,NFLDSLB1,NSLB1)
REAL_B,INTENT(INOUT) ::  PUT1  (KPROMA)
REAL_B,INTENT(INOUT) ::  PVT1  (KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1 (KPROMA)
REAL_B,INTENT(INOUT) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PURL  (KPROMA)
REAL_B,INTENT(INOUT) ::  PVRL  (KPROMA)
REAL_B,INTENT(INOUT) ::  PUL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL0  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PVL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PCL9  (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(INOUT) ::  PUSI  (KPROMA)
REAL_B,INTENT(INOUT) ::  PVSI  (KPROMA)

!     LOCAL:

!     trigonometric arrays.

REAL_B :: ZSINCO(KPROMA)
REAL_B :: ZCOSCO(KPROMA)
REAL_B :: ZSINLA(KPROMA)
REAL_B :: ZCOPHI(KPROMA)
REAL_B :: ZP    (KPROMA)
REAL_B :: ZQ    (KPROMA)
REAL_B :: ZR    (KPROMA)
REAL_B :: ZS    (KPROMA)
REAL_B :: ZSINCO5(KPROMA,NITMP)
REAL_B :: ZCOSCO5(KPROMA,NITMP)
REAL_B :: ZSINLA5(KPROMA,NITMP)
REAL_B :: ZCOPHI5(KPROMA,NITMP)
REAL_B :: ZP5    (KPROMA)
REAL_B :: ZQ5    (KPROMA)
REAL_B :: ZR5    (KPROMA,NITMP)
REAL_B :: ZS5    (KPROMA,NITMP)
REAL_B :: ZSINCO6(KPROMA)
REAL_B :: ZCOSCO6(KPROMA)
REAL_B :: ZSINLA6(KPROMA)
REAL_B :: ZCOPHI6(KPROMA)
REAL_B :: ZP6    (KPROMA)
REAL_B :: ZQ6    (KPROMA)
REAL_B :: ZP7    (KPROMA)
REAL_B :: ZQ7    (KPROMA)
REAL_B :: ZSINCO7(KPROMA)
REAL_B :: ZCOSCO7(KPROMA)
REAL_B :: ZSINLA7(KPROMA)
REAL_B :: ZCOPHI7(KPROMA)

!     interpolated quantities arrays.

REAL_B :: ZU0(KPROMA)
REAL_B :: ZV0(KPROMA)
REAL_B :: ZC0(KPROMA)
REAL_B :: ZU9(KPROMA)
REAL_B :: ZV9(KPROMA)
REAL_B :: ZC9(KPROMA)
REAL_B :: ZZUZ9(KPROMA)         ! To allow L2TLFF option
REAL_B :: ZZVZ9(KPROMA)         ! To allow L2TLFF option
REAL_B :: ZU05(KPROMA)
REAL_B :: ZV05(KPROMA)
REAL_B :: ZC05(KPROMA)
REAL_B :: ZU95(KPROMA)
REAL_B :: ZV95(KPROMA)
REAL_B :: ZC95(KPROMA)
REAL_B :: ZU96(KPROMA)
REAL_B :: ZV96(KPROMA)
REAL_B :: ZUF5(KPROMA,NITMP)
REAL_B :: ZVF5(KPROMA,NITMP)
REAL_B :: ZZUZ95(KPROMA)         ! To allow L2TLFF option
REAL_B :: ZZVZ95(KPROMA)         ! To allow L2TLFF option
REAL_B :: ZU97(KPROMA)
REAL_B :: ZV97(KPROMA)
REAL_B :: ZUT15(KPROMA)
REAL_B :: ZVT15(KPROMA)

REAL_B :: ZLON   (KPROMA )
REAL_B :: ZLAT   (KPROMA )
REAL_B :: ZLON5  (KPROMA )
REAL_B :: ZLAT5  (KPROMA )
REAL_B :: ZLON6  (KPROMA )
REAL_B :: ZLAT6  (KPROMA )
REAL_B :: ZLON7  (KPROMA )
REAL_B :: ZLAT7  (KPROMA )
INTEGER_M :: ISTALAT(NDGSAH:NDGENH)

!     LOCAL (TO USE LATER IN COMMON BLOCKS):
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLGLO, JGL, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSETTLS

!     LOCAL REAL SCALARS
REAL_B :: ZCOPH, ZDEPI, ZDSTRET, ZPHI, ZPIS2, ZPP,&
          &ZPP5, ZQQ, ZQQ5, ZSINX, ZUT1, ZVT1,&
          &ZPP95, ZQQ95, ZZUT15, ZZVT15, ZPHI5, ZCOPH5, ZSINX5,&
          &ZPP1, ZQQ1, ZZUT1, ZZVT1, ZPP9, ZQQ9


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDEPI  =_TWO_*RPI
ZPIS2  =_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
IF (LMESSP) THEN
  DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
    IGLGLO=JGL+NFRSTLOFF
    ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
  ENDDO
ELSE
  DO JGL=NDGSAG,NDGENG
    ZLSDEPI(JGL)=REAL(NLOENG(JGL),JPRB)/ZDEPI
  ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  IF( LMESSP )THEN
    ISTALAT(JGL)=NSLOFF(JGL)
  ELSE
    ISTALAT(JGL)=NSTABUF(JGL)
  ENDIF
ENDDO

!     Zero local trig arrays:
ZSINCO(1:KPROMA)=_ZERO_
ZCOSCO(1:KPROMA)=_ZERO_
ZSINLA(1:KPROMA)=_ZERO_
ZCOPHI(1:KPROMA)=_ZERO_
ZP(1:KPROMA)=_ZERO_
ZQ(1:KPROMA)=_ZERO_
ZR(1:KPROMA)=_ZERO_
ZS(1:KPROMA)=_ZERO_
ZLON(1:KPROMA)=_ZERO_
ZLAT(1:KPROMA)=_ZERO_

!     ------------------------------------------------------------------

!              FIRST RERUN TRAJECTORY CALCULATIONS
!              -----------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL SLADJTR2(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH &
           &,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
           &,NULOUT,KBUF,ISTALAT,KBUFP &
           &,NVLAG,NWLAG,NITMP &
           &,LRPLANE,LLSETTLS,LCUTRA,LELTRA &
           &,PURL05,PVRL05,PURL5,PVRL5 &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RDTSA,RDTS62,RDTS22,RTDT &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH)&
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PGNORDL,PGNORDM &
           &,ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5 &
           &,ZR5,ZS5,ZUF5,ZVF5)

ZCOSCO6(KSTART:KPROF)=ZCOSCO5(KSTART:KPROF,NITMP)
ZSINCO6(KSTART:KPROF)=ZSINCO5(KSTART:KPROF,NITMP)
ZSINLA6(KSTART:KPROF)=ZSINLA5(KSTART:KPROF,NITMP)
ZCOPHI6(KSTART:KPROF)=ZCOPHI5(KSTART:KPROF,NITMP)

!     ------------------------------------------------------------------

! Not all the output from LAINOR2 is useful!
! In the 3-d model it will be worth having a special version.

CALL LAINOR2(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,KFLDN,KFLDX &
           &,NDLUN,NDLUX,NDGUN,NDGUX &
           &,KBUF,ISTALAT,KBUFP &
           &,NVLAG,NWLAG &
           &,LRPLANE,LQMHW,LQMHP &
           &,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05 &
           &,PINDX,PINDY &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH)&
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,ZCOSCO6,ZSINCO6,ZSINLA6,ZCOPHI6 &
           &,ZLON5,ZLAT5 &
           &,ZP5,ZQ5 &
           &,ZU95,ZV95,ZC95 &
           &,ZZUZ95,ZZVZ95)

IF (L2TLFF) THEN

  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
    ZUT15(JROF) = PUT15(JROF) + ZPP5*ZU95(JROF) + ZQQ5*ZV95(JROF)
    ZVT15(JROF) = PVT15(JROF) + ZPP5*ZV95(JROF) - ZQQ5*ZU95(JROF)
  ENDDO

  IF (LADVF.AND.LCORAN) THEN

    CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP &
     &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
     &,RA,RPI,ZLON5,ZLAT5,ZU96,ZV96)

    DO JROF=KSTART,KPROF
      ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
      ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
      ZUT15(JROF) = ZUT15(JROF) + ZPP5*ZU96(JROF) + ZQQ5*ZV96(JROF)
      ZVT15(JROF) = ZVT15(JROF) - ZQQ5*ZU96(JROF) + ZPP5*ZV96(JROF)
    ENDDO

  ENDIF

!         * compute new origin point:
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
    ZPP95=ZP5(JROF)
    ZQQ95=ZQ5(JROF)
    ZPP1=PGNORDM(JROF)
    ZQQ1=-PGNORDL(JROF)
!         * new estimate of trajectory wind:
    ZZUT15=_HALF_*(&
     &ZPP1*(ZUT15(JROF)-PUSI5(JROF))+ZQQ1*(ZVT15(JROF)-PVSI5(JROF))&
     &+ZPP95*ZZUZ95(JROF)+ZQQ95*ZZVZ95(JROF))
    ZZVT15=_HALF_*(&
     &-ZQQ1*(ZUT15(JROF)-PUSI5(JROF))+ZPP1*(ZVT15(JROF)-PVSI5(JROF))&
     &-ZQQ95*ZZUZ95(JROF)+ZPP95*ZZVZ95(JROF))
!         * compute new origin point:
    ZPHI5=_HALF_*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
    ZCOPH5=_ONE_-_HALF_*ZPHI5*ZPHI5
    ZSINX5=ZCOPH5*RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)/RA
    ZSINLA7(JROF)=PGEMU(JROF)*(_TWO_*ZCOPH5*ZCOPH5-_ONE_)&
     &-ZZVT15*PGSQM2(JROF)*ZSINX5
    ZCOSCO7(JROF)=PGSQM2(JROF)*(_TWO_*ZCOPH5*ZCOPH5-_ONE_)&
     &+ZZVT15*PGEMU(JROF)*ZSINX5
    ZSINCO7(JROF)=-ZZUT15*ZSINX5
    ZCOPHI7(JROF)=_TWO_*ZCOPH5*ZCOPH5-_ONE_
  ENDDO
!       * compute rotation matrix and Coriolis term at the new origin point.
  CALL LARCHE(KPROMA,KSTART,KPROF,1,NSTTYP,ZDSTRET,RC2M1,RC2P1 &
   &,RPI,ZDEPI,RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO &
   &,PGESLO,ZCOSCO7,ZSINCO7,ZSINLA7,ZCOPHI7,1,ZLON7,ZLAT7,ZP7,ZQ7)
  CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON7,ZLAT7,ZU97,ZV97)

ENDIF

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF LAGRANGIAN TRENDS.
!              ---------------------------------

!*       4.1   MOMENTUM EQUATION.

ZU9(1:KPROMA)=_ZERO_
ZV9(1:KPROMA)=_ZERO_
ZZUZ9(1:KPROMA)=_ZERO_
ZZVZ9(1:KPROMA)=_ZERO_

IF (L2TLFF) THEN 
 
!       * add new estimate of advected Coriolis term:
  DO JROF=KSTART,KPROF
    ZPP5=ZP7(JROF)*PGNORDM(JROF)-ZQ7(JROF)*PGNORDL(JROF)
    ZQQ5=ZQ7(JROF)*PGNORDM(JROF)+ZP7(JROF)*PGNORDL(JROF)
    ZU9(JROF)=ZU9(JROF)+ZPP5*PUT1(JROF)-ZQQ5*PVT1(JROF)
    ZV9(JROF)=ZV9(JROF)+ZQQ5*PUT1(JROF)+ZPP5*PVT1(JROF)
    ZPP=ZU97(JROF)*PUT1(JROF)+ZV97(JROF)*PVT1(JROF)
    ZQQ=ZV97(JROF)*PUT1(JROF)-ZU97(JROF)*PVT1(JROF)
    ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    ZQ(JROF)=ZQ(JROF)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
  ENDDO

!       * compute rotation matrix and Coriolis term at the new origin point.
  CALL LACONEAD(KPROMA,KSTART,KPROF,1,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON7,ZLAT7,ZU97,ZV97,ZLON,ZLAT,ZU9,ZV9)
  CALL LARCHEAD(KPROMA,KSTART,KPROF,1,NSTTYP,ZDSTRET,RC2M1,RC2P1 &
   &,RPI,ZDEPI,RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO &
   &,PGESLO,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,ZCOSCO7,ZSINCO7 &
   &,ZSINLA7,ZCOPHI7,1,ZLON,ZLAT,ZP,ZQ,ZLON7,ZLAT7,ZP7,ZQ7)
  ZU9(1:KPROMA)=_ZERO_
  ZV9(1:KPROMA)=_ZERO_

!         * compute new origin point:
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
    ZPP95=ZP5(JROF)
    ZQQ95=ZQ5(JROF)
    ZPP1=PGNORDM(JROF)
    ZQQ1=-PGNORDL(JROF)
!         * new estimate of trajectory wind:
    ZZUT15=_HALF_*(&
     &ZPP1*(ZUT15(JROF)-PUSI5(JROF))+ZQQ1*(ZVT15(JROF)-PVSI5(JROF))&
     &+ZPP95*ZZUZ95(JROF)+ZQQ95*ZZVZ95(JROF))
    ZZVT15=_HALF_*(&
     &-ZQQ1*(ZUT15(JROF)-PUSI5(JROF))+ZPP1*(ZVT15(JROF)-PVSI5(JROF))&
     &-ZQQ95*ZZUZ95(JROF)+ZPP95*ZZVZ95(JROF))
!         * subtract old estimate of advected Coriolis term:
    ZUT15(JROF)=ZUT15(JROF)-ZPP5*ZU95(JROF)-ZQQ5*ZV95(JROF)
    ZVT15(JROF)=ZVT15(JROF)+ZQQ5*ZU95(JROF)-ZPP5*ZV95(JROF)
!         * compute new origin point:
    ZPHI5=_HALF_*RTDT*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15)/RA
    ZCOPH5=_ONE_-_HALF_*ZPHI5*ZPHI5
    ZSINX5=ZCOPH5*RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)/RA

!         * compute new origin point:
    ZCOPH=4.0_JPRB*ZCOPH5*ZCOPHI(JROF)
    ZZUT1=-ZSINX5*ZSINCO(JROF)
    ZSINX=-ZZUT15*ZSINCO(JROF)
    ZCOPH=ZCOPH+PGSQM2(JROF)*4.0_JPRB*ZCOPH5*ZCOSCO(JROF)
    ZZVT1=PGEMU(JROF)*ZSINX5*ZCOSCO(JROF)
    ZSINX=ZSINX+PGEMU(JROF)*ZZVT15*ZCOSCO(JROF)
    ZCOPH=ZCOPH+PGEMU(JROF)*4.0_JPRB*ZCOPH5*ZSINLA(JROF)
    ZZVT1=ZZVT1-PGSQM2(JROF)*ZSINX5*ZSINLA(JROF)
    ZSINX=ZSINX-PGSQM2(JROF)*ZZVT15*ZSINLA(JROF)
    ZCOPH=ZCOPH+RTDT*(_ONE_-ZPHI5*ZPHI5/6.0_JPRB)*ZSINX/RA
    ZPHI=-RTDT*(ZCOPH5*ZPHI5/3.0_JPRB)*ZSINX/RA
    ZPHI=ZPHI-ZPHI5*ZCOPH
    ZZUT1=ZZUT1+_HALF_*RTDT*ZZUT15*ZPHI/&
     &(RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))
    ZZVT1=ZZVT1+_HALF_*RTDT*ZZVT15*ZPHI/&
     &(RA*SQRT(ZZUT15*ZZUT15+ZZVT15*ZZVT15))
!         * subtract old estimate of advected Coriolis term:
    ZU9(JROF) = ZU9(JROF) -ZPP5*PUT1(JROF) +ZQQ5*PVT1(JROF)
    ZV9(JROF) = ZV9(JROF) -ZQQ5*PUT1(JROF) -ZPP5*PVT1(JROF)
    ZPP = -ZU96(JROF)*PUT1(JROF) -ZV96(JROF)*PVT1(JROF)
    ZQQ = -ZV96(JROF)*PUT1(JROF) +ZU96(JROF)*PVT1(JROF)
!         * new estimate of trajectory wind:
    PUT1(JROF)=PUT1(JROF)+_HALF_*(ZPP1*ZZUT1-ZQQ1*ZZVT1)
    PVT1(JROF)=PVT1(JROF)+_HALF_*(ZQQ1*ZZUT1+ZPP1*ZZVT1)
    PUSI(JROF)=PUSI(JROF)-_HALF_*(ZPP1*ZZUT1-ZQQ1*ZZVT1)
    PVSI(JROF)=PVSI(JROF)-_HALF_*(ZQQ1*ZZUT1+ZPP1*ZZVT1)
    ZPP9=_HALF_*(ZZUZ95(JROF)*ZZUT1+ZZVZ95(JROF)*ZZVT1)
    ZQQ9=_HALF_*(ZZVZ95(JROF)*ZZUT1-ZZUZ95(JROF)*ZZVT1)
    ZZUZ9(JROF)=ZZUZ9(JROF)+_HALF_*(ZPP95*ZZUT1-ZQQ95*ZZVT1)
    ZZVZ9(JROF)=ZZVZ9(JROF)+_HALF_*(ZQQ95*ZZUT1+ZPP95*ZZVT1)
!         * compute new origin point:
    ZP(JROF)=ZP(JROF)+ZPP9
    ZQ(JROF)=ZQ(JROF)+ZQQ9
    ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    ZQ(JROF)=ZQ(JROF)-PGNORDL(JROF)*ZPP+PGNORDM(JROF)*ZQQ
  ENDDO

  ZSINCO(1:KPROMA)=_ZERO_
  ZCOSCO(1:KPROMA)=_ZERO_
  ZSINLA(1:KPROMA)=_ZERO_
  ZCOPHI(1:KPROMA)=_ZERO_

ENDIF

IF (LADVF.AND.LCORAN) THEN     !! LRPLANE version not done !!
!     First run LACONE on trajectory values: (=> ZU96,ZV96)
  CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON5,ZLAT5,ZU96,ZV96)
  DO JROF=KSTART,KPROF
    ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
    ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
    ZU9(JROF)=ZU9(JROF)+ZPP5*PUT1(JROF)-ZQQ5*PVT1(JROF)
    ZV9(JROF)=ZV9(JROF)+ZQQ5*PUT1(JROF)+ZPP5*PVT1(JROF)
    ZPP=ZU96(JROF)*PUT1(JROF)+ZV96(JROF)*PVT1(JROF)
    ZQQ=ZV96(JROF)*PUT1(JROF)-ZU96(JROF)*PVT1(JROF)
    ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
    ZQ(JROF)=ZQ(JROF)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
  ENDDO
!       N.B. ZU95 and ZV95 are not altered by LACONEAD:
  CALL LACONEAD(KPROMA,KSTART,KPROF,1,NSTTYP &
   &,ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN &
   &,RA,RPI,ZLON5,ZLAT5,ZU95,ZV95,ZLON,ZLAT,ZU9,ZV9)
  ZU9(1:KPROMA)=_ZERO_
  ZV9(1:KPROMA)=_ZERO_
ENDIF

DO JROF=KSTART,KPROF
  ZPP5=ZP5(JROF)*PGNORDM(JROF)-ZQ5(JROF)*PGNORDL(JROF)
  ZQQ5=ZQ5(JROF)*PGNORDM(JROF)+ZP5(JROF)*PGNORDL(JROF)
  ZU9(JROF)=ZU9(JROF)+ZPP5*PUT1(JROF)-ZQQ5*PVT1(JROF)
  ZV9(JROF)=ZV9(JROF)+ZQQ5*PUT1(JROF)+ZPP5*PVT1(JROF)
  ZPP=ZU95(JROF)*PUT1(JROF)+ZV95(JROF)*PVT1(JROF)
  ZQQ=ZV95(JROF)*PUT1(JROF)-ZU95(JROF)*PVT1(JROF)
  ZP(JROF)=ZP(JROF)+PGNORDM(JROF)*ZPP+PGNORDL(JROF)*ZQQ
  ZQ(JROF)=ZQ(JROF)+PGNORDM(JROF)*ZQQ-PGNORDL(JROF)*ZPP
ENDDO

!*       4.2   CONTINUITY EQUATION.

IF (NVLAG == 1) THEN
  DO JROF=KSTART,KPROF
    ZC0(JROF)=PSPT1(JROF)
    ZC9(JROF)=PSPT1(JROF)
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
    ZC9(JROF)=PSPT1(JROF)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------
!     Restore:
ZCOSCO6(KSTART:KPROF)=ZCOSCO5(KSTART:KPROF,NITMP)
ZSINCO6(KSTART:KPROF)=ZSINCO5(KSTART:KPROF,NITMP)
ZSINLA6(KSTART:KPROF)=ZSINLA5(KSTART:KPROF,NITMP)
ZCOPHI6(KSTART:KPROF)=ZCOPHI5(KSTART:KPROF,NITMP)

CALL LAINOR2AD(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,KFLDN &
           &,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
           &,KBUF,ISTALAT,KBUFP &
           &,NVLAG,NWLAG &
           &,LRPLANE,NFLDSLB1,NSLB1,PSLBUF1 &
           &,PUL9,PVL9,PCL9,PUL0,PVL0,PCL0 &
           &,PUL95,PVL95,PCL95,PUL05,PVL05,PCL05 &
           &,PINDX,PINDY &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH)&
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI &
           &,ZCOSCO6,ZSINCO6,ZSINLA6,ZCOPHI6 &
           &,ZLON,ZLAT &
           &,ZP,ZQ &
           &,ZU9,ZV9,ZC9 &
           &,ZLON5,ZLAT5 &
           &,ZP5,ZQ5 &
           &,ZU95,ZV95,ZC95 &
           &,ZZUZ9,ZZVZ9)
!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL LARMES2AD(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH &
           &,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
           &,NULOUT,KBUF,ISTALAT,KBUFP &
           &,NVLAG,NWLAG,NITMP &
           &,LRPLANE,LLSETTLS,LCUTRA,LELTRA &
           &,NFLDSLB1,NSLB1,PSLBUF1 &
           &,PURL0,PVRL0,PURL,PVRL,PCL0 &
           &,PURL05,PVRL05,PURL5,PVRL5,PCL05 &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RDTSA,RDTS62,RDTS22,RTDT &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH)&
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PGNORDL,PGNORDM &
           &,ZLON,ZLAT &
           &,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI &
           &,ZR,ZS,ZC0 &
           &,ZLON5,ZLAT5 &
           &,ZCOSCO5,ZSINCO5,ZSINLA5,ZCOPHI5 &
           &,ZR5,ZS5,ZUF5,ZVF5,ZC05)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LADINEAD
