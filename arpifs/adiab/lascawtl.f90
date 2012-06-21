!ocl list_copy(32,IADDR)
!ocl list_copy(32,PLSDEPI)
!ocl list_copy(32,PLATI)
!ocl list_copy(32,PIPI0)
!ocl list_copy(32,PIPI1)
!ocl list_copy(32,PIPI2)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
!!!ocl list_copy(32,NSLEXT)
SUBROUTINE LASCAWTL(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX &
                 &,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,KHVI &
                 &,P4JP,PIS2,PLSDEPI,PLATI &
                 &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV &
                 &,PLON5,PLAT5,PLEV5 &
                 &,PVETAF,PVETAH,KVAUTF,KVAUTN &
                 &,PVCUICO,KRLEVX,PVRLEVX &
                 &,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW &
                 &,PDLAT5,PCLA5,PDLO5,PDVER5,PVINTW5 &
                 &,PVDERW,PHVW)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF

#ifdef DOC
!**** *LASCAWTL - semi-LAgrangian scheme:   (tangent-linear version)
!                 Storage of Coordinates And Weights.

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.

!**   Interface.
!     ----------
!        *CALL* *LASCAWTL(.........)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMB arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!          KHVI    - 1/0: filling weights arrays PVDERW and PHVW is
!                    necessary/not necessary.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
!          PLON    - Interpolation point longitude on the work sphere.
!          PLAT    - Interpolation point latitude on the work sphere.
!          PLEV    - vertical coordinate of the interpolation point.
! ---------------------- trajectory variables ------------------------
!          PLON5   - Interpolation point longitude on the work sphere.
!          PLAT5   - Interpolation point latitude on the work sphere.
!          PLEV5   - vertical coordinate of the interpolation point.
! --------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - FLOAT(KRLEVX).

!        OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
! ---------------------- trajectory variables ------------------------
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
! --------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    Hermite interpolations or 12 points interpolations.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations (LAIVRE).
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights
! ---------------------- trajectory variables ------------------------
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights
! --------------------------------------------------------------------
!          PVDERW  - weights to compute vertical derivatives necessary for
!                    Hermite cubic vertical interpolation.
!          PHVW    - Hermite vertical cubic interpolation weights.
!          PIL     - needed for cubic Hermite interpolations.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINTL.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton, ECMWF

!     Modifications.
!     --------------
!        Original : 98/06/12.
!        Modified 98-12-16 by C.Temperton: Cleaning, following LASCAW.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMB
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KWIS
INTEGER_M,INTENT(IN) ::  KHOR
INTEGER_M,INTENT(IN) ::  KHVI
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLON(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PLAT(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PLEV(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PLON5(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PLAT5(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PLEV5(KPROMB,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
INTEGER_M,INTENT(IN) ::  KRLEVX
REAL_B,INTENT(IN) ::  PVRLEVX

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(OUT) ::  PCLA (KPROMB,KFLEV,2:4)
REAL_B,INTENT(OUT) ::  PDLO (KPROMB,KFLEV,0:3)
REAL_B,INTENT(OUT) ::  PDLAT5(KPROMB,KFLEV)
REAL_B,INTENT(OUT) ::  PCLA5 (KPROMB,KFLEV,2:4)
REAL_B,INTENT(OUT) ::  PDLO5 (KPROMB,KFLEV,0:3)
INTEGER_M,INTENT(OUT) ::  KL0 (KPROMB,KFLEV,0:3)
INTEGER_M,INTENT(OUT) ::  KLH0(KPROMB,KFLEV,0:3)
INTEGER_M,INTENT(OUT) ::  KLEV(KPROMB,KFLEV)
REAL_B,INTENT(OUT) ::  PDVER(KPROMB,KFLEV)
REAL_B,INTENT(OUT) ::  PVINTW(KPROMB,KFLEV,2:4)
REAL_B,INTENT(OUT) ::  PDVER5(KPROMB,KFLEV)
REAL_B,INTENT(OUT) ::  PVINTW5(KPROMB,KFLEV,2:4)
REAL_B,INTENT(OUT) ::  PVDERW(KPROMB,KFLEV,2*KHVI,2*KHVI)
REAL_B,INTENT(OUT) ::  PHVW(KPROMB,KFLEV,4*KHVI)

!     LOCAL:
INTEGER_M :: IADDR(KGLN:KGLX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLVM2, ILA, ILEV, ILEVM1, ILEVP1, ILEVV,&
             &ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JLEV, &
             &JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD,&
          &ZDEN1, ZDEN2, ZDVER, ZFAC, ZLO, ZLO1, ZLO2, &
          &ZLO3, ZNUM

!     LOCAL REAL FUNCTIONS
REAL_B :: FHLO1
REAL_B :: FHLO2
REAL_B :: FHLO3
REAL_B :: FHLO4



!     FUNCTIONS:
FHLO1(PD)= (_ONE_-PD)*(_ONE_-PD)*(_ONE_+_TWO_*PD)
FHLO2(PD)= PD*PD*(3._JPRB-_TWO_*PD)
FHLO3(PD)= PD*(_ONE_-PD)*(_ONE_-PD)
FHLO4(PD)=-PD*PD*(_ONE_-PD)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

DO JLAT=KGLN,KGLX
  IF (LMESSP) THEN
    IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
  ELSE
    IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*((KFLDX-KFLDN+1)*(KBUFP(JLAT)-1)-KFLDN)
  ENDIF
ENDDO

IFLVM2=KFLEV-2

!*       1.    3D MODEL.
!              ---------

! **************** TL not done yet ***************

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)

      ILEV  =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEV+2)) > _ZERO_) ILEV=ILEV+1

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEV+1))/&
       &(PVETAF(ILEV+2)-PVETAF(ILEV+1))

      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)

      ILEVV =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations only 4 points cubic
!              interpolations are used.

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

      PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
      PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
      PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO
    DO JROF=KSTART,KPROF
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-PVETAF(ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*PVCUICO(2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*PVCUICO(3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *PVCUICO(4,ILEVV)
      ELSE
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
      ENDIF
    ENDDO
  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV

    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

      PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
      PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
      PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      ZDVER=PDVER(JROF,JLEV)
      PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
      PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
      PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
      PHVW(JROF,JLEV,4)=FHLO4(ZDVER)

      KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-PVETAF(ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*PVCUICO(2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*PVCUICO(3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *PVCUICO(4,ILEVV)
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=_HALF_*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_HALF_*ZNUM/ZDEN2
      ELSEIF (ILEVV == 0) THEN
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_ZERO_
        PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=_HALF_*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_HALF_*ZNUM/ZDEN2
      ELSEIF (ILEVV == KFLEV-2) THEN
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_ZERO_
      ENDIF
    ENDDO

  ENDDO

ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------


!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)  /(PLATI(ILA+2)-PLATI(ILA+1))

      ZLO1  =PLON5(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*PLSDEPI(ILA+2)

      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF


!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV) /(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

      PCLA5(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
      PCLA5(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
      PCLA5(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

      PCLA(JROF,JLEV,2)=(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*PIPI0(ILA+1)
      PCLA(JROF,JLEV,3)=(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*PIPI1(ILA+1)
      PCLA(JROF,JLEV,4)=(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*PIPI2(ILA+1)

      ZLO   =PLON5(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ZLO1  =PLON5(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ZLO2  =PLON5(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ZLO3  =PLON5(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDLO(JROF,JLEV,3)=PLON(JROF,JLEV)*PLSDEPI(ILA+3)

      KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        2.04  Coordinates and weights for 12 points interpolations.
!              3D terms in non interpolating vertical scheme.

! ******************** TL not done for this option *******************
IF (KWIS == 204) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

      PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
      PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
      PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ILEV  =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEV BY +/-1 IF NECESSARY:
      IF(PLEV(JROF,JLEV) < PVETAF(ILEV)) THEN
        ILEVM1=MAX(ILEV-1,1)
        IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)) <&
         &PVETAF(ILEV)-PLEV(JROF,JLEV)) ILEV=ILEVM1
      ELSE
        ILEVP1=MIN(ILEV+1,KFLEV)
        IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)) <&
         &PLEV(JROF,JLEV)-PVETAF(ILEV)) ILEV=ILEVP1
      ENDIF

      KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        2.05  12 points interpolation for 2D and 3D terms in the case
!              of non interpolating vertical scheme.

! ******************** TL not done for this option *******************
IF (KWIS == 205) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

      PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
      PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
      PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)

      ILEVV =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEVV BY +/-1 IF NECESSARY:
      IF(PLEV(JROF,JLEV) < PVETAF(ILEVV)) THEN
        ILEVM1=MAX(ILEVV-1,1)
        IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)) <&
         &PVETAF(ILEVV)-PLEV(JROF,JLEV)) ILEVV=ILEVM1
      ELSE
        ILEVP1=MIN(ILEVV+1,KFLEV)
        IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)) <&
         &PLEV(JROF,JLEV)-PVETAF(ILEVV)) ILEVV=ILEVP1
      ENDIF

      KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE LASCAWTL
