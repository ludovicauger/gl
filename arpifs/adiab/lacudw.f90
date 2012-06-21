SUBROUTINE LACUDW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX &
                 &,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR &
                 &,P4JP,PI,PIS2,PLSDEPI,PLATI &
                 &,PLON,PLAT,PLEV &
                 &,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
                 &,KINDLAT,PDLLAT,KRLATX &
                 &,PDLAT,PDY &
                 &,PDLO,PDX1,PDX2,PDX3,PDX4 &
                 &,KL0,KLH0,KLEV,PDVER,PVINTW &
                 &)

#ifdef DOC

!**** *LACUDW  -  semi-LAgrangian scheme:
!                 Storage of Coordinates And Weights for CUD-5 interpolations.

!      Purpose.
!      --------
!       Determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!         CUD-5 interpolations need 5 latitudes north (numbered -3 to 1)
!         and 5 latitudes south (numbered 2 to 6) of interpolation point
!         to compute meridian derivatives.
!       - computation of weights.
!       Storage of coordinates and weights.

!**   Interface.
!     ----------
!      *CALL*   *LACUDW(...)

!    Explicit arguments
!    -------------------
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
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - Number PI=3.1415926....
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PLON    - Interpolation point longitude on the work sphere.
!          PLAT    - Interpolation point latitude on the work sphere.
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
!          PVRLEVX - REAL(KRLEVX).
!          KINDLAT - Help table for horizontal box search: gives the number
!                    of the latitude immediately north of the interpolation
!                    point.
!          PDLLAT  - Help table to find the normalised distance (linear weight)
!                    between the interpolation point and the latitude
!                    immediately north.
!          KRLATX  - Dimension of KINDLAT and PDLLAT.

!       OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PDY     - weights (distances) for horizontal CUD-5 interpolations
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDX1    I weights (distances) for horizontal CUD-5 interpolations
!          PDX2    I on a same longitude.
!          PDX3    I
!          PDX4    I
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    12 points interpolations.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations (LAIVRE).
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.

!    Implicit arguments
!    -------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LARCIN

!     Reference.
!     ----------


!    Author.
!    -------
!        M. TOLSTYKH

!     Modifications.
!     --------------
!        Original : 05-94
!        Modified JAN 1995 by M. TOLSTYKH and K. YESSAD:
!          Weights and coordinates for vertical interpolating scheme.
!          Harmonisation of code with 12 or 32 points interpolations (LASCAW).
!     ------------------------------------------------------------------

#endif

!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLDN
INTEGER_M :: KFLDX
INTEGER_M :: KFLEV
INTEGER_M :: KGLN
INTEGER_M :: KGLX
INTEGER_M :: KHOR
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KPROMB
INTEGER_M :: KRLATX
INTEGER_M :: KRLEVX
INTEGER_M :: KSTART
INTEGER_M :: KWIS

!     DUMMY REAL SCALARS
REAL_B :: P4JP
REAL_B :: PI
REAL_B :: PIS2
REAL_B :: PVRLEVX

INTEGER_M :: KSTABUF(KGLN:KGLX)
INTEGER_M :: KBUFP(KGLN:KGLX)
REAL_B :: PLSDEPI(KGLN:KGLX)
REAL_B :: PLATI(KGLN:KGLX)
REAL_B :: PLON(KPROMB,KFLEV)
REAL_B :: PLAT(KPROMB,KFLEV)
REAL_B :: PLEV(KPROMB,KFLEV)
REAL_B :: PVETAF(0:KFLEV+1)
INTEGER_M :: KVAUTF(0:KRLEVX)
INTEGER_M :: KVAUTN(0:KRLEVX)
REAL_B :: PVCUICO(4,0:KFLEV-1)
INTEGER_M :: KINDLAT(KRLATX)
REAL_B :: PDLLAT(KRLATX)
!     OUTPUT:
REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PDY(KPROMB,KFLEV,4)
REAL_B :: PDLO (KPROMB,KFLEV,-3:6)
REAL_B :: PDX1(KPROMB,KFLEV,-1:3)
REAL_B :: PDX2(KPROMB,KFLEV,-1:3)
REAL_B :: PDX3(KPROMB,KFLEV,-1:3)
REAL_B :: PDX4(KPROMB,KFLEV,-1:3)
INTEGER_M :: KL0 (KPROMB,KFLEV,-3:6)
INTEGER_M :: KLH0(KPROMB,KFLEV,-3:6)
INTEGER_M :: KLEV(KPROMB,KFLEV)
REAL_B :: PDVER(KPROMB,KFLEV)
REAL_B :: PVINTW(KPROMB,KFLEV,2:4)
!     LOCAL:
INTEGER_M :: IADDR(KGLN:KGLX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IHALF, ILA, ILEV, ILEVM1, ILEVP1, ILEVV,&
             &ILO, ILO1, ILO2, ILO3, ILO4, ILO5, ILO6, &
             &ILOM1, ILOM2, ILOM3, IND, JLAT, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, ZD1, ZD2, ZD3, ZD4, ZFAC, ZLO, ZLO1,&
          &ZLO2, ZLO3, ZLO4, ZLO5, ZLO6, ZLOM1, ZLOM2, &
          &ZLOM3, ZSCALE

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

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*((KFLDX-KFLDN+1)*(KBUFP(JLAT)-1)-KFLDN)
ENDDO

ZSCALE = REAL(KRLATX-1,JPRB)/PI
IHALF = (KRLATX-1)/2+1

!*       1.    3D MODEL.
!              ---------


!        1.03  Coordinates and weights for ( horizontal CUD-5
!              + vertical cubic + 3D CUD-5 interpolations ) or
!              ( horizontal CUD-5 + 3D CUD-5 interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!DIR$ IVDEP
!OCL NOVREC
    DO JROF=KSTART,KPROF

!C      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)
!C      ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5)
!C      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
!C   S         /(PLATI(ILA+2)-PLATI(ILA+1))
      IND =IHALF - NINT(PLAT(JROF,JLEV) * ZSCALE)
      ILA =KINDLAT(IND)-1
      PDLAT(JROF,JLEV)=PDLLAT(IND)
      PDY(JROF,JLEV,1) = FHLO1(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,2) = FHLO2(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,3) = FHLO3(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,4) = FHLO4(PDLAT(JROF,JLEV))

      ZLOM3 =PLON(JROF,JLEV)*PLSDEPI(ILA-3)
      ILOM3 =INT(ZLOM3)
      PDLO(JROF,JLEV,-3)=ZLOM3-REAL(ILOM3,JPRB)

      ZLOM2 =PLON(JROF,JLEV)*PLSDEPI(ILA-2)
      ILOM2 =INT(ZLOM2)
      PDLO(JROF,JLEV,-2)=ZLOM2-REAL(ILOM2,JPRB)

      ZLOM1 =PLON(JROF,JLEV)*PLSDEPI(ILA-1)
      ILOM1 =INT(ZLOM1)
      PDLO(JROF,JLEV,-1)=ZLOM1-REAL(ILOM1,JPRB)
      PDX1(JROF,JLEV,-1)=FHLO1(PDLO(JROF,JLEV,-1))
      PDX2(JROF,JLEV,-1)=FHLO2(PDLO(JROF,JLEV,-1))
      PDX3(JROF,JLEV,-1)=FHLO3(PDLO(JROF,JLEV,-1))
      PDX4(JROF,JLEV,-1)=FHLO4(PDLO(JROF,JLEV,-1))

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDX1(JROF,JLEV,0)=FHLO1(PDLO(JROF,JLEV,0))
      PDX2(JROF,JLEV,0)=FHLO2(PDLO(JROF,JLEV,0))
      PDX3(JROF,JLEV,0)=FHLO3(PDLO(JROF,JLEV,0))
      PDX4(JROF,JLEV,0)=FHLO4(PDLO(JROF,JLEV,0))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDX1(JROF,JLEV,1)=FHLO1(PDLO(JROF,JLEV,1))
      PDX2(JROF,JLEV,1)=FHLO2(PDLO(JROF,JLEV,1))
      PDX3(JROF,JLEV,1)=FHLO3(PDLO(JROF,JLEV,1))
      PDX4(JROF,JLEV,1)=FHLO4(PDLO(JROF,JLEV,1))

      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDX1(JROF,JLEV,2)=FHLO1(PDLO(JROF,JLEV,2))
      PDX2(JROF,JLEV,2)=FHLO2(PDLO(JROF,JLEV,2))
      PDX3(JROF,JLEV,2)=FHLO3(PDLO(JROF,JLEV,2))
      PDX4(JROF,JLEV,2)=FHLO4(PDLO(JROF,JLEV,2))

      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDX1(JROF,JLEV,3)=FHLO1(PDLO(JROF,JLEV,3))
      PDX2(JROF,JLEV,3)=FHLO2(PDLO(JROF,JLEV,3))
      PDX3(JROF,JLEV,3)=FHLO3(PDLO(JROF,JLEV,3))
      PDX4(JROF,JLEV,3)=FHLO4(PDLO(JROF,JLEV,3))

      ZLO4  =PLON(JROF,JLEV)*PLSDEPI(ILA+4)
      ILO4  =INT(ZLO4)
      PDLO(JROF,JLEV,4)=ZLO4-REAL(ILO4,JPRB)

      ZLO5  =PLON(JROF,JLEV)*PLSDEPI(ILA+5)
      ILO5  =INT(ZLO5)
      PDLO(JROF,JLEV,5)=ZLO5-REAL(ILO5,JPRB)

      ZLO6  =PLON(JROF,JLEV)*PLSDEPI(ILA+6)
      ILO6  =INT(ZLO6)
      PDLO(JROF,JLEV,6)=ZLO6-REAL(ILO6,JPRB)

      ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < KFLEV-2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      KL0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEVV
      KL0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEVV
      KL0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEVV
      KL0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEVV
      KL0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEVV
      KL0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEVV
      KL0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEVV

      KLH0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEV
      KLH0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEV
      KLH0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEV
      KLH0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEV
      KLH0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEV
      KLH0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEV
      KLH0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEV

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

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------


!        2.03  Coordinates and weights for horizontal CUD-5 interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!DIR$ IVDEP
!OCL NOVREC
    DO JROF=KSTART,KPROF

!C      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)
!C      ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5)
!C      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
!C   S         /(PLATI(ILA+2)-PLATI(ILA+1))
      IND =IHALF - NINT(PLAT(JROF,JLEV) * ZSCALE)
      ILA =KINDLAT(IND)-1
      PDLAT(JROF,JLEV)=PDLLAT(IND)
      PDY(JROF,JLEV,1) = FHLO1(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,2) = FHLO2(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,3) = FHLO3(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,4) = FHLO4(PDLAT(JROF,JLEV))

      ZLOM3 =PLON(JROF,JLEV)*PLSDEPI(ILA-3)
      ILOM3 =INT(ZLOM3)
      PDLO(JROF,JLEV,-3)=ZLOM3-REAL(ILOM3,JPRB)

      ZLOM2 =PLON(JROF,JLEV)*PLSDEPI(ILA-2)
      ILOM2 =INT(ZLOM2)
      PDLO(JROF,JLEV,-2)=ZLOM2-REAL(ILOM2,JPRB)

      ZLOM1 =PLON(JROF,JLEV)*PLSDEPI(ILA-1)
      ILOM1 =INT(ZLOM1)
      PDLO(JROF,JLEV,-1)=ZLOM1-REAL(ILOM1,JPRB)
      PDX1(JROF,JLEV,-1)=FHLO1(PDLO(JROF,JLEV,-1))
      PDX2(JROF,JLEV,-1)=FHLO2(PDLO(JROF,JLEV,-1))
      PDX3(JROF,JLEV,-1)=FHLO3(PDLO(JROF,JLEV,-1))
      PDX4(JROF,JLEV,-1)=FHLO4(PDLO(JROF,JLEV,-1))

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDX1(JROF,JLEV,0)=FHLO1(PDLO(JROF,JLEV,0))
      PDX2(JROF,JLEV,0)=FHLO2(PDLO(JROF,JLEV,0))
      PDX3(JROF,JLEV,0)=FHLO3(PDLO(JROF,JLEV,0))
      PDX4(JROF,JLEV,0)=FHLO4(PDLO(JROF,JLEV,0))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDX1(JROF,JLEV,1)=FHLO1(PDLO(JROF,JLEV,1))
      PDX2(JROF,JLEV,1)=FHLO2(PDLO(JROF,JLEV,1))
      PDX3(JROF,JLEV,1)=FHLO3(PDLO(JROF,JLEV,1))
      PDX4(JROF,JLEV,1)=FHLO4(PDLO(JROF,JLEV,1))

      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDX1(JROF,JLEV,2)=FHLO1(PDLO(JROF,JLEV,2))
      PDX2(JROF,JLEV,2)=FHLO2(PDLO(JROF,JLEV,2))
      PDX3(JROF,JLEV,2)=FHLO3(PDLO(JROF,JLEV,2))
      PDX4(JROF,JLEV,2)=FHLO4(PDLO(JROF,JLEV,2))

      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDX1(JROF,JLEV,3)=FHLO1(PDLO(JROF,JLEV,3))
      PDX2(JROF,JLEV,3)=FHLO2(PDLO(JROF,JLEV,3))
      PDX3(JROF,JLEV,3)=FHLO3(PDLO(JROF,JLEV,3))
      PDX4(JROF,JLEV,3)=FHLO4(PDLO(JROF,JLEV,3))

      ZLO4  =PLON(JROF,JLEV)*PLSDEPI(ILA+4)
      ILO4  =INT(ZLO4)
      PDLO(JROF,JLEV,4)=ZLO4-REAL(ILO4,JPRB)

      ZLO5  =PLON(JROF,JLEV)*PLSDEPI(ILA+5)
      ILO5  =INT(ZLO5)
      PDLO(JROF,JLEV,5)=ZLO5-REAL(ILO5,JPRB)

      ZLO6  =PLON(JROF,JLEV)*PLSDEPI(ILA+6)
      ILO6  =INT(ZLO6)
      PDLO(JROF,JLEV,6)=ZLO6-REAL(ILO6,JPRB)

      KL0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEV
      KL0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEV
      KL0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEV
      KL0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEV
      KL0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEV
      KL0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEV
      KL0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        2.04  Coordinates and weights for horizontal CUD-5 interpolations.
!              3D terms in non interpolating vertical scheme.

IF (KWIS == 204) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
!DIR$ IVDEP
!OCL NOVREC
    DO JROF=KSTART,KPROF

!C      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)
!C      ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5)
!C      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
!C   S         /(PLATI(ILA+2)-PLATI(ILA+1))
      IND =IHALF - NINT(PLAT(JROF,JLEV) * ZSCALE)
      ILA =KINDLAT(IND)-1
      PDLAT(JROF,JLEV)=PDLLAT(IND)
      PDY(JROF,JLEV,1) = FHLO1(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,2) = FHLO2(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,3) = FHLO3(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,4) = FHLO4(PDLAT(JROF,JLEV))

      ZLOM3 =PLON(JROF,JLEV)*PLSDEPI(ILA-3)
      ILOM3 =INT(ZLOM3)
      PDLO(JROF,JLEV,-3)=ZLOM3-REAL(ILOM3,JPRB)

      ZLOM2 =PLON(JROF,JLEV)*PLSDEPI(ILA-2)
      ILOM2 =INT(ZLOM2)
      PDLO(JROF,JLEV,-2)=ZLOM2-REAL(ILOM2,JPRB)

      ZLOM1 =PLON(JROF,JLEV)*PLSDEPI(ILA-1)
      ILOM1 =INT(ZLOM1)
      PDLO(JROF,JLEV,-1)=ZLOM1-REAL(ILOM1,JPRB)
      PDX1(JROF,JLEV,-1)=FHLO1(PDLO(JROF,JLEV,-1))
      PDX2(JROF,JLEV,-1)=FHLO2(PDLO(JROF,JLEV,-1))
      PDX3(JROF,JLEV,-1)=FHLO3(PDLO(JROF,JLEV,-1))
      PDX4(JROF,JLEV,-1)=FHLO4(PDLO(JROF,JLEV,-1))

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDX1(JROF,JLEV,0)=FHLO1(PDLO(JROF,JLEV,0))
      PDX2(JROF,JLEV,0)=FHLO2(PDLO(JROF,JLEV,0))
      PDX3(JROF,JLEV,0)=FHLO3(PDLO(JROF,JLEV,0))
      PDX4(JROF,JLEV,0)=FHLO4(PDLO(JROF,JLEV,0))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDX1(JROF,JLEV,1)=FHLO1(PDLO(JROF,JLEV,1))
      PDX2(JROF,JLEV,1)=FHLO2(PDLO(JROF,JLEV,1))
      PDX3(JROF,JLEV,1)=FHLO3(PDLO(JROF,JLEV,1))
      PDX4(JROF,JLEV,1)=FHLO4(PDLO(JROF,JLEV,1))

      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDX1(JROF,JLEV,2)=FHLO1(PDLO(JROF,JLEV,2))
      PDX2(JROF,JLEV,2)=FHLO2(PDLO(JROF,JLEV,2))
      PDX3(JROF,JLEV,2)=FHLO3(PDLO(JROF,JLEV,2))
      PDX4(JROF,JLEV,2)=FHLO4(PDLO(JROF,JLEV,2))

      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDX1(JROF,JLEV,3)=FHLO1(PDLO(JROF,JLEV,3))
      PDX2(JROF,JLEV,3)=FHLO2(PDLO(JROF,JLEV,3))
      PDX3(JROF,JLEV,3)=FHLO3(PDLO(JROF,JLEV,3))
      PDX4(JROF,JLEV,3)=FHLO4(PDLO(JROF,JLEV,3))

      ZLO4  =PLON(JROF,JLEV)*PLSDEPI(ILA+4)
      ILO4  =INT(ZLO4)
      PDLO(JROF,JLEV,4)=ZLO4-REAL(ILO4,JPRB)

      ZLO5  =PLON(JROF,JLEV)*PLSDEPI(ILA+5)
      ILO5  =INT(ZLO5)
      PDLO(JROF,JLEV,5)=ZLO5-REAL(ILO5,JPRB)

      ZLO6  =PLON(JROF,JLEV)*PLSDEPI(ILA+6)
      ILO6  =INT(ZLO6)
      PDLO(JROF,JLEV,6)=ZLO6-REAL(ILO6,JPRB)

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

      KL0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEV
      KL0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEV
      KL0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEV
      KL0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEV
      KL0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEV
      KL0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEV
      KL0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        2.05  Horizontal CUD-5 interpolation for 2D and 3D terms in the case
!              of non interpolating vertical scheme.

IF (KWIS == 205) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!DIR$ IVDEP
!OCL NOVREC
    DO JROF=KSTART,KPROF

!C      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)
!C      ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5)
!C      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
!C   S         /(PLATI(ILA+2)-PLATI(ILA+1))
      IND =IHALF - NINT(PLAT(JROF,JLEV) * ZSCALE)
      ILA =KINDLAT(IND)-1
      PDLAT(JROF,JLEV)=PDLLAT(IND)
      PDY(JROF,JLEV,1) = FHLO1(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,2) = FHLO2(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,3) = FHLO3(PDLAT(JROF,JLEV))
      PDY(JROF,JLEV,4) = FHLO4(PDLAT(JROF,JLEV))

      ZLOM3 =PLON(JROF,JLEV)*PLSDEPI(ILA-3)
      ILOM3 =INT(ZLOM3)
      PDLO(JROF,JLEV,-3)=ZLOM3-REAL(ILOM3,JPRB)

      ZLOM2 =PLON(JROF,JLEV)*PLSDEPI(ILA-2)
      ILOM2 =INT(ZLOM2)
      PDLO(JROF,JLEV,-2)=ZLOM2-REAL(ILOM2,JPRB)

      ZLOM1 =PLON(JROF,JLEV)*PLSDEPI(ILA-1)
      ILOM1 =INT(ZLOM1)
      PDLO(JROF,JLEV,-1)=ZLOM1-REAL(ILOM1,JPRB)
      PDX1(JROF,JLEV,-1)=FHLO1(PDLO(JROF,JLEV,-1))
      PDX2(JROF,JLEV,-1)=FHLO2(PDLO(JROF,JLEV,-1))
      PDX3(JROF,JLEV,-1)=FHLO3(PDLO(JROF,JLEV,-1))
      PDX4(JROF,JLEV,-1)=FHLO4(PDLO(JROF,JLEV,-1))

      ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
      ILO   =INT(ZLO )
      PDLO(JROF,JLEV,0)=ZLO -REAL(ILO ,JPRB)
      PDX1(JROF,JLEV,0)=FHLO1(PDLO(JROF,JLEV,0))
      PDX2(JROF,JLEV,0)=FHLO2(PDLO(JROF,JLEV,0))
      PDX3(JROF,JLEV,0)=FHLO3(PDLO(JROF,JLEV,0))
      PDX4(JROF,JLEV,0)=FHLO4(PDLO(JROF,JLEV,0))

      ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
      ILO1  =INT(ZLO1)
      PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1,JPRB)
      PDX1(JROF,JLEV,1)=FHLO1(PDLO(JROF,JLEV,1))
      PDX2(JROF,JLEV,1)=FHLO2(PDLO(JROF,JLEV,1))
      PDX3(JROF,JLEV,1)=FHLO3(PDLO(JROF,JLEV,1))
      PDX4(JROF,JLEV,1)=FHLO4(PDLO(JROF,JLEV,1))

      ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
      ILO2  =INT(ZLO2)
      PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2,JPRB)
      PDX1(JROF,JLEV,2)=FHLO1(PDLO(JROF,JLEV,2))
      PDX2(JROF,JLEV,2)=FHLO2(PDLO(JROF,JLEV,2))
      PDX3(JROF,JLEV,2)=FHLO3(PDLO(JROF,JLEV,2))
      PDX4(JROF,JLEV,2)=FHLO4(PDLO(JROF,JLEV,2))

      ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
      ILO3  =INT(ZLO3)
      PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3,JPRB)
      PDX1(JROF,JLEV,3)=FHLO1(PDLO(JROF,JLEV,3))
      PDX2(JROF,JLEV,3)=FHLO2(PDLO(JROF,JLEV,3))
      PDX3(JROF,JLEV,3)=FHLO3(PDLO(JROF,JLEV,3))
      PDX4(JROF,JLEV,3)=FHLO4(PDLO(JROF,JLEV,3))

      ZLO4  =PLON(JROF,JLEV)*PLSDEPI(ILA+4)
      ILO4  =INT(ZLO4)
      PDLO(JROF,JLEV,4)=ZLO4-REAL(ILO4,JPRB)

      ZLO5  =PLON(JROF,JLEV)*PLSDEPI(ILA+5)
      ILO5  =INT(ZLO5)
      PDLO(JROF,JLEV,5)=ZLO5-REAL(ILO5,JPRB)

      ZLO6  =PLON(JROF,JLEV)*PLSDEPI(ILA+6)
      ILO6  =INT(ZLO6)
      PDLO(JROF,JLEV,6)=ZLO6-REAL(ILO6,JPRB)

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

      KL0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEVV
      KL0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEVV
      KL0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEVV
      KL0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEVV
      KL0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEVV
      KL0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEVV
      KL0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEVV

      KLH0(JROF,JLEV,-3)=IADDR(ILA-3)+ILOM3+KPROMA*ILEV
      KLH0(JROF,JLEV,-2)=IADDR(ILA-2)+ILOM2+KPROMA*ILEV
      KLH0(JROF,JLEV,-1)=IADDR(ILA-1)+ILOM1+KPROMA*ILEV
      KLH0(JROF,JLEV,0)=IADDR(ILA  )+ILO+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA+1)+ILO1+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA+2)+ILO2+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA+3)+ILO3+KPROMA*ILEV
      KLH0(JROF,JLEV,4)=IADDR(ILA+4)+ILO4+KPROMA*ILEV
      KLH0(JROF,JLEV,5)=IADDR(ILA+5)+ILO5+KPROMA*ILEV
      KLH0(JROF,JLEV,6)=IADDR(ILA+6)+ILO6+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF


! ----------------------------------------------------------------

RETURN
END SUBROUTINE LACUDW



