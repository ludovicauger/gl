SUBROUTINE LACUDW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX &
                 &,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR &
                 &,P4JP,PI,PIS2,PLSDEPI,PLATI &
                 &,PLON,PLAT,PLEV &
                 &,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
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
!        Modified NOV 1999 by K. YESSAD:
!         - compute PDLAT and ILA as in 'lascaw'.
!         - additional cleanings.
!     ------------------------------------------------------------------

#endif

#include "tsmbkind.h"

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN)   :: KPROMA
INTEGER_M,INTENT(IN)   :: KPROMB
INTEGER_M,INTENT(IN)   :: KSTART
INTEGER_M,INTENT(IN)   :: KPROF
INTEGER_M,INTENT(IN)   :: KFLEV
INTEGER_M,INTENT(IN)   :: KGLN
INTEGER_M,INTENT(IN)   :: KGLX
INTEGER_M,INTENT(IN)   :: KFLDN
INTEGER_M,INTENT(IN)   :: KFLDX
INTEGER_M,INTENT(IN)   :: KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN)   :: KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN)   :: KWIS
INTEGER_M,INTENT(IN)   :: KHOR
REAL_B,INTENT(IN)      :: P4JP
REAL_B,INTENT(IN)      :: PI
REAL_B,INTENT(IN)      :: PIS2
REAL_B,INTENT(IN)      :: PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN)      :: PLATI(KGLN:KGLX)
REAL_B,INTENT(IN)      :: PLON(KPROMB,KFLEV)
REAL_B,INTENT(IN)      :: PLAT(KPROMB,KFLEV)
REAL_B,INTENT(IN)      :: PLEV(KPROMB,KFLEV)
REAL_B,INTENT(IN)      :: PVETAF(0:KFLEV+1)
INTEGER_M,INTENT(IN)   :: KRLEVX
INTEGER_M,INTENT(IN)   :: KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN)   :: KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN)      :: PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN)      :: PVRLEVX
! * OUTPUT:
REAL_B,INTENT(OUT)     :: PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(OUT)     :: PDY(KPROMB,KFLEV,4)
REAL_B,INTENT(OUT)     :: PDLO (KPROMB,KFLEV,-3:6)
REAL_B,INTENT(OUT)     :: PDX1(KPROMB,KFLEV,-1:3)
REAL_B,INTENT(OUT)     :: PDX2(KPROMB,KFLEV,-1:3)
REAL_B,INTENT(OUT)     :: PDX3(KPROMB,KFLEV,-1:3)
REAL_B,INTENT(OUT)     :: PDX4(KPROMB,KFLEV,-1:3)
INTEGER_M,INTENT(OUT)  :: KL0 (KPROMB,KFLEV,-3:6)
INTEGER_M,INTENT(OUT)  :: KLH0(KPROMB,KFLEV,-3:6)
INTEGER_M,INTENT(OUT)  :: KLEV(KPROMB,KFLEV)
REAL_B,INTENT(OUT)     :: PDVER(KPROMB,KFLEV)
REAL_B,INTENT(OUT)     :: PVINTW(KPROMB,KFLEV,2:4)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IADDR(KGLN:KGLX)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILA, ILEV, ILEVM1, ILEVP1, ILEVV,&
             &ILO, ILO1, ILO2, ILO3, ILO4, ILO5, ILO6, &
             &ILOM1, ILOM2, ILOM3, IND, IZLAT, JLAT, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: PD, ZD1, ZD2, ZD3, ZD4, ZFAC, ZLO, ZLO1,&
          &ZLO2, ZLO3, ZLO4, ZLO5, ZLO6, ZLOM1, ZLOM2, &
          &ZLOM3

! * LOCAL REAL FUNCTIONS:
REAL_B :: FHLO1
REAL_B :: FHLO2
REAL_B :: FHLO3
REAL_B :: FHLO4

! * FUNCTIONS:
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

!     ------------------------------------------------------------------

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

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1)) &
       & /(PLATI(ILA+2)-PLATI(ILA+1))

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

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1)) &
       & /(PLATI(ILA+2)-PLATI(ILA+1))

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

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1)) &
       & /(PLATI(ILA+2)-PLATI(ILA+1))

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
!     * ADJUSTMENT OF ILEV BY +/-1 IF NECESSARY:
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

      IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75_JPRB)
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF,JLEV))-1.5_JPRB)
      PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1)) &
       & /(PLATI(ILA+2)-PLATI(ILA+1))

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
!     * ADJUSTMENT OF ILEVV BY +/-1 IF NECESSARY:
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



