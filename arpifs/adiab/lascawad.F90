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
SUBROUTINE LASCAWAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX &
                 &,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR &
                 &,P4JP,PIS2,PLSDEPI,PLATI &
                 &,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV &
                 &,PLON5,PLAT5,PLEV5 &
                 &,PVETAF,PVETAH,KVAUTF,KVAUTN &
                 &,PVCUICO,KRLEVX,PVRLEVX &
                 &,PDLAT,PCLA,PDLO,PDVER,PVINTW )


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF

#ifdef DOC
!**** *LASCAWAD - semi-LAgrangian scheme:   (adjoint version)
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
!        *CALL* *LASCAWAD(.........)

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
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the work sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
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
!          PLON    - Interpolation point longitude on the work sphere.
!          PLAT    - Interpolation point latitude on the work sphere.
!          PLEV    - vertical coordinate of the interpolation point.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton, ECMWF

!     Modifications.
!     --------------
!        Original : 98/10/19.
!        Modified 98-12-29 by C.Temperton: Cleaning, following LASCAW.
!        Modified 99-10-01 by C.Temperton: 3D options added.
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
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) :: PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) :: PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) :: PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) :: PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(IN) :: PCLA (KPROMB,KFLEV,2:4)
REAL_B,INTENT(IN) :: PDLO (KPROMB,KFLEV,0:3)
REAL_B,INTENT(IN) :: PVINTW(KPROMB,KFLEV,2:4)
REAL_B,INTENT(IN) :: PLON5(KPROMB,KFLEV)
REAL_B,INTENT(IN) :: PLAT5(KPROMB,KFLEV)
REAL_B,INTENT(IN) :: PLEV5(KPROMB,KFLEV)
REAL_B,INTENT(IN) :: PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) :: PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) :: KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) :: KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) :: PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX

!     OUTPUT:
REAL_B,INTENT(INOUT) :: PLON(KPROMB,KFLEV)
REAL_B,INTENT(INOUT) :: PLAT(KPROMB,KFLEV)
REAL_B,INTENT(INOUT) :: PLEV(KPROMB,KFLEV)
REAL_B,INTENT(INOUT) :: PDVER(KPROMB,KFLEV)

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

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       &PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)

      ILEV  =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       &(PLEV5(JROF,JLEV)-PVETAF(ILEV+2)) > _ZERO_) ILEV=ILEV+1

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       &(PVETAF(ILEV+2)-PVETAF(ILEV+1))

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

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       &PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)

      ILEVV =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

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

      IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75_JPRB)-NFRSTLOFF
      ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       &/(PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
       &+(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PCLA(JROF,JLEV,2)*PIPI0(ILA+1)&
       &+(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PCLA(JROF,JLEV,3)*PIPI1(ILA+1)&
       &+(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PCLA(JROF,JLEV,4)*PIPI2(ILA+1)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       &+PDLO(JROF,JLEV,0)*PLSDEPI(ILA  )&
       &+PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       &+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)&
       &+PDLO(JROF,JLEV,3)*PLSDEPI(ILA+3)

      ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV5(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV5(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV5(JROF,JLEV)-PVETAF(ILEVV+3)
        PLEV(JROF,JLEV)=PLEV(JROF,JLEV)&
         &+(ZD1*(ZD3+ZD4)+ZD3*ZD4)*PVCUICO(2,ILEVV)*PVINTW(JROF,JLEV,2)&
         &+(ZD1*(ZD2+ZD4)+ZD2*ZD4)*PVCUICO(3,ILEVV)*PVINTW(JROF,JLEV,3)&
         &+(ZD1*(ZD2+ZD3)+ZD2*ZD3)*PVCUICO(4,ILEVV)*PVINTW(JROF,JLEV,4)
      ELSE
        PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-&
         &PVINTW(JROF,JLEV,2)+PVINTW(JROF,JLEV,3)
      ENDIF

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

    ENDDO
  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

IF (KWIS == 104) THEN     !!! AD not supported !!!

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
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
       &PDLAT(JROF,JLEV) / (PLATI(ILA+2)-PLATI(ILA+1))

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       &+PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       &+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)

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
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
       &PDLAT(JROF,JLEV) / (PLATI(ILA+2)-PLATI(ILA+1))

      ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
       &+(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PCLA(JROF,JLEV,2)*PIPI0(ILA+1)&
       &+(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PCLA(JROF,JLEV,3)*PIPI1(ILA+1)&
       &+(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PCLA(JROF,JLEV,4)*PIPI2(ILA+1)

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       &+PDLO(JROF,JLEV,0)*PLSDEPI(ILA  )&
       &+PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       &+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)&
       &+PDLO(JROF,JLEV,3)*PLSDEPI(ILA+3)

    ENDDO
  ENDDO

ENDIF

!        2.04  Coordinates and weights for 12 points interpolations.
!              3D terms in non interpolating vertical scheme.

IF (KWIS == 204) THEN      !!! AD not supported !!!

ENDIF

!        2.05  12 points interpolation for 2D and 3D terms in the case
!              of non interpolating vertical scheme.

IF (KWIS == 205) THEN      !!! AD not supported !!!

ENDIF

RETURN
END SUBROUTINE LASCAWAD
