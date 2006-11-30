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
SUBROUTINE LASCAWAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV,&
 & PLON5,PLAT5,PLEV5,&
 & PVETAF,PVETAH,KVAUTF,&
 & PVCUICO,KRLEVX,PVRLEVX,&
 & PDLAT,PCLA,PDLO,PDVER,PVINTW )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY :    NFRSTLOFF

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
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          KRLEVX  - Dimension of KVAUTF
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM)               :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM)               :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMB,KFLEV) 
REAL(KIND=JPRB)                  :: PLON5(KPROMB,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)                  :: PVETAH(0:KFLEV) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,2:4) 
!     OUTPUT:
INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IFLVM2, ILA, ILEV, ILEVV, IZLAT, JLAT, JLEV, &
 & JROF  

REAL(KIND=JPRB) ::  ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD, ZFAC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('LASCAWAD',0,ZHOOK_HANDLE)
DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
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
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       & /(PLATI(ILA+2)-PLATI(ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       & PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)  

      ILEV  =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-PVETAF(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       & (PVETAF(ILEV+2)-PVETAF(ILEV+1))  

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
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       & /(PLATI(ILA+2)-PLATI(ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)+&
       & PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)+PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)  

      ILEVV =KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       & (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))  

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
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)+PDLAT(JROF,JLEV)&
       & /(PLATI(ILA+2)-PLATI(ILA+1))  

      ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
       & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PCLA(JROF,JLEV,2)*PIPI0(ILA+1)&
       & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PCLA(JROF,JLEV,3)*PIPI1(ILA+1)&
       & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PCLA(JROF,JLEV,4)*PIPI2(ILA+1)  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       & +PDLO(JROF,JLEV,0)*PLSDEPI(ILA  )&
       & +PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       & +PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)&
       & +PDLO(JROF,JLEV,3)*PLSDEPI(ILA+3)  

      ILEVV=KVAUTF(INT(PLEV5(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV5(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV5(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV5(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV5(JROF,JLEV)-PVETAF(ILEVV+3)
        PLEV(JROF,JLEV)=PLEV(JROF,JLEV)&
         & +(ZD1*(ZD3+ZD4)+ZD3*ZD4)*PVCUICO(2,ILEVV)*PVINTW(JROF,JLEV,2)&
         & +(ZD1*(ZD2+ZD4)+ZD2*ZD4)*PVCUICO(3,ILEVV)*PVINTW(JROF,JLEV,3)&
         & +(ZD1*(ZD2+ZD3)+ZD2*ZD3)*PVCUICO(4,ILEVV)*PVINTW(JROF,JLEV,4)  
      ELSE
        PDVER(JROF,JLEV)=PDVER(JROF,JLEV)-&
         & PVINTW(JROF,JLEV,2)+PVINTW(JROF,JLEV,3)  
      ENDIF

      PLEV(JROF,JLEV)=PLEV(JROF,JLEV)+PDVER(JROF,JLEV)/&
       & (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))  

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
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
       & PDLAT(JROF,JLEV) / (PLATI(ILA+2)-PLATI(ILA+1))  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       & +PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       & +PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)  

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
      ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT5(JROF,JLEV))-1.5_JPRB)
      PLAT(JROF,JLEV)=PLAT(JROF,JLEV) +&
       & PDLAT(JROF,JLEV) / (PLATI(ILA+2)-PLATI(ILA+1))  

      ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
      ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
      ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
      ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

      PLAT(JROF,JLEV)=PLAT(JROF,JLEV)&
       & +(ZDA*(ZDC+ZDD)+ZDC*ZDD)*PCLA(JROF,JLEV,2)*PIPI0(ILA+1)&
       & +(ZDA*(ZDB+ZDD)+ZDB*ZDD)*PCLA(JROF,JLEV,3)*PIPI1(ILA+1)&
       & +(ZDA*(ZDB+ZDC)+ZDB*ZDC)*PCLA(JROF,JLEV,4)*PIPI2(ILA+1)  

      PLON(JROF,JLEV)=PLON(JROF,JLEV)&
       & +PDLO(JROF,JLEV,0)*PLSDEPI(ILA  )&
       & +PDLO(JROF,JLEV,1)*PLSDEPI(ILA+1)&
       & +PDLO(JROF,JLEV,2)*PLSDEPI(ILA+2)&
       & +PDLO(JROF,JLEV,3)*PLSDEPI(ILA+3)  

    ENDDO
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('LASCAWAD',1,ZHOOK_HANDLE)
END SUBROUTINE LASCAWAD
