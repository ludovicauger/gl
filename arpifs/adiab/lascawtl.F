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
      SUBROUTINE LASCAWTL(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX
     &                 ,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,KHVI
     &                 ,P4JP,PIS2,PLSDEPI,PLATI
     &                 ,PIPI0,PIPI1,PIPI2,PLON,PLAT,PLEV
     &                 ,PLON5,PLAT5,PLEV5
     &                 ,PVETAF,PVETAH,KVAUTF,KVAUTN
     &                 ,PVCUICO,KRLEVX,PVRLEVX
     &                 ,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW
     &                 ,PDLAT5,PCLA5,PDLO5,PDVER5,PVINTW5
     &                 ,PVDERW,PHVW)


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
      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KPROMA
      INTEGER,INTENT(IN) ::  KPROMB
      INTEGER,INTENT(IN) ::  KSTART
      INTEGER,INTENT(IN) ::  KPROF
      INTEGER,INTENT(IN) ::  KFLEV
      INTEGER,INTENT(IN) ::  KGLN
      INTEGER,INTENT(IN) ::  KGLX
      INTEGER,INTENT(IN) ::  KFLDN
      INTEGER,INTENT(IN) ::  KFLDX
      INTEGER,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KBUFP(KGLN:KGLX)
      INTEGER,INTENT(IN) ::  KWIS
      INTEGER,INTENT(IN) ::  KHOR
      INTEGER,INTENT(IN) ::  KHVI
      REAL,INTENT(IN) ::  P4JP
      REAL,INTENT(IN) ::  PIS2
      REAL,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PLATI(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI0(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI1(KGLN:KGLX)
      REAL,INTENT(IN) ::  PIPI2(KGLN:KGLX)
      REAL,INTENT(IN) ::  PLON(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PLAT(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PLEV(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PLON5(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PLAT5(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PLEV5(KPROMB,KFLEV)
      REAL,INTENT(IN) ::  PVETAF(0:KFLEV+1)
      REAL,INTENT(IN) ::  PVETAH(0:KFLEV)
      INTEGER,INTENT(IN) ::  KVAUTF(0:KRLEVX)
      INTEGER,INTENT(IN) ::  KVAUTN(0:KRLEVX)
      REAL,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
      INTEGER,INTENT(IN) ::  KRLEVX
      REAL,INTENT(IN) ::  PVRLEVX

!     OUTPUT:
      REAL,INTENT(OUT) ::  PDLAT(KPROMB,KFLEV)
      REAL,INTENT(OUT) ::  PCLA (KPROMB,KFLEV,2:4)
      REAL,INTENT(OUT) ::  PDLO (KPROMB,KFLEV,0:3)
      REAL,INTENT(OUT) ::  PDLAT5(KPROMB,KFLEV)
      REAL,INTENT(OUT) ::  PCLA5 (KPROMB,KFLEV,2:4)
      REAL,INTENT(OUT) ::  PDLO5 (KPROMB,KFLEV,0:3)
      INTEGER,INTENT(OUT) ::  KL0 (KPROMB,KFLEV,0:3)
      INTEGER,INTENT(OUT) ::  KLH0(KPROMB,KFLEV,0:3)
      INTEGER,INTENT(OUT) ::  KLEV(KPROMB,KFLEV)
      REAL,INTENT(OUT) ::  PDVER(KPROMB,KFLEV)
      REAL,INTENT(OUT) ::  PVINTW(KPROMB,KFLEV,2:4)
      REAL,INTENT(OUT) ::  PDVER5(KPROMB,KFLEV)
      REAL,INTENT(OUT) ::  PVINTW5(KPROMB,KFLEV,2:4)
      REAL,INTENT(OUT) ::  PVDERW(KPROMB,KFLEV,2*KHVI,2*KHVI)
      REAL,INTENT(OUT) ::  PHVW(KPROMB,KFLEV,4*KHVI)

!     LOCAL:
      INTEGER IADDR(KGLN:KGLX)

!     FUNCTIONS:
      FHLO1(PD)= (1.-PD)*(1.-PD)*(1.+2.*PD)
      FHLO2(PD)= PD*PD*(3.-2.*PD)
      FHLO3(PD)= PD*(1.-PD)*(1.-PD)
      FHLO4(PD)=-PD*PD*(1.-PD)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      DO JLAT=KGLN,KGLX
        IF (LMESSP) THEN
          IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
        ELSE
          IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*((KFLDX-KFLDN+1)*
     &     (KBUFP(JLAT)-1)-KFLDN)
        ENDIF
      ENDDO

      IFLVM2=KFLEV-2

!*       1.    3D MODEL.
!              ---------

! **************** TL not done yet ***************

!        1.01  Coordinates and weights for trilinear interpolations.

      IF (KWIS.EQ.101) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)

            ILEV  =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEV+2)).GT.0.0) ILEV=ILEV+1

            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEV+1))/
     &       (PVETAF(ILEV+2)-PVETAF(ILEV+1))

            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

          ENDDO
        ENDDO

      ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

      IF (KWIS.EQ.102) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)

            ILEVV =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1

            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &       (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEVV

            KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEV

          ENDDO
        ENDDO

      ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations only 4 points cubic
!              interpolations are used.

      IF (KWIS.EQ.103) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
            ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
            ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
            ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

            PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
            PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
            PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

            ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
            ILO   =INT(ZLO )
            PDLO(JROF,JLEV,0)=ZLO -REAL(ILO )
            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3)

            ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1

            KLEV(JROF,JLEV)=ILEVV
            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &       (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

            KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEVV

            KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEV

          ENDDO
          DO JROF=KSTART,KPROF
            ILEVV=KLEV(JROF,JLEV)
            IF(ILEVV.GE.1.AND.ILEVV.LE.KFLEV-3) THEN
              ZD1=PLEV(JROF,JLEV)-PVETAF(ILEVV  )
              ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
              ZD3=PLEV(JROF,JLEV)-PVETAF(ILEVV+2)
              ZD4=PLEV(JROF,JLEV)-PVETAF(ILEVV+3)
              PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*PVCUICO(2,ILEVV)
              PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*PVCUICO(3,ILEVV)
              PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *PVCUICO(4,ILEVV)
            ELSE
              PVINTW(JROF,JLEV,2)=1.-PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,4)=0.
            ENDIF
          ENDDO
        ENDDO

      ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).
!              For vertical interpolations 4 points cubic
!              interpolations and Hermite cubic interpolations are used.

      IF (KWIS.EQ.104) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV

          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN

          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
            ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
            ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
            ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

            PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
            PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
            PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

            ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
            ILO   =INT(ZLO )
            PDLO(JROF,JLEV,0)=ZLO -REAL(ILO )
            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3)

            ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1

            KLEV(JROF,JLEV)=ILEVV
            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &       (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

            ZDVER=PDVER(JROF,JLEV)
            PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
            PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
            PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
            PHVW(JROF,JLEV,4)=FHLO4(ZDVER)

            KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEVV

            KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEV

          ENDDO

          DO JROF=KSTART,KPROF
            ILEVV=KLEV(JROF,JLEV)
            IF(ILEVV.GE.1.AND.ILEVV.LE.KFLEV-3) THEN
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
              PVDERW(JROF,JLEV,1,1)=0.5*ZNUM/ZDEN1
              PVDERW(JROF,JLEV,2,1)=0.5*ZNUM/ZDEN1
              PVDERW(JROF,JLEV,1,2)=0.5*ZNUM/ZDEN2
              PVDERW(JROF,JLEV,2,2)=0.5*ZNUM/ZDEN2
            ELSEIF (ILEVV.EQ.0) THEN
              PVINTW(JROF,JLEV,2)=1.-PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,4)=0.
              ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
              ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
              ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
              PVDERW(JROF,JLEV,1,1)=0.
              PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
              PVDERW(JROF,JLEV,1,2)=0.5*ZNUM/ZDEN2
              PVDERW(JROF,JLEV,2,2)=0.5*ZNUM/ZDEN2
            ELSEIF (ILEVV.EQ.KFLEV-2) THEN
              PVINTW(JROF,JLEV,2)=1.-PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
              PVINTW(JROF,JLEV,4)=0.
              ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
              ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
              ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
              PVDERW(JROF,JLEV,1,1)=0.5*ZNUM/ZDEN1
              PVDERW(JROF,JLEV,2,1)=0.5*ZNUM/ZDEN1
              PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
              PVDERW(JROF,JLEV,2,2)=0.
            ENDIF
          ENDDO

        ENDDO

      ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------


!        2.01  Coordinates and weights for bilinear interpolations.

      IF (KWIS.EQ.201) THEN

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT5(JROF,JLEV))-
     &       1.5)
            PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)  /
     &        (PLATI(ILA+2)-PLATI(ILA+1))

            ZLO1  =PLON5(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ZLO2  =PLON5(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*PLSDEPI(ILA+2)  

            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*ILEV

          ENDDO
        ENDDO

      ENDIF


!        2.03  Coordinates and weights for 12 points interpolations.

      IF (KWIS.EQ.203) THEN

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT5(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT5(JROF,JLEV))-
     &       1.5)
            PDLAT5(JROF,JLEV)=(PLAT5(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV) /
     &       (PLATI(ILA+2)-PLATI(ILA+1))

            ZDA   =PLAT5(JROF,JLEV)-PLATI(ILA)
            ZDB   =PLAT5(JROF,JLEV)-PLATI(ILA+1)
            ZDC   =PLAT5(JROF,JLEV)-PLATI(ILA+2)
            ZDD   =PLAT5(JROF,JLEV)-PLATI(ILA+3)

            PCLA5(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
            PCLA5(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
            PCLA5(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

            PCLA(JROF,JLEV,2)=
     &         (ZDA*(ZDC+ZDD)+ZDC*ZDD)*PLAT(JROF,JLEV)*PIPI0(ILA+1)
            PCLA(JROF,JLEV,3)=
     &         (ZDA*(ZDB+ZDD)+ZDB*ZDD)*PLAT(JROF,JLEV)*PIPI1(ILA+1)
            PCLA(JROF,JLEV,4)=
     &         (ZDA*(ZDB+ZDC)+ZDB*ZDC)*PLAT(JROF,JLEV)*PIPI2(ILA+1)

            ZLO   =PLON5(JROF,JLEV)*PLSDEPI(ILA  )
            ILO   =INT(ZLO )
            PDLO5(JROF,JLEV,0)=ZLO -REAL(ILO )
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)*PLSDEPI(ILA  )
            ZLO1  =PLON5(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO5(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ZLO2  =PLON5(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO5(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            PDLO(JROF,JLEV,2)=PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ZLO3  =PLON5(JROF,JLEV)*PLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            PDLO5(JROF,JLEV,3)=ZLO3-REAL(ILO3)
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
      IF (KWIS.EQ.204) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
            ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
            ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
            ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

            PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
            PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
            PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

            ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
            ILO   =INT(ZLO )
            PDLO(JROF,JLEV,0)=ZLO -REAL(ILO )
            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3)

            ILEV  =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEV BY +/-1 IF NECESSARY:
            IF(PLEV(JROF,JLEV).LT.PVETAF(ILEV)) THEN
              ILEVM1=MAX(ILEV-1,1)
              IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)).LT.
     &         PVETAF(ILEV)-PLEV(JROF,JLEV)) ILEV=ILEVM1
            ELSE
              ILEVP1=MIN(ILEV+1,KFLEV)
              IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)).LT.
     &         PLEV(JROF,JLEV)-PVETAF(ILEV)) ILEV=ILEVP1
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
      IF (KWIS.EQ.205) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            IZLAT =INT(P4JP*(PIS2-PLAT(JROF,JLEV))+0.75)-NFRSTLOFF
            ILA   =IZLAT+NINT(SIGN(0.5,PLATI(IZLAT)-PLAT(JROF,JLEV))-
     &       1.5)
            PDLAT(JROF,JLEV)=(PLAT(JROF,JLEV)-PLATI(ILA+1))
     &       /(PLATI(ILA+2)-PLATI(ILA+1))

            ZDA   =PLAT(JROF,JLEV)-PLATI(ILA)
            ZDB   =PLAT(JROF,JLEV)-PLATI(ILA+1)
            ZDC   =PLAT(JROF,JLEV)-PLATI(ILA+2)
            ZDD   =PLAT(JROF,JLEV)-PLATI(ILA+3)

            PCLA(JROF,JLEV,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
            PCLA(JROF,JLEV,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
            PCLA(JROF,JLEV,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

            ZLO   =PLON(JROF,JLEV)*PLSDEPI(ILA  )
            ILO   =INT(ZLO )
            PDLO(JROF,JLEV,0)=ZLO -REAL(ILO )
            ZLO1  =PLON(JROF,JLEV)*PLSDEPI(ILA+1)
            ILO1  =INT(ZLO1)
            PDLO(JROF,JLEV,1)=ZLO1-REAL(ILO1)
            ZLO2  =PLON(JROF,JLEV)*PLSDEPI(ILA+2)
            ILO2  =INT(ZLO2)
            PDLO(JROF,JLEV,2)=ZLO2-REAL(ILO2)
            ZLO3  =PLON(JROF,JLEV)*PLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            PDLO(JROF,JLEV,3)=ZLO3-REAL(ILO3)

            ILEVV =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEVV BY +/-1 IF NECESSARY:
            IF(PLEV(JROF,JLEV).LT.PVETAF(ILEVV)) THEN
              ILEVM1=MAX(ILEVV-1,1)
              IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)).LT.
     &         PVETAF(ILEVV)-PLEV(JROF,JLEV)) ILEVV=ILEVM1
            ELSE
              ILEVP1=MIN(ILEVV+1,KFLEV)
              IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)).LT.
     &         PLEV(JROF,JLEV)-PVETAF(ILEVV)) ILEVV=ILEVP1
            ENDIF

            KL0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEVV

            KLH0(JROF,JLEV,0)=IADDR(ILA  )+NSLEXT(ILO ,ILA  )+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,1)=IADDR(ILA+1)+NSLEXT(ILO1,ILA+1)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA+2)+NSLEXT(ILO2,ILA+2)+KPROMA*
     &       ILEV
            KLH0(JROF,JLEV,3)=IADDR(ILA+3)+NSLEXT(ILO3,ILA+3)+KPROMA*
     &       ILEV

          ENDDO
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE LASCAWTL
