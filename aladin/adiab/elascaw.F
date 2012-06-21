!ocl list_copy(32,IADDR)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
      SUBROUTINE ELASCAW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX
     &                  ,KDLUN,KDLUX,KDGUN,KDGUX
     &                  ,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,KHVI
     &                  ,PLON,PLAT,PLEV
     &                  ,PVETAF,PVETAH,KVAUTF,KVAUTN
     &                  ,PVCUICO,KRLEVX,PVRLEVX
     &                  ,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW
     &                  ,PVDERW,PHVW,PIL)


      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF

#ifdef DOC
!**** *ELASCAW  -  semi-Lagrangian scheme:
!                 Storage of Coordinates And Weights.
!                 ALADIN version

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the coordinates of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.

!**   Interface.
!     ----------
!        *CALL* *ELASCAW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX
!                       ,KDLUN,KDLUX,KDGUN,KDGUX
!                       ,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR
!                       ,PLON,PLAT,PLEV
!                       ,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
!                       ,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW,PIL
!                       )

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
!          KDLUN   - the right edge of C+I zone of LAM area
!          KDLUX   - the left  edge of C+I zone of LAM area
!          KDGUN   - the bottom edge of C+I zone of LAM area
!          KDGUX   - the upper  edge of C+I zone of LAM area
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
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUN;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSA;NDGEN>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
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
!          PIL     - needed for cubic Hermite interpolations.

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
!        M. JANOUSEK, after the subroutine LASCAW written by K. YESSAD
!        METEO-FRANCE, CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : MARCH 1994.
!        Modifications: 17.01. 1995: by Radmila: phasing with cy13
!                                                optimization of calcul
!                       22.11.96 M. EL ABED phasing with cy15t4
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGLN:KGLX)
      INTEGER KBUFP(KGLN:KGLX)
      REAL PLON(KPROMB,KFLEV)
      REAL PLAT(KPROMB,KFLEV)
      REAL PLEV(KPROMB,KFLEV)
      REAL PVETAF(0:KFLEV+1)
      REAL PVETAH(0:KFLEV)
      INTEGER KVAUTF(0:KRLEVX)
      INTEGER KVAUTN(0:KRLEVX)
      REAL PVCUICO(4,0:KFLEV-1)
!     OUTPUT:
      REAL PDLAT(KPROMB,KFLEV)
      REAL PCLA (KPROMB,KFLEV,2:4)
      REAL PDLO (KPROMB,KFLEV,0:3)
      INTEGER KL0 (KPROMB,KFLEV,0:3)
      INTEGER KLH0(KPROMB,KFLEV,0:3)
      INTEGER KLEV(KPROMB,KFLEV)
      REAL PDVER(KPROMB,KFLEV)
      REAL PVINTW(KPROMB,KFLEV,2:4)
      REAL PVDERW(KPROMB,KFLEV,2*KHVI,2*KHVI)
      REAL PHVW(KPROMB,KFLEV,4*KHVI)
      REAL PIL  (KPROMB,KFLEV,4)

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

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

      IDLUN1=KDLUN-1
      IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

      IF (KWIS.EQ.101) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ILO=INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

            ILEV  =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEV+2)).GT.0.0) ILEV=ILEV+1

            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEV+1))/
     &                      (PVETAF(ILEV+2)-PVETAF(ILEV+1))

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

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

            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ILO=INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

            ILEVV =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1
            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &                      (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEVV

            KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

          ENDDO
        ENDDO


      ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

      IF (KWIS.EQ.103) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF
            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ZDA=PLAT(JROF,JLEV)-REAL(ILAG)
            ZDB=ZDA-1.
            ZDC=ZDA-2.
            ZDD=ZDA-3.
            PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.
            PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.
            PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6.

            ILO=INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

            ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1

            KLEV(JROF,JLEV)=ILEVV
            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &                      (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILA3=ILA+3
            ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
            ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEVV

            KLH0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
            KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
            KLH0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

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

      IF (KWIS.EQ.104) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF
            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ZDA=PLAT(JROF,JLEV)-REAL(ILAG)
            ZDB=ZDA-1.
            ZDC=ZDA-2.
            ZDD=ZDA-3.
            PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.
            PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.
            PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6.

            ILO=INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

            ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
            IF(ILEVV.LT.IFLVM2.AND.
     &       (PLEV(JROF,JLEV)-PVETAF(ILEVV+2)).GT.0.0) ILEVV=ILEVV+1

            KLEV(JROF,JLEV)=ILEVV
            PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/
     &                      (PVETAF(ILEVV+2)-PVETAF(ILEVV+1))
            ZDVER=PDVER(JROF,JLEV)
            PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
            PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
            PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
            PHVW(JROF,JLEV,4)=FHLO4(ZDVER)


            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILA3=ILA+3
            ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
            ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEVV

            KLH0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
            KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
            KLH0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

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

            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ILO=INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

          ENDDO
        ENDDO

      ENDIF

!        2.02  Coordinates and weights for horizontal cubic Hermite
!              interpolations.

      IF (KWIS.EQ.202) THEN

        CALL ABOR1
!   Aladin case hasn't been implemented yet.

      ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

      IF (KWIS.EQ.203) THEN

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ZDA=PLAT(JROF,JLEV)-REAL(ILAG)
            ZDB=ZDA-1.
            ZDC=ZDA-2.
            ZDD=ZDA-3.
            PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.
            PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.
            PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6.

            ILO =INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILA3=ILA+3
            ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
            ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
            KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

          ENDDO
        ENDDO

      ENDIF

!        2.04  Coordinates and weights for 12 points interpolations.
!              3D terms in non interpolating vertical scheme.

      IF (KWIS.EQ.204) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF

            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ZDA=PLAT(JROF,JLEV)-REAL(ILAG)
            ZDB=ZDA-1.
            ZDC=ZDA-2.
            ZDD=ZDA-3.
            PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.
            PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.
            PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6.

            ILO =INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILA3=ILA+3
            ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
            ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
            KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

          ENDDO
        ENDDO

      ENDIF

!        2.05  12 points interpolation for 2D and 3D terms in the case
!              of non interpolating vertical scheme.

      IF (KWIS.EQ.205) THEN

        ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

        DO JLEV=1,KFLEV
          IF (KHOR.EQ.0) ILEV=JLEV
          IF (KHOR.EQ.1) ILEV=KFLDN
          DO JROF=KSTART,KPROF

            ILAG=INT(PLAT(JROF,JLEV))-1 
            ILA=ILAG - NFRSTLOFF
            PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1)
            ZDA=PLAT(JROF,JLEV)-REAL(ILAG)
            ZDB=ZDA-1.
            ZDC=ZDA-2.
            ZDD=ZDA-3.
            PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.
            PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.
            PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6.

            ILO =INT(PLON(JROF,JLEV))-1
            PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1)
            PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
            PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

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

            ILA1=ILA+1
            ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
            ILA2=ILA+2
            ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
            ILA3=ILA+3
            ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
            ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
            ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
            KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEVV
            KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEVV
            KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEVV
            KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEVV

          ENDDO
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE ELASCAW
