      SUBROUTINE ECORDON(KDGL1,KDGSA1,KDGEN1,KXLON1,KNLOP1,PSINLA1,
     &                   KTYP1,PSLAP1,PCLOP1,PSLOP1,PCDIL1,
     &                   PNA1,PEA1,
     &                   KDLUN,KDLUX,KDGUN,KDGUX,PDELX,PDELY,
     &                   PLAT,PLONG,KLEN)

!**** *ECORDON*  - CORDON of coordinates of the ALADIN grid

!     Purpose.
!     --------
!           Routine computes positioning of the output grid points in
!       the input grid point network. It is preparation for horizontal
!       interpolation ARPEGE -> ALADIN: input information for routine
!       HORIBL. At the same time, the ALADIN's compass is calculated
!       for points of the input ARPEGE grid

!**   Interface.
!     ----------
!     *CALL      ECORDON(KDGL1,KDGSA1,KDGEN1,KXLON1,KNLOP1,PSINLA1,
!    S                   KTYP1,PSLAP1,PCLOP1,PSLOP1,PCDIL1,
!    S                   PNA1,PEA1,
!    S                   KDLUN,KDLUX,KDGUN,KDGUX,PDELX,PDELY,
!    S                   PLAT,PLONG,KLEN)

!        Explicit arguments :
!        --------------------
!        Input:  first geometry:

!        KDGL1      :     Number of latitudes without poles
!        KDGSA1     :     Index of the first latitude in *FA*
!        KDGEN1     :     Index of the last latitude in *FA*
!        KXLON1     :     Maximal number of longitudes on a parallel
!        KNLOP1     :     Number of longitudes on parallel
!        PSINLA1    :     Sinus of latitudes
!        KTYP1      :     Type of transform
!        PSLAP1     :     Sinus of latitude of pole of dilatation
!        PCLOP1     :     Cosinus of longitude of pole of dilatation
!        PSLOP1     :     Sinus of longitude of pole of dilatation
!        PCDIL1     :     Stretching factor

!        Input:  second geometry:

!        KDLUN      :     First index in x for C+I domain
!        KDLUX      :     Last  index in x for C+I domain
!        KDGUN      :     First index in y for C+I domain
!        KDGUX      :     Last  index in y for C+I domain
!        PDELX      :     Resolution in x
!        PDELY      :     Resolution in y

!        Output:

!        PLAT       :     Latitudes of output points
!                         in first geometry
!        PLONG      :     Longitudes of "output" points
!                         in first geometry
!        KLEN       :     Real length of the vector carrying the
!                         sequence of "output" points
!        PNA1       :     Projection of geog. North on x as these points
!                         are in Aladin's geometry
!        PEA1       :     Projection of geog. North on y as these points
!                         are in Aladin's geometry

!        Implicit arguments :
!        --------------------
!        YOMCST
!        YOMCT0
!        YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        TRACARE
!        TRARECA
!        EGGRVS
!        EGGDIR

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-06-01
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)


      REAL     PSINLA1(KDGSA1:KDGEN1)
      INTEGER  KNLOP1 (KDGSA1:KDGEN1)

      REAL     PNA1   (KXLON1,KDGL1)
      REAL     PEA1   (KXLON1,KDGL1)

      REAL     PLAT ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL     PLONG((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))

!*    Local arrays:

      REAL ZSLAC1 (KDGL1*KXLON1)
      REAL ZSLOC1 (KDGL1*KXLON1)
      REAL ZCLOC1 (KDGL1*KXLON1)

      REAL ZSLAR1 (KDGL1*KXLON1)
      REAL ZSLOR1 (KDGL1*KXLON1)
      REAL ZCLOR1 (KDGL1*KXLON1)

      REAL ZLATR1 (KDGL1*KXLON1),    ZLONR1(KDGL1*KXLON1)

      REAL ZSLAC2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZSLOC2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZCLOC2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))

      REAL ZSLAR2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZSLOR2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZCLOR2 ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))

      REAL ZMAP  ((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZGNORX((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))
      REAL ZGNORY((KDLUX-KDLUN+1)*(KDGUX-KDGUN+1))


!*** Arpege global collocation grid ...


!     ZSLAC1        Sinus of latitudes at the virtual sphere
!     ZSLOC1        Sinus of longitudes       - " -
!     ZCLOC1        Cosinus of longitudes     - " -

!     ZSLAR1        Sinus of latitudes at the "real" sphere
!     ZSLOR1        Sinus of longitudes       - " -
!     ZCLOR1        Cosinus of longitudes     - " -

!     ZLATR         Latitudes at the "real" sphere
!     ZLONR         Longitudes       - " -

!*** Aladin's landing in the virtual global Arpege grid ...

!     ZSLAC2        Sinus of latitudes at the virtual sphere
!     ZSLOC2        Sinus of longitudes       - " -
!     ZCLOC2        Cosinus of longitudes     - " -

!*** Aladin's geographical positioning ...

!     ZSLAR2        Sinus of latitudes at the "real" sphere
!     ZSLOR2        Sinus of longitudes       - " -
!     ZCLOR2        Cosinus of longitudes     - " -

!     ZMAP          Map factor function on Aladin's grid
!     ZGNORX        Projection of North on x  - " -
!     ZGNORY        Projection of North on y  - " -

!      -----------------------------------------------------------
!      !!! WARNING !!!
!      The "cordon" is taken just for meteorologically meaningfull
!      domain of ALADIN: C + I
!                                                        !!!
!      -----------------------------------------------------------

!*       1.    Compute geographical coordinates of Aladin's grid
!              -------------------------------------------------


      ZSTRAZ = 1E-12

      INDEX = 1
      DO JY = KDGUN, KDGUX
        DO JX = KDLUN, KDLUX
          PLAT (INDEX) = REAL(JY-KDGUN)*PDELY
          PLONG(INDEX) = REAL(JX-KDLUN)*PDELX
          INDEX = INDEX + 1
        ENDDO
      ENDDO

      ILEN2 = INDEX - 1

      CALL EGGRVS(RPI,RA,PDELX,PDELY,ILEN2,1,ILEN2,NULOUT,
     &            PLONG,PLAT,ZMAP,ZGNORX,ZGNORY)


!      -----------------------------------------------------------

!*       2.    Compute Aladin's compas on the original Arpege grid
!              ---------------------------------------------------


!*             Prepare arguments for TRACARE

      INDEX = 1
      DO JLAT = 1, KDGL1
        DO JLON = 1, KNLOP1(JLAT)
          ZXX = REAL(JLON-1)*2*RPI/REAL(KNLOP1(JLAT))
          ZSLAC1(INDEX) = PSINLA1(JLAT)
          ZSLOC1(INDEX) = SIN(ZXX)
          ZCLOC1(INDEX) = COS(ZXX)
          INDEX = INDEX+1
        ENDDO
      ENDDO

      ILEN1 = INDEX - 1

      ZSLAP = PSLAP1
      ZCLAP = SQRT(1.-PSLAP1*PSLAP1)
      ZSLOP = PSLOP1
      ZCLOP = PCLOP1
      ZCODIL= PCDIL1
      ITYP  = KTYP1

!*        Compute geographical coordinates of original Arpege grid

      CALL TRACARE(ZSLAC1,ZSLOC1,ZCLOC1,ZSLAR1,ZSLOR1,ZCLOR1,ILEN1
     &            ,ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZCODIL,ITYP)

      DO JLEN = 1, ILEN1
        ZLATR1(JLEN) = ASIN(ZSLAR1(JLEN))
        ZRAD=ASIN(ZSLOR1(JLEN))
        IF(ZCLOR1(JLEN).LT.0.) ZRAD=RPI-ZRAD
        IF(ZRAD.LT.0.) ZRAD=ZRAD+2*RPI
        ZLONR1(JLEN)=ZRAD
      ENDDO

!*             Compass ...

      CALL EGGDIR (RPI, RA, PDELX, PDELY, ILEN1,
     &  1, ILEN1, NULOUT, ZLONR1, ZLATR1)

      CALL EGGRVS(RPI,RA,PDELX,PDELY,ILEN1,1,ILEN1,NULOUT,
     &            ZLONR1,ZLATR1,ZCLOC1,ZSLOC1,ZSLAC1)

      INDEX = 0
      DO JLAT = 1, KDGL1
        DO JLON = 1, KNLOP1(JLAT)
          PNA1(JLON,JLAT) =  ZSLAC1(INDEX+JLON)
          PEA1(JLON,JLAT) =  ZSLOC1(INDEX+JLON)
        ENDDO
        INDEX = INDEX + KNLOP1(JLAT)
      ENDDO


! *** Fill the compass provisionally, according to PERIDOT domain,
!     just for the first tests.

!     ZLONG0 = RPI*1./18.
!     INDEX = 0
!     DO 215 JLAT = 1, KDGL1
!     DO 214 JLON = 1, KNLOP1(JLAT)
!     PNA1(JLON,JLAT) =  COS(ZLONR1(INDEX+JLON)-ZLONG0)
!     PEA1(JLON,JLAT) = -SIN(ZLONR1(INDEX+JLON)-ZLONG0)
!214  CONTINUE
!     INDEX = INDEX + KNLOP1(JLAT)
!215  CONTINUE


!     --------------------------------------------------------------

!*       3.    Compute Aladin's landing at the original Arpege grid
!              ----------------------------------------------------


!*             Prepare arguments for TRARECA

      DO JLEN = 1, ILEN2
        ZSLAR2(JLEN) = SIN(PLAT(JLEN))
        ZSLOR2(JLEN) = SIN(PLONG(JLEN))
        ZCLOR2(JLEN) = COS(PLONG(JLEN))
      ENDDO

      CALL TRARECA(ZSLAC2,ZSLOC2,ZCLOC2,ZSLAR2,ZSLOR2,ZCLOR2,ILEN2
     &            ,ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZCODIL,ITYP)

      DO JLEN = 1, ILEN2
        ZRAD=ASIN(ZSLOC2(JLEN))
        IF(ZCLOC2(JLEN).LT.0.) ZRAD=RPI-ZRAD
        IF(ZRAD.LT.0.) ZRAD=ZRAD+2*RPI
        PLONG(JLEN)=ZRAD
        PLAT(JLEN)=ASIN(ZSLAC2(JLEN))
      ENDDO

      KLEN=ILEN2

      RETURN
      END SUBROUTINE ECORDON
