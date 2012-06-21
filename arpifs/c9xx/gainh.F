      SUBROUTINE GAINH(KDGL,KDGSA,KDGEN,KNXLON,KNLOPA,PSINLA,LDPOLE,
     &                 PEPSIH,PCHIH,PTH,PQH,PEPSH,POROH,PTSH,PTDH,PSNIH,
     &                 PWSH,PWDH,PSWH,PTCH,PWCH,KFLEV,PCLAT,PCLONG,KLEN,
     &                 KCLIMA,KOROG,LDSPCH,LDFIOR,LDANISO,PWSMAX1,
     &                 PWDMAX1,PWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2,
     &                 PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &                 PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

!**** *GAINH*  - Grid-point Array INterpolation - HORIBL

!     Purpose.
!     --------
!           Reads grid point arrays from the file *FA1 GRID*. Then the
!       routine HORIBL acts on them making horizontal interpolation
!       to the output grid. Results are kept in 2D global arrays
!       for surface variables.

!**   Interface.
!     ----------
!        *CALL* *GAINH(KDGL,KDGSA,KDGEN,KNXLON,KNLOPA,PSINLA,LDPOLE,
!    S                 PEPSIH,PCHIH,PTH,PQH,PEPSH,POROH,PTSH,PTDH,PSNIH,
!    S                 PWSH,PWDH,PSWH,PTCH,PWCH,KFLEV,PCLAT,PCLONG,KLEN,
!    S                 KCLIMA,KOROG,LDSPCH,LDFIOR,LDANISO,PWSMAX1,
!    S                 PWDMAX1,PWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2)

!        Explicit arguments :
!        --------------------
!        Characteristics of first geometry:

!        KDGL       :     Number of latitudes without poles in *FA*
!        KDGSA      :     Index of the first latitude in *FA*
!        KDGEN      :     Index of the last latitude in *FA*
!        KNXLON     :     Maximal number of longitudes on a parallel
!        KNLOPA     :     Number of longitudes on parallel
!        PSINLA     :     Sinus of latitudes
!        LDPOLE     :     .TRUE. if the poles are in *FA* a vice versa
!        PEPSIH      :     Stream function horizontally interpolated
!        PCHIH      :     Velocity potential         -"-
!        PTH        :     Temperature                -"-
!        PQH        :     Mixing ratio               -"-
!        PEPSH       :     Surface pressure           -"-
!        POROH      :     Orography                  -"-
!        PTSH       :     Surface temperature        -"-
!        PTDH       :     Deep soil temperature      -"-
!        PSNIH      :     Snow cover                 -"-
!        PWSH       :     Soil moisture              -"-
!        PWDH       :     Deep soil moisture         -"-
!        PSWH       :     Skin water                 -"-
!        PTCH       :     "Clim" soil temperature    -"-
!        PWCH       :     "Clim" soil water          -"-
!        KFLEV      :     Number of vertical levels
!        PCLAT      :     Sinus latitudes of output grid-points
!        PCLONG     :     Longitudes of output grid-points
!        KLEN       :     Length of output grid-point string
!        KCLIMA     :     Swich key for climatology
!        KOROG      :     Swich key for orography
!                         *FA1* and *climatology 1*
!        LDSPCH     :     .TRUE. : specific humidity interpolated
!                         .FALSE.: relative        -"-
!        LDFIOR     :     .TRUE. if outside orography file contains
!                         the poles and vice versa
!        LDANISO    :     .TRUE. if the user knows that he can (and
!                         wants) to get non dummy s.g.s. orography
!                         anisotropy and orientation
!        PWSMAX1    :     Maximum value of soil moisture 1
!        PWDMAX1    :     Maximum value of deep soil moisture 1
!        PWCMAX1    :     Maximum value of "clim" soil moisture 1
!        PWSMAX2    :     Maximum value of soil moisture 2
!        PWDMAX2    :     Maximum value of deep soil moisture 2
!        PWCMAX2    :     Maximum value of "clim" soil moisture 2

!        Implicit arguments :
!        --------------------

!        PARDIM
!        YOMLUN
!        YOMDIM
!        YOMDPHY
!        YOMCST
!        YOMGEM
!        YOMLAP
!        YOMCT0
!        YOMGT0
!        YOMGT1
!        YOMGP0
!        YOMGPD
!        YOMGC
!        YOMRIP
!        YOMCT1
!        YOMDAG
!        YOMOP
!        YOMPHY
!        YOEPHY
!        FCTTRM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        HORIBL
!        FACILE
!        SPEREESM
!        REESPESM

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 91-11-19
!        Modified : 93-01-14 M. Hortal ECMWF
!        Modified : 93-05-29 R. Bubnova: anisotropy and orientation of
!                            s.g.s. orography interpolated when NCLIMA=0
!        Modified : 95-06-06 L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NINIGG   ,NULCL1   ,NULCL2
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NSPEC2
      USE YOMCST   , ONLY : RG       ,RV       ,RCPV     ,RETV     ,
     &            RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,
     &            RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,
     &            RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMGC    , ONLY : GNORDL   ,GNORDM   ,OROG
      USE YOMPHY   , ONLY : LREASUR
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMPHYDS , ONLY : CSOILB   ,CSNOWG   ,CRESVR   ,CVARSF

      IMPLICIT LOGICAL(L)


      REAL     PSINLA(KDGSA:KDGEN)
      INTEGER  KNLOPA(KDGSA:KDGEN)

      REAL PCLAT(KLEN), PCLONG(KLEN)

      REAL PEPSIH(NDGL*NDLON,KFLEV)
      REAL PCHIH(NDGL*NDLON,KFLEV)
      REAL PTH  (NDGL*NDLON,KFLEV)
      REAL PQH  (NDGL*NDLON,KFLEV)

      REAL PEPSH (NDGL*NDLON),             POROH(NDGL*NDLON)
      REAL PTSH (NDGL*NDLON),             PTDH (NDGL*NDLON)
      REAL PWSH (NDGL*NDLON),             PWDH (NDGL*NDLON)
      REAL PSNIH(NDGL*NDLON),             PSWH (NDGL*NDLON)
      REAL PTCH (NDGL*NDLON),             PWCH (NDGL*NDLON)

      REAL PTS(0:NDLSM,NDGSA:NDGEN),     PWS(0:NDLSM,NDGSA:NDGEN)
      REAL PTP(0:NDLSM,NDGSA:NDGEN),     PWP(0:NDLSM,NDGSA:NDGEN)
      REAL PSNS(0:NDLSM,NDGSA:NDGEN),    PGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL PALBF(0:NDLSM,NDGSA:NDGEN),   PEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL PGETRL(0:NDLSM,NDGSA:NDGEN),  PITM(0:NDLSM,NDGSA:NDGEN)
      REAL PVEG(0:NDLSM,NDGSA:NDGEN),    PVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL PVRLDI(0:NDLSM,NDGSA:NDGEN),  PVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL PWL(0:NDLSM,NDGSA:NDGEN),     PTPC(0:NDLSM,NDGSA:NDGEN)
      REAL PWPC(0:NDLSM,NDGSA:NDGEN)

!*    Local arrays:

      REAL ZHORIN(0:KNXLON+2,-1:KDGL+2)
      REAL ZTSHOR(0:KNXLON+2,-1:KDGL+2)
      REAL ZLSM1 (0:KNXLON+2,-1:KDGL+2)

      REAL ZREAL1(KNXLON*(KDGL+2)),     ZANISO(KNXLON*(KDGL+2))
      REAL ZTENK (KNXLON*(KDGL+2))
      REAL ZREAL2(NDLON*(NDGL+2))

      REAL ZREEL(NBDYSZ)

      REAL ZSPEC(NSPEC2)

      REAL ZTS2  (NDGL*NDLON),       ZLSM2(NDGL*NDLON)
      REAL ZWORK (NDGL*NDLON),       ZTEMG(NDGL*NDLON)

      CHARACTER*4 CLPREF

!     ZTSHOR        Surface temperature   ... for HORIBL
!     ZLSM1         Land sea mask         ... read from *FA1 GRID*
!     ZREAL1        Working array             for geometry *FA1 GRID*

!     ZTS2          Surface temperature   ... for  *FA2*
!     ZLSM2         Land sea mask         ... read from clim. 2
!     ZWORK         Working array
!      -----------------------------------------------------------

#include "fcttrm.h"

!      -----------------------------------------------------------


!*       1.    Read 2D fields and Interpolate them.
!              ------------------------------------


      IF(LDPOLE) THEN
        IDEB1= 0
        IFIN1= KDGL+1
      ELSE
        IDEB1= 1
        IFIN1= KDGL
      ENDIF

      IF(LRPOLE.AND.NDGSA.LE.0) THEN
        IDEB2= 0
        IFIN2= NDGL+1
      ELSE
        IDEB2= 1
        IFIN2= NDGL
      ENDIF

      WRITE(UNIT=NULOUT,FMT='(A45)')
     & ' GRID POINT INITIAL DATA TO BE READ FROM FILE  '

 101  FORMAT(8D10.3/8D10.3)

      ILEN2 = KLEN
      IDGSA = KDGSA
      IDGEN = KDGEN

      DO JL = 1, ILEN2
        ZLSM2(JL) = 0.
        ZTS2 (JL) = 0.
        PEPSH (JL) = 0.
        POROH(JL) = 0.
        ZWORK(JL) = 0.
      ENDDO

      DO J = 1,NBDYSZ
        ZREEL(J) = 0.
      ENDDO

      ILEN1=0
      DO JGL=IDEB1,IFIN1
        ILEN1=ILEN1+KNLOPA(JGL)
      ENDDO

      IF (LREASUR) THEN
!       (sorry doctor)

!*    1.1   Surface temperature and Land sea mask

        CALL FACILE(IREP,NINIGG,CRESVR(1)(1:4),1,CRESVR(1)(5:),
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ZTSHOR(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        CALL FACILE(IREP,NINIGG,CVARSF(5)(1:4),1,CVARSF(5)(5:),
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZLSM1(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IF(KCLIMA.EQ.0) THEN

!*    Provisional Interpolation of Land Sea Mask

          IBINL = 0
          IVEKT = 0
          ILSM = 0

          CALL HORIBL(ZLSM1,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZWORK,ILSM,IBINL,IVEKT,
     &     ZLSM2,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              ZLSM2(INDEX +JLON) = MAX(0.,SIGN(1.,ZLSM2(INDEX+JLON)-
     &         0.5))
              PITM(JLON,JLAT) = ZLSM2(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ELSE
          CALL FACILE(IREP,NULCL2,CVARSF(5)(1:4),1,CVARSF(5)(5:),
     &     ZREAL2,.FALSE.)

          INDEX = NLOEN(1)
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              ZLSM2(INDEX +JLON - NLOEN(1)) = ZREAL2(INDEX+JLON)
              PITM(JLON,JLAT) = ZREAL2(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

          IF(LRPOLE.AND.NDGSA.LE.0) THEN

            ZMEANN = 0.
            DO JLON = 1, NLOEN(1)
              ZMEANN = ZMEANN + ZREAL2(JLON)
            ENDDO

            ZMEANN=REAL(NLOEN(1))*MAX(0.,SIGN(1.,ZMEANN
     &             -0.5*REAL(NLOEN(1))))

            DO JLON = 1, NLOEN(1)
              PITM(JLON,0) = ZMEANN/NLOEN(1)
            ENDDO

            ZMEANS = 0.
            DO JLON = 1, NLOEN(NDGL)
              ZMEANS = ZMEANS + ZREAL2(INDEX+JLON)
            ENDDO

            ZMEANS=REAL(NLOEN(NDGL))*MAX(0.,SIGN(1.,ZMEANS
     &             -0.5*REAL(NLOEN(NDGL))))

            DO JLON = 1, NLOEN(NDGL)
              PITM(JLON,NDGL+1) = ZMEANS/NLOEN(NDGL)
            ENDDO
          ENDIF

        ENDIF

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZWORK,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZTS2,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PTS(JLON,JLAT) = ZTS2(INDEX+JLON)
            PTSH  (INDEX +JLON) = ZTS2(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CRESVR(1)(1:4),1,CRESVR(1)(5:),
     &     ZREAL1,.FALSE.)

          INDEX = KNLOPA(1)
          DO JLAT = 1, KDGL
            DO JLON = 1, KNLOPA(JLAT)
              ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PTS(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO
        ENDIF

!*    1.2   Soil moisture

        CALL FACILE(IREP,NINIGG,CRESVR(2)(1:4),1,CRESVR(2)(5:),
     &   ZREAL1,.FALSE.)

        PWSMAX1=0.
        DO JLEN = 1,ILEN1
          IF(ABS(ZREAL1(JLEN)).GT.PWSMAX1) PWSMAX1=ABS(ZREAL1(JLEN))
        ENDDO

        IF(PWSMAX2.LT.0) PWSMAX2 = PWSMAX1

        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)/PWSMAX1
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZCUT = MAX(0.,MIN(1.,ZWORK(INDEX+JLON)))*ZLSM2(INDEX+JLON) +
     &       1. - ZLSM2(INDEX+JLON)
            PWS(JLON,JLAT) = ZCUT + (1-KCLIMA)*(ZCUT*PWSMAX2 - ZCUT)
            ZCUT = ZWORK(INDEX+JLON)
            PWSH(INDEX+JLON) = ZCUT + (1-KCLIMA)*(ZCUT*PWSMAX2 - ZCUT)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,'SURF',1,'PROP.RMAX.EAU',ZREAL1,
     &     .FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PWS(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

!*    1.3   Deep soil temperature

        CALL FACILE(IREP,NINIGG,CSOILB(1,1)(1:4),1,CSOILB(1,1)(5:),
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PTP(JLON,JLAT) = ZWORK(INDEX+JLON) * ZLSM2(INDEX+JLON) +
     &       (1. - ZLSM2(INDEX+JLON))*PTS(JLON,JLAT)
            PTDH(INDEX+JLON) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CSOILB(1,1)(1:4),1,CSOILB(1,1)(5:),
     &     ZREAL1,.FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PTP(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

!*    1.4   Deep soil moisture

        CALL FACILE(IREP,NINIGG,CSOILB(1,2)(1:4),1,CSOILB(1,2)(5:),
     &   ZREAL1,.FALSE.)
        PWDMAX1=0.
        DO JLEN = 1,ILEN1
          IF(ABS(ZREAL1(JLEN)).GT.PWDMAX1) PWDMAX1=ABS(ZREAL1(JLEN))
        ENDDO

        IF(PWDMAX2.LT.0) PWDMAX2 = PWDMAX1

        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)/PWDMAX1
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZCUT = MAX(0.,MIN(1.,ZWORK(INDEX+JLON)))*ZLSM2(INDEX+JLON) +
     &       1. - ZLSM2(INDEX + JLON)
            PWP(JLON,JLAT) = ZCUT + (1-KCLIMA)*(ZCUT*PWDMAX2 - ZCUT)
            ZCUT = ZWORK(INDEX+JLON)
            PWDH(INDEX+JLON) = ZCUT + (1-KCLIMA)*(ZCUT*PWDMAX2 - ZCUT)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,'PROF',1,'PROP.RMAX.EAU',ZREAL1,
     &     .FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PWP(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

!*    1.5   Snow depth

        CALL FACILE(IREP,NINIGG,CSNOWG(1)(1:4),1,CSNOWG(1)(5:),
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PSNS(JLON,JLAT) = MAX(0.,ZWORK(INDEX+JLON))
     &       *ZLSM2(INDEX+JLON)*MAX(0.,SIGN(1.,RTT-ZTS2(INDEX+JLON)))
            PSNIH(INDEX+JLON)   = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CSNOWG(1)(1:4),1,CSNOWG(1)(5:),
     &     ZREAL1,.FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PSNS(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

      ENDIF

!*    1.6   Surface pressure
!           The log is interpolated for better consistency with Phis.

      CALL FACILE(IREP,NINIGG,'SURF',1,'PRESSURE',ZREAL1,
     &            .FALSE.)

      INDEX=0
      DO JGL=IDEB1,IFIN1
        DO JLON=1,KNLOPA(JGL)
          ZHORIN(JLON,JGL) = LOG(ZREAL1(INDEX+JLON))
        ENDDO
        INDEX=INDEX+KNLOPA(JGL)
      ENDDO

      IBINL = 0
      IVEKT = 0
      ILSM = 0

      CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &            ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &            ZWORK,PCLAT,PCLONG,ILEN2)

      INDEX = 0
      DO JLAT = 1, NDGL
        DO JLON = 1, NLOEN(JLAT)
          PEPSH(INDEX+JLON) = EXP(ZWORK(INDEX+JLON))
        ENDDO
        INDEX = INDEX+NLOEN(JLAT)
      ENDDO

!*    1.7   Orography

      CALL FACILE(IREP,NINIGG,'SURF',1,'GEOPOTENTIEL',ZREAL1,
     &       .FALSE.)

      INDEX=0
      DO JGL=IDEB1,IFIN1
        DO JLON=1,KNLOPA(JGL)
          ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
        ENDDO
        INDEX=INDEX+KNLOPA(JGL)
      ENDDO

      IBINL = 0
      IVEKT = 0
      ILSM = 0

      CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &            ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &            ZWORK,PCLAT,PCLONG,ILEN2)

      INDEX = 0
      DO JLAT = 1, NDGL
        DO JLON = 1, NLOEN(JLAT)
          POROH(INDEX+JLON) = ZWORK(INDEX+JLON)
          ZREEL(JLON+NSTAGP(JLAT))  = ZWORK(INDEX+JLON)
        ENDDO
        INDEX = INDEX+NLOEN(JLAT)
      ENDDO

!***  Fit orography spectrally ***

      CALL REESPESM(1,1,ZSPEC,ZREEL)

      CALL SPEREESM(1,1,ZSPEC,ZREEL,.FALSE.)

      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          OROG(JLON+NSTAGP(JGL))  = ZREEL(JLON+NSTAGP(JLAT))
        ENDDO
      ENDDO

      IF(KCLIMA.EQ.1) THEN

        CALL FACILE(IREP,NULCL1,'SURF',1,'GEOPOTENTIEL',ZREAL1,
     &   .FALSE.)

        INDEX=KNLOPA(1)
        DO JGL=1,KDGL
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 0

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            OROG(JLON+NSTAGP(JLAT)) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

      ENDIF

      IF (LEPHYS) THEN

!*       1.8/1.9 ECMWF Additional fields.

!          CALL FACILE(IREP,NINIGG,CSOILB(2,2)(1:4),1,
!      S               CSOILB(2,2)(5:),ZREAL1,.FALSE.)

        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
!        ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ZHORIN(JLON,JGL) = 0.
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PWL(JLON,JLAT) = MAX(0.,ZWORK (INDEX+JLON))
     &       * ZLSM2(INDEX+JLON)
            PSWH(INDEX+JLON) = ZWORK (INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CSOILB(2,2)(1:4),1,
     &     CSOILB(2,2)(5:),ZREAL1,.FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PWL(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF


        CALL FACILE(IREP,NINIGG,CSOILB(1,1)(1:4),1,CSOILB(1,1)(5:),
     &   ZREAL1,.FALSE.)

        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PTPC(JLON,JLAT) = ZWORK(INDEX+JLON)*ZLSM2(INDEX+JLON)
     &       +(1.-ZLSM2(INDEX+JLON))*PTS(JLON,JLAT)
            PTCH(INDEX+JLON) = ZWORK (INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CSOILB(1,1)(1:4),1,CSOILB(1,1)(5:),
     &     ZREAL1,.FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PTPC(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

        CALL FACILE(IREP,NINIGG,CSOILB(1,2)(1:4),1,CSOILB(1,2)(5:),
     &   ZREAL1,.FALSE.)
        PWCMAX1=0.
        DO JLEN = 1,ILEN1
          IF(ABS(ZREAL1(JLEN)).GT.PWCMAX1) PWCMAX1=ABS(ZREAL1(JLEN))
        ENDDO

        IF(PWCMAX2.LT.0) PWCMAX2 = PWCMAX1

        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)/PWCMAX1
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        ICLIMA=MIN(1,KCLIMA)
        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZCUT = MAX(0.,MIN(1.,ZWORK(INDEX+JLON)))*ZLSM2(INDEX+JLON)
     &       +1. - ZLSM2(INDEX + JLON)
            PWPC(JLON,JLAT) = ZCUT + (1-ICLIMA)*(ZCUT*PWCMAX2 - ZCUT)
            ZCUT = ZWORK(INDEX+JLON)
            PWCH(INDEX+JLON) = ZCUT + (1-ICLIMA)*(ZCUT*PWCMAX2 - ZCUT)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        IF(KCLIMA.EQ.1) THEN

          CALL FACILE(IREP,NULCL1,CSOILB(1,2)(1:4),1,CSOILB(1,2)(5:),
     &     ZREAL1,.FALSE.)

          INDEX=KNLOPA(1)
          DO JGL=1,KDGL
            DO JLON=1,KNLOPA(JGL)
              ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX=INDEX+KNLOPA(JGL)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PWPC(JLON,JLAT) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

      ENDIF

!      -----------------------------------------------------------


!*       2.    Read 3D fields and Interpolate them.
!              ------------------------------------


      IBINL = 0
      IVEKT = 0
      ILSM = 0

      DO JLEV=1,KFLEV

        WRITE(UNIT=CLPREF,FMT='(''G'',I3.3)') JLEV

!              STREAM FUNCTION

        CALL FACILE(IREP,NINIGG,CLPREF,JLEV,'STREAM.F',ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PEPSIH(INDEX+JLON,JLEV) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!              VELOCITY POTENTIAL

        CALL FACILE(IREP,NINIGG,CLPREF,JLEV,'VELOCITY.P',ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PCHIH(INDEX+JLON,JLEV) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!              TEMPERATURE

        CALL FACILE(IREP,NINIGG,CLPREF,JLEV,'TEMPERATURE',
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PTH(INDEX+JLON,JLEV) = ZWORK(INDEX+JLON)
!C    ZREEL(JLON+NSTAGP(JLAT)) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!              SPECIFIC HUMIDITY

        CALL FACILE(IREP,NINIGG,CLPREF,JLEV,'HUMI.SPECIF',
     &   ZREAL1,.FALSE.)
        INDEX=0
        DO JGL=IDEB1,IFIN1
          DO JLON=1,KNLOPA(JGL)
            ZHORIN(JLON,JGL) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX=INDEX+KNLOPA(JGL)
        ENDDO

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PQH(INDEX+JLON,JLEV) = ZWORK(INDEX+JLON)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

      ENDDO

      IF(KCLIMA.EQ.0.AND.LREASUR) THEN


!      -----------------------------------------------------------


!*       3.    Intrepolate the other surface fields.
!              -------------------------------------


!*    3.1   Albedo

        CALL FACILE(IREP,NINIGG,CVARSF(2)(1:4),1,CVARSF(2)(5:),
     &   ZREAL1,.FALSE.)

        INDEX = 0
        DO JLAT = IDEB1, IFIN1
          DO JLON = 1, KNLOPA(JLAT)
            ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX = INDEX+KNLOPA(JLAT)
        ENDDO

        IBINL = 0
        IVEKT = 0
        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PALBF(JLON,JLAT) = MAX(0.07,MIN(0.8,ZWORK(INDEX+JLON)))
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!*    3.2   Emissivity

        CALL FACILE(IREP,NINIGG,CVARSF(3)(1:4),1,CVARSF(3)(5:),
     &   ZREAL1,.FALSE.)

        INDEX = 0
        DO JLAT = IDEB1, IFIN1
          DO JLON = 1, KNLOPA(JLAT)
            ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX = INDEX+KNLOPA(JLAT)
        ENDDO


        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PEMISF(JLON,JLAT) = MAX(0.,MIN(1.,ZWORK(INDEX+JLON)))
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!*    3.3   Standard deviation

        CALL FACILE(IREP,NINIGG,CVARSF(4)(1:4),1,CVARSF(4)(5:),
     &   ZREAL1,.FALSE.)

        INDEX = 0
        DO JLAT = IDEB1, IFIN1
          DO JLON = 1, KNLOPA(JLAT)
            ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ZTENK(INDEX+JLON) = ZREAL1(INDEX+JLON)**2
          ENDDO
          INDEX = INDEX+KNLOPA(JLAT)
        ENDDO

        ILSM = 0

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PGETRL(JLON,JLAT) = MAX(0.,ZWORK(INDEX+JLON))
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!*    3.4   Proportion of vegetation

        CALL FACILE(IREP,NINIGG,CVARSF(6)(1:4),1,CVARSF(6)(5:),
     &   ZREAL1,.FALSE.)

        INDEX = 0
        DO JLAT = IDEB1, IFIN1
          DO JLON = 1, KNLOPA(JLAT)
            ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX = INDEX+KNLOPA(JLAT)
        ENDDO

        ILSM = 1

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PVEG(JLON,JLAT) = MAX(0.,MIN(1.,ZWORK(INDEX+JLON)))
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!*    3.5   Roughness length

        CALL FACILE(IREP,NINIGG,CVARSF(1)(1:4),1,CVARSF(1)(5:),
     &   ZREAL1,.FALSE.)

        INDEX = 0
        DO JLAT = IDEB1, IFIN1
          DO JLON = 1, KNLOPA(JLAT)
            ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
          ENDDO
          INDEX = INDEX+KNLOPA(JLAT)
        ENDDO

        CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &   ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &   ZWORK,PCLAT,PCLONG,ILEN2)

        ZLIMIN= 0.001*RG
        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            PGZ0F(JLON,JLAT) = MAX(ZLIMIN,ZWORK(INDEX+JLON))
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

!*    3.6   Anisotropy and direction of s.g.s. orography.

        IF(.NOT.LDANISO) THEN
          DO JLAT = IDEB2,IFIN2
            DO JLON = 1, NLOEN(JLAT)
              PVRLAN(JLON,JLAT) = 1.
              PVRLDI(JLON,JLAT) = 0.
            ENDDO
          ENDDO
        ELSE
          CALL FACILE(IREP,NINIGG,CVARSF(7)(1:4),1,CVARSF(7)(5:),
     &     ZANISO,.FALSE.)

          CALL FACILE(IREP,NINIGG,CVARSF(8)(1:4),1,'VAR.GPGC.DIR',
     &     ZREAL1,.FALSE.)

          INDEX = 0
          DO JLAT = IDEB1, IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZAA = ZTENK(INDEX+JLON)*(1.-ZANISO(INDEX+JLON))/(1.+
     &         ZANISO(INDEX+JLON))
              ZHORIN(JLON,JLAT) = ZAA*SIN(2.*ZREAL1(INDEX+JLON))
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              ZTEMG(INDEX+JLON) = ZWORK(INDEX+JLON)
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

          INDEX = 0
          DO JLAT = IDEB1, IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZAA = ZTENK(INDEX+JLON)*(1.-ZANISO(INDEX+JLON))/(1.+
     &         ZANISO(INDEX+JLON))
              ZHORIN(JLON,JLAT) = ZAA*COS(2.*ZREAL1(INDEX+JLON))
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)

              ZTNMAP = ZWORK(INDEX+JLON)*GNORDM(JLON+NSTAGP(JLAT)) +
     &         ZTEMG(INDEX+JLON)*GNORDL(JLON+NSTAGP(JLAT))
              ZTMMAP =-ZWORK(INDEX+JLON)*GNORDL(JLON+NSTAGP(JLAT)) +
     &         ZTEMG(INDEX+JLON)*GNORDM(JLON+NSTAGP(JLAT))

              ZAA = SQRT(ZTNMAP*ZTNMAP + ZTMMAP*ZTMMAP)
              ZKK = PGETRL(JLON,JLAT)**2
              ZOCH=1.E-12

              PVRLAN(JLON,JLAT) = MAX(0.,(ZKK-ZAA)/MAX(ZOCH,ZKK+ZAA))
              PVRLDI(JLON,JLAT) = 0.5*ATAN(ZTMMAP/MAX(ZOCH,ZTNMAP))
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

        IF (LEPHYS) THEN

!*       4.1   East-West Var of Orog.

          CALL FACILE(IREP,NINIGG,CVARSF(9)(1:4),1,CVARSF(9)(5:),
     &     ZREAL1,.FALSE.)

          INDEX = 0
          DO JLAT = IDEB1 , IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          ILSM = 0

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PVAROG(JLON,JLAT,1) = MAX(0.,ZWORK(INDEX+JLON))
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

!*       4.2   North-South Var of Orog.

          CALL FACILE(IREP,NINIGG,CVARSF(7)(1:4),1,CVARSF(7)(5:),
     &     ZREAL1,.FALSE.)

          INDEX = 0
          DO JLAT = IDEB1 , IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          ILSM = 0

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PVAROG(JLON,JLAT,2) = MAX(0.,ZWORK(INDEX+JLON))
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

!*       4.3   North/West-South/East Var of Orog.

          CALL FACILE(IREP,NINIGG,CVARSF(8)(1:4),1,CVARSF(8)(5:),
     &     ZREAL1,.FALSE.)

          INDEX = 0
          DO JLAT = IDEB1 , IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          ILSM = 0

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PVAROG(JLON,JLAT,3) = MAX(0.,ZWORK(INDEX+JLON))
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

!*       4.4   North/East-South/West Var of Orog.

          CALL FACILE(IREP,NINIGG,CVARSF(10)(1:4),1,CVARSF(10)(5:),
     &     ZREAL1,.FALSE.)

          INDEX = 0
          DO JLAT = IDEB1 , IFIN1
            DO JLON = 1, KNLOPA(JLAT)
              ZHORIN(JLON,JLAT) = ZREAL1(INDEX+JLON)
            ENDDO
            INDEX = INDEX+KNLOPA(JLAT)
          ENDDO

          ILSM = 0

          CALL HORIBL(ZHORIN,KNXLON,KDGL,IDGSA,IDGEN,KNLOPA,PSINLA,
     &     ZTSHOR,ZLSM1,ZTS2,ZLSM2,ILSM,IBINL,IVEKT,
     &     ZWORK,PCLAT,PCLONG,ILEN2)

          INDEX = 0
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              PVAROG(JLON,JLAT,4) = MAX(0.,ZWORK(INDEX+JLON))
            ENDDO
            INDEX = INDEX+NLOEN(JLAT)
          ENDDO

        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE GAINH
