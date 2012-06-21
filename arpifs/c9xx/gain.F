      SUBROUTINE GAIN(KDGL,KDGSA,KDGEN,KNXLON,KNLOPA,PSINLA,
     &                LDPOLE,PCLAT,PCLONG,KLEN,KSEGM,PVAH1,
     &                PVBH1,KFLEV,KCLIMA,KOROG,LDFIOR,PCORD,KLEVD,
     &                PWSMAX2,PWDMAX2,PWCMAX2,LDSPCH,LDNEIG1,LDNEIG2,
     &                LDANISO)

!**** *GAIN*  - Grid-point Array INterpolation

!     Purpose.
!     --------
!           Covering routine for interpolation.

!**   Interface.
!     ----------
!        *CALL* *GAIN(KDGL,KDGSA,KDGEN,KNXLON,KNLOPA,PSINLA,
!    S                LDPOLE,PCLAT,PCLONG,KLEN,KSEGM,PVAH1,
!    S                PVBH1,KFLEV,KCLIMA,KOROG,LDFIOR,PCORD,
!    S                PWSMAX2,PWDMAX2,PWCMAX2,LDSPCH,LDNEIG1,LDNEIG2,
!    S                LDANISO)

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
!        KFLEV      :     Number of levels
!        PCLAT      :     Latitudes of output grid-points
!        PCLONG     :     Longitudes of output grid-points
!        KLEN       :     Length of output grid-point string
!        KSEGM      :     Length of a segment for splitting of
!                         work
!        KCLIMA     :     Key for climatology
!        KOROG      :     Options for orography

!        Implicit arguments :
!        --------------------

!        PARDIM
!        YOMDIM
!        YOMLUN
!        YOMCST
!        YOMGEM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        GAINH
!        GAINC
!        GAINA

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-03-03
!        Modified : 92-11-26 M. Hortal  ECMWF (KCLIMA=2 option added)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM

      IMPLICIT LOGICAL(L)


      INTEGER  KNLOPA(KDGSA:KDGEN)

      REAL PSINLA(KDGSA:KDGEN)
      REAL PCLAT(KLEN), PCLONG(KLEN)

      REAL PVAH1(0:KFLEV), PVBH1(0:KFLEV)

!* Local arrays


      REAL ZPSIH(NDGL*NDLON,KLEVD)
      REAL ZCHIH(NDGL*NDLON,KLEVD)
      REAL ZTH  (NDGL*NDLON,KLEVD)
      REAL ZQH  (NDGL*NDLON,KLEVD)

      REAL ZPSH (NDGL*NDLON),             ZOROH(NDGL*NDLON)
      REAL ZTSH (NDGL*NDLON),             ZTDH (NDGL*NDLON)
      REAL ZWSH (NDGL*NDLON),             ZWDH (NDGL*NDLON)
      REAL ZSNIH(NDGL*NDLON),             ZSWH (NDGL*NDLON)
      REAL ZTCH (NDGL*NDLON),             ZWCH (NDGL*NDLON)

      REAL ZTS(0:NDLSM,NDGSA:NDGEN),     ZWS(0:NDLSM,NDGSA:NDGEN)
      REAL ZTP(0:NDLSM,NDGSA:NDGEN),     ZWP(0:NDLSM,NDGSA:NDGEN)
      REAL ZSNS(0:NDLSM,NDGSA:NDGEN),    ZGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL ZALBF(0:NDLSM,NDGSA:NDGEN),   ZEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL ZGETRL(0:NDLSM,NDGSA:NDGEN),  ZITM(0:NDLSM,NDGSA:NDGEN)
      REAL ZVEG(0:NDLSM,NDGSA:NDGEN),    ZVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL ZVRLDI(0:NDLSM,NDGSA:NDGEN),  ZVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL ZWL(0:NDLSM,NDGSA:NDGEN),     ZTPC(0:NDLSM,NDGSA:NDGEN)
      REAL ZWPC(0:NDLSM,NDGSA:NDGEN)

!        ZPSIH      :     Stream function horizontally interpolated
!        ZCHIH      :     Velocity potential         -"-
!        ZTH        :     Temperature                -"-
!        ZQH        :     Mixing ratio               -"-
!        ZPSH       :     Surface pressure           -"-
!        ZOROH      :     Orography                  -"-
!        ZTSH       :     Surface temperature        -"-
!        ZTDH       :     Deep soil temperature      -"-
!        ZSNIH      :     Snow cover                 -"-
!        ZWSH       :     Soil moisture              -"-
!        ZWDH       :     Deep soil moisture         -"-
!        ZSWH       :     Skin water                 -"-
!        ZTCH       :     "Clim" soil temperature    -"-
!        ZWCH       :     "Clim" soil water          -"-

! *****  These arrays are there to build an informatic bridge betwwen
!        GAINH, GAINC and GAINA

!      -----------------------------------------------------------


!*       1.    Horizontal Interpolation.
!              ------------------------------------


      CALL GAINH(KDGL,KDGSA,KDGEN,KNXLON,KNLOPA,PSINLA,LDPOLE,
     &           ZPSIH,ZCHIH,ZTH,ZQH,ZPSH,ZOROH,ZTSH,ZTDH,ZSNIH,
     &           ZWSH,ZWDH,ZSWH,ZTCH,ZWCH,KFLEV,PCLAT,PCLONG,KLEN,
     &           KCLIMA,KOROG,LDSPCH,LDFIOR,LDANISO,ZWSMAX1,
     &           ZWDMAX1,ZWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2,
     &           ZTS,ZWS,ZTP,ZWP,ZSNS,ZGZ0F,ZALBF,ZEMISF,ZGETRL,
     &           ZITM,ZVEG,ZVRLAN,ZVRLDI,ZVAROG,ZWL,ZTPC,ZWPC)

      IF(KCLIMA.GE.1) THEN


!      -----------------------------------------------------------


!*       2.    Acclimatation.
!              --------------


        CALL GAINC(ZOROH,ZTSH,ZTDH,ZSNIH,ZWSH,ZWDH,ZSWH,ZTCH,ZWCH,
     &   KOROG,PCORD,LDFIOR,LDANISO,ZWSMAX1,ZWDMAX1,
     &   ZWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2,KCLIMA,
     &   ZTS,ZWS,ZTP,ZWP,ZSNS,ZGZ0F,ZALBF,ZEMISF,ZGETRL,
     &   ZITM,ZVEG,ZVRLAN,ZVRLDI,ZVAROG,ZWL,ZTPC,ZWPC)

      ENDIF


!      -----------------------------------------------------------


!*       3.    Vertical Interpolation.
!              -----------------------


      CALL GAINA(ZPSIH,ZCHIH,ZTH,ZQH,ZPSH,ZOROH,ZTSH,PVAH1,
     &           PVBH1,KFLEV,KLEN,KCLIMA,KSEGM,LDSPCH,LDNEIG1,
     &           LDNEIG2,KLEVD,
     &           ZTS,ZWS,ZTP,ZWP,ZSNS,ZGZ0F,ZALBF,ZEMISF,ZGETRL,
     &           ZITM,ZVEG,ZVRLAN,ZVRLDI,ZVAROG,ZWL,ZTPC,ZWPC)



      RETURN
      END SUBROUTINE GAIN
