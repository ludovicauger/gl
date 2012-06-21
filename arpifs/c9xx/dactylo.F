      SUBROUTINE DACTYLO(PU2,PV2,PT2,PQ2,PEPS2,
     &                   PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &                   PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

!**** *DACTYLO*  Write new *FA2*.

!     Purpose.
!     --------
!           Writing all needed fields to *FA2*.

!**   Interface.
!     ----------
!        *CALL* *DACTYLO(PU2,PV2,PT2,PQ2,PEPS2)

!        Explicit arguments :
!        --------------------

!        PU2        :     U wind component interpolated
!        PV2        :     V wind component     -"-
!        PT2        :     Temperature          -"-
!        PQ2        :     Mixing ratio         -"-
!        PEPS2       :     Surface pressure     -"-

!        Implicit arguments :
!        --------------------

!        PARDIM
!        YOMDIM
!        YOMDPHY
!        YOMLUN
!        YOMCT0
!        YOMCST
!        YOMGEM
!        YOMLEG
!        YOMGP0
!        YOMGPD
!        YOMGC
!        YOMDYN
!        YOMPHY
!        YOEPHY

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        REESPESM
!        UVSPESM

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-03-03
!        M. Hortal: 93-01-14  ECMWF
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 95-06-06 by L.Isaksen (Reordering of spectral arrays)
!      Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEV    ,NSEFRE   ,NSPEC2
      USE YOMDPHY  , ONLY : NVSO     ,NVSG     ,NVRS     ,NCSS     ,
     &            NVSF     ,NVCLIP
      USE YOMPHYDS , ONLY : CSOILB   ,CSNOWG   ,CRESVR   ,CVARSF   ,
     &            CVCLIP
      USE YOMLUN   , ONLY : NULOUT   ,NINISH
      USE YOMCT0   , ONLY : LRPOLE   ,LMESSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMGC    , ONLY : OROG
      USE YOMDYN   , ONLY : NLOSP
      USE YOMPHY   , ONLY : LMPHYS   ,LREASUR
      USE YOEPHY   , ONLY : LEPHYS

      IMPLICIT LOGICAL(L)


      REAL PU2  (NDGL*NDLON,NFLEV)
      REAL PV2  (NDGL*NDLON,NFLEV)
      REAL PT2  (NDGL*NDLON,NFLEV)
      REAL PQ2  (NDGL*NDLON,NFLEV)

      REAL PEPS2 (NDGL*NDLON)
      REAL PTS(0:NDLSM,NDGSA:NDGEN),     PWS(0:NDLSM,NDGSA:NDGEN)
      REAL PTP(0:NDLSM,NDGSA:NDGEN),     PWP(0:NDLSM,NDGSA:NDGEN)
      REAL PSNS(0:NDLSM,NDGSA:NDGEN),    PGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL PALBF(0:NDLSM,NDGSA:NDGEN),   PEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL PGETRL(0:NDLSM,NDGSA:NDGEN),  PITM(0:NDLSM,NDGSA:NDGEN)
      REAL PVEG(0:NDLSM,NDGSA:NDGEN),    PVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL PVRLDI(0:NDLSM,NDGSA:NDGEN),  PVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL PWL(0:NDLSM,NDGSA:NDGEN),     PTPC(0:NDLSM,NDGSA:NDGEN)
      REAL PWPC(0:NDLSM,NDGSA:NDGEN)

!* Local arrays

      REAL ZREAL2((NDGL+2)*NDLON)
      REAL ZREEL (NBDYSZ)
      REAL ZSPEC (NSPEC2), ZSPECI(NSEFRE)

      REAL ZREELW(NBDYSZ)
      REAL ZSPECW(NSPEC2), ZSPECWI(NSEFRE)


!------------------------------------------------------------------------

!*       1.    2 D  Gridpoint fields.
!              ----------------------

      IF (LMESSP) CALL ABOR1('DACTYLO: NOT IMPLEMENTED FOR MESS. PAS.')


      DO J=1,NBDYSZ
        ZREEL(J)  = 0.
        ZREELW(J) = 0.
      ENDDO

      IF(LRPOLE.AND.NDGSA.LE.0) THEN
        IDEB2=0
        IFIN2=NDGL+1
      ELSE
        IDEB2=1
        IFIN2=NDGL
      ENDIF

 1010 FORMAT(8D10.3/8D10.3)

      IF (LREASUR) THEN

        DO JF=1,NVRS
          ZFMAX=-1.E10
          ZFMIN= 1.E10
          INDEX=0
          DO JGL=IDEB2,IFIN2
            DO JLON=1,NLOEN(JGL)
              IF(JF.EQ.1) THEN
                ZREAL2(INDEX+JLON)=PTS(JLON,JGL)
              ELSEIF(JF.EQ.2) THEN
                ZREAL2(INDEX+JLON)=PWS(JLON,JGL)
              ENDIF
              IF(ZREAL2(INDEX+JLON).GT.ZFMAX) ZFMAX=ZREAL2(INDEX+JLON)
              IF(ZREAL2(INDEX+JLON).LT.ZFMIN) ZFMIN=ZREAL2(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF(CRESVR(JF).NE.'                ')
     &     WRITE(NULOUT,*) '  FIELD ',CRESVR(JF),'  MAX=',ZFMAX,'  
     &  MIN=',
     &     ZFMIN
          IF(CRESVR(JF).NE.'                ')
     &     CALL FAIENC(IREP,NINISH,CRESVR(JF)(1:4),1,CRESVR(JF)(5:),
     &     ZREAL2,.FALSE.)
        ENDDO

        DO JSS=1,NCSS
          DO JSO=1,NVSO
            ZFMAX=-1.E10
            ZFMIN= 1.E10
            INDEX=0
            DO JGL=IDEB2,IFIN2
              DO JLON=1,NLOEN(JGL)
                IF(JSS.EQ.1.AND.JSO.EQ.1) THEN
                  ZREAL2(INDEX+JLON)=PTP(JLON,JGL)
                ELSEIF(JSS.EQ.1.AND.JSO.EQ.2) THEN
                  ZREAL2(INDEX+JLON)=PWP(JLON,JGL)
                ELSEIF(JSS.EQ.2.AND.JSO.EQ.2) THEN
                  ZREAL2(INDEX+JLON)=PWL(JLON,JGL)
                ENDIF
                IF(ZREAL2(INDEX+JLON).GT.ZFMAX) ZFMAX=ZREAL2(INDEX+JLON)
                IF(ZREAL2(INDEX+JLON).LT.ZFMIN) ZFMIN=ZREAL2(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            IF(CSOILB(JSS,JSO).NE.'                ')
     &       WRITE(NULOUT,*) '  FIELD ',CSOILB(JSS,JSO),'  MAX=',ZFMAX,
     &       '  MIN=',ZFMIN
            IF(CSOILB(JSS,JSO).NE.'                ')
     &       CALL FAIENC(IREP,NINISH,CSOILB(JSS,JSO)(1:4),1,
     &       CSOILB(JSS,JSO)(5:),ZREAL2,.FALSE.)
          ENDDO
        ENDDO

        DO JF=1,NVSG
          ZFMAX=-1.E10
          ZFMIN= 1.E10
          INDEX=0
          DO JGL=IDEB2,IFIN2
            DO JLON=1,NLOEN(JGL)
              ZREAL2(INDEX+JLON)=PSNS(JLON,JGL)
              IF(ZREAL2(INDEX+JLON).GT.ZFMAX) ZFMAX=ZREAL2(INDEX+JLON)
              IF(ZREAL2(INDEX+JLON).LT.ZFMIN) ZFMIN=ZREAL2(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF(CSNOWG(JF).NE.'                ')
     &     WRITE(NULOUT,*) '  FIELD ',CSNOWG(JF),'  MAX=',ZFMAX,
     &     '  MIN=',ZFMIN
          IF(CSNOWG(JF).NE.'                ')
     &     CALL FAIENC(IREP,NINISH,CSNOWG(JF)(1:4),1,CSNOWG(JF)(5:),
     &     ZREAL2,.FALSE.)
        ENDDO

        DO JF=1,NVSF
          ZFMAX=-1.E10
          ZFMIN= 1.E10
          INDEX=0
          DO JGL=IDEB2,IFIN2
            DO JLON=1,NLOEN(JGL)
              IF(JF.EQ.1) THEN
                ZREAL2(INDEX+JLON)=PGZ0F(JLON,JGL)
              ELSEIF(JF.EQ.2) THEN
                ZREAL2(INDEX+JLON)=PALBF(JLON,JGL)
              ELSEIF(JF.EQ.3) THEN
                ZREAL2(INDEX+JLON)=PEMISF(JLON,JGL)
              ELSEIF(JF.EQ.4) THEN
                ZREAL2(INDEX+JLON)=PGETRL(JLON,JGL)
              ELSEIF(JF.EQ.5) THEN
                ZREAL2(INDEX+JLON)=PITM(JLON,JGL)
              ELSEIF(JF.EQ.6) THEN
                ZREAL2(INDEX+JLON)=PVEG(JLON,JGL)
              ELSEIF(JF.EQ.7.AND.LMPHYS) THEN
                ZREAL2(INDEX+JLON)=PVRLAN(JLON,JGL)
              ELSEIF(JF.EQ.7.AND.LEPHYS) THEN
                ZREAL2(INDEX+JLON)=PVAROG(JLON,JGL,2)
              ELSEIF(JF.EQ.8.AND.LMPHYS) THEN
                ZREAL2(INDEX+JLON)=PVRLDI(JLON,JGL)
              ELSEIF(JF.EQ.8.AND.LEPHYS) THEN
                ZREAL2(INDEX+JLON)=PVAROG(JLON,JGL,3)
              ELSEIF(JF.EQ.9.AND.LEPHYS) THEN
                ZREAL2(INDEX+JLON)=PVAROG(JLON,JGL,1)
              ELSEIF(JF.EQ.10.AND.LEPHYS) THEN
                ZREAL2(INDEX+JLON)=PVAROG(JLON,JGL,4)
              ENDIF
              IF(ZREAL2(INDEX+JLON).GT.ZFMAX) ZFMAX=ZREAL2(INDEX+JLON)
              IF(ZREAL2(INDEX+JLON).LT.ZFMIN) ZFMIN=ZREAL2(INDEX+JLON)
            ENDDO
            INDEX=INDEX+NLOEN(JGL)
          ENDDO
          IF(CVARSF(JF).NE.'                ')
     &     WRITE(NULOUT,*) '  FIELD ',CVARSF(JF),'  MAX=',ZFMAX,
     &     '  MIN=',ZFMIN
          IF(CVARSF(JF).NE.'                ')
     &     CALL FAIENC(IREP,NINISH,CVARSF(JF)(1:4),1,CVARSF(JF)(5:),
     &     ZREAL2,.FALSE.)
        ENDDO

        IF(LEPHYS) THEN
          DO JF=1,NVCLIP
            ZFMAX=-1.E10
            ZFMIN= 1.E10
            INDEX=0
            DO JGL=IDEB2,IFIN2
              DO JLON=1,NLOEN(JGL)
                IF(JF.EQ.1) THEN
                  ZREAL2(INDEX+JLON)=PTPC(JLON,JGL)
                ELSEIF(JF.EQ.2) THEN
                  ZREAL2(INDEX+JLON)=PWPC(JLON,JGL)
                ENDIF
                IF(ZREAL2(INDEX+JLON).GT.ZFMAX) ZFMAX=ZREAL2(INDEX+JLON)
                IF(ZREAL2(INDEX+JLON).LT.ZFMIN) ZFMIN=ZREAL2(INDEX+JLON)
              ENDDO
              INDEX=INDEX+NLOEN(JGL)
            ENDDO
            IF(CVCLIP(JF).NE.'                ')
     &       WRITE(NULOUT,*) '  FIELD ',CVCLIP(JF),'  MAX=',ZFMAX,
     &       '  MIN=',ZFMIN
            IF(CVCLIP(JF).NE.'                ')
     &       CALL FAIENC(IREP,NINISH,CVCLIP(JF)(1:4),1,CVCLIP(JF)(5:),
     &       ZREAL2,.FALSE.)
          ENDDO
        ENDIF

      ENDIF

!------------------------------------------------------------------------

!*       2.    2 D  Spectral  fields.
!              ----------------------



      INDEX=0
      DO JGL  = 1, NDGL
        IF(NLOSP.EQ.1) THEN
          DO JLON = 1, NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = PEPS2(JLON+INDEX)
          ENDDO
        ELSE
          DO JLON = 1, NLOEN(JGL)
            ZREEL(JLON+NSTAGP(JGL)) = LOG(PEPS2(JLON+INDEX))
          ENDDO
        ENDIF
        INDEX=INDEX+NLOEN(JGL)
      ENDDO

      CALL REESPESM(1,1,ZSPEC,ZREEL)
      DO JSP=1,NSEFRE
        ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
      ENDDO

      CALL FAIENC(IREP,NINISH,'SURF',1,'PRESSION',ZSPECI,.TRUE.)

      DO JLAT = 1, NDGL
        DO JLON = 1, NLOEN(JLAT)
          ZREEL(JLON+NSTAGP(JLAT)) = OROG(JLON+NSTAGP(JLAT))
        ENDDO
      ENDDO

      CALL REESPESM(1,1,ZSPEC,ZREEL)
      DO JSP=1,NSEFRE
        ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
      ENDDO

      CALL FAIENC(IREP,NINISH,'SPECSURF',1,'GEOPOTENTIEL',ZSPECI,.TRUE.)


!      -----------------------------------------------------------

!*       3.    3 D  Spectral fields.
!              ---------------------


      DO JLEV = 1,NFLEV

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZREEL(JLON+NSTAGP(JLAT))  = PU2(INDEX+JLON,JLEV)
            ZREELW(JLON+NSTAGP(JLAT)) = PV2(INDEX+JLON,JLEV)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        CALL UVSPESM(ZSPEC,ZSPECW,ZREEL,ZREELW,1,1,2)
        DO JSP=1,NSEFRE
          ZSPECI (JSP)=ZSPEC (NSPINDX(JSP))
          ZSPECWI(JSP)=ZSPECW(NSPINDX(JSP))
        ENDDO

        CALL FAIENC(IREP,NINISH,'S',JLEV,'FONC.COURANT',ZSPECI,
     &   .TRUE.)

        CALL FAIENC(IREP,NINISH,'S',JLEV,'POT.VITESSE',ZSPECWI,
     &   .TRUE.)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZREEL(JLON+NSTAGP(JLAT)) = PT2(INDEX+JLON,JLEV)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        CALL REESPESM(1,1,ZSPEC,ZREEL)
        DO JSP=1,NSEFRE
          ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
        ENDDO

        CALL FAIENC(IREP,NINISH,'S',JLEV,'TEMPERATURE',ZSPECI,
     &   .TRUE.)

        INDEX = 0
        DO JLAT = 1, NDGL
          DO JLON = 1, NLOEN(JLAT)
            ZREEL(JLON+NSTAGP(JLAT)) = PQ2(INDEX+JLON,JLEV)
          ENDDO
          INDEX = INDEX+NLOEN(JLAT)
        ENDDO

        CALL REESPESM(1,1,ZSPEC,ZREEL)
        DO JSP=1,NSEFRE
          ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
        ENDDO

        CALL FAIENC(IREP,NINISH,'S',JLEV,'HUMI.SPECIFIQUE',ZSPECI,
     &   .TRUE.)

      ENDDO

      RETURN
      END SUBROUTINE DACTYLO
