      SUBROUTINE SAC

!**** *SAC*  - Spectral Array Copying.

!     Purpose.
!     --------
!           Sac Reads spectral arrays from original *FA1*. Then calls
!       SPEREESM in order to transform these arrays to grid point space.
!       Data are written to *FA1 GRID*.

!**   Interface.
!     ----------
!        *CALL* *SAC

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMLAP
!        YOMSP
!        YOMLUN
!        YOMOP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SPEREESM
!        SPEUVSM
!        FAIENC
!        FACILE

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout

!     Modifications.
!     --------------
!        Original : 91-11-19
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSM    ,
     &            NFLEV    ,NSEFRE   ,NSPEC2
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMLAP   , ONLY : NASM0
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMGC    , ONLY : GM       ,GNORDL   ,GNORDM
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NINIGG

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!* Local arrays

      REAL ZSPSPI(NSEFRE), ZSPORI (NSEFRE), ZSPECI(NSEFRE)
      REAL ZSPSP (NSPEC2), ZSPOR  (NSPEC2), ZSPEC (NSPEC2)



      REAL ZREEL(NBDYSZ)

      REAL ZUVIR (NBDYSZ),     ZVVIR(NBDYSZ)
      REAL ZUGEO (0:NDLSM,NDGSA:NDGEN),     ZVGEO(0:NDLSM,NDGSA:NDGEN)

      REAL ZWORK((NDLSM+1)*(NDGEN-NDGSA+1))

      CHARACTER*4 CLPREF

!     ------------------------------------------------------------------

!*       1.    Read *FA1* Spectral Arrays and Transform them.
!              ----------------------------------------------


      IF(NDGSA.LE.0.AND.LRPOLE) THEN
        LLPOLE=.TRUE.
        ISL=0
        IEL=NDGL+1
      ELSE
        LLPOLE=.FALSE.
        ISL=1
        IEL=NDGL
      ENDIF

      DO J  = 1,NBDYSZ
        ZREEL(J) = 0.
      ENDDO

      IENDH=(NDLSM+1)*(NDGEN-NDGSA+1)
      DO JL=1,IENDH
        ZWORK(JL)=0.
      ENDDO


!*       1.1   2 D Fields

      CALL FACILE(IREP,NINISH,'SPECSURF',1,
     &           'GEOPOTENTIEL',ZSPORI,.TRUE.)
      CALL SPREORD(1,ZSPORI,ZSPOR)

      CALL SPEREESM(1,1,ZSPOR,ZREEL,LLPOLE)
      INDEX=0
      DO JGL=ISL,IEL
        DO JLON=1,NLOEN(JGL)
          ZWORK(INDEX+JLON)= ZREEL(JLON+NSTAGP(JGL))
        ENDDO
        INDEX=INDEX+NLOEN(JGL)
      ENDDO

      CALL FAIENC(IREP,NINIGG,'SURF',1,'GEOPOTENTIEL',ZWORK,.FALSE.)

      CALL FACILE(IREP,NINISH,'SURF',1,'PRESSION',ZSPSPI,.TRUE.)
      CALL SPREORD(1,ZSPSPI,ZSPSP)

      INDEX=0

      IF(ZSPSP(NASM0(0)).LT.8.E+4) THEN
        CALL SPEREESM(1,1,ZSPSP,ZREEL,LLPOLE)
        WRITE(NULOUT,*) '***** SAC  LN(PS) ---> PS ***'
        DO JGL = ISL,IEL
          DO JLON= 1,NLOEN(JGL)
            ZWORK(INDEX+JLON)= EXP(ZREEL(JLON+NSTAGP(JGL)))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ELSE
        CALL SPEREESM(1,1,ZSPSP,ZREEL,LLPOLE)
        DO JGL = ISL,IEL
          DO JLON= 1,NLOEN(JGL)
            ZWORK(INDEX+JLON)= ZREEL(JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO
      ENDIF


      CALL FAIENC(IREP,NINIGG,'SURF',1,'PRESSURE',ZWORK,.FALSE.)

!*       1.2   3 D Fields


      DO JLEV=1,NFLEV


        WRITE(UNIT=CLPREF,FMT='(''G'',I3.3)') JLEV

!        STREAM FUNCTION

        WRITE(NULOUT,*) ' PREFIX ',CLPREF

        CALL FACILE(IREP,NINISH,'S',JLEV,'FONC.COURANT',ZSPECI,
     &   .TRUE.)
        CALL SPREORD(1,ZSPECI,ZSPEC)

        CALL SPEREESM(1,1,ZSPEC,ZREEL,LLPOLE)

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'STREAM.F',ZWORK,.FALSE.)

!        VELOCITY POTENTIAL

        CALL FACILE(IREP,NINISH,'S',JLEV,'POT.VITESSE',ZSPSPI,.TRUE.)
        CALL SPREORD(1,ZSPSPI,ZSPSP)

        CALL SPEREESM(1,1,ZSPSP,ZREEL,LLPOLE)

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'VELOCITY.P',ZWORK,.FALSE.)

!        U, V  COMPONENTS ROTATED TOWARDS GEOGRAPHICAL EAST RESP. NORTH

        CALL SPEUVSM(ZSPEC,ZSPSP,ZUVIR,ZVVIR,1,1,2,LLPOLE)

!* Scaling

        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            IOFF=JLON+NSTAGP(JGL)
            ZUVIR(IOFF) = ZUVIR(IOFF) * GM(IOFF)
            ZVVIR(IOFF) = ZVVIR(IOFF) * GM(IOFF)
          ENDDO
        ENDDO

!* Rotation

        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            IOFF=JLON+NSTAGP(JGL)
            ZUGEO(JLON,JGL) = ZUVIR(IOFF)*GNORDM(IOFF) -
     &       ZVVIR(IOFF)*GNORDL(IOFF)
            ZVGEO(JLON,JGL) = ZUVIR(IOFF)*GNORDL(IOFF) +
     &       ZVVIR(IOFF)*GNORDM(IOFF)
          ENDDO
        ENDDO

!* Writing

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZUGEO(JLON,JGL)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'WINDGEO.U',ZWORK,.FALSE.)

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZVGEO(JLON,JGL)
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'WINDGEO.V',ZWORK,.FALSE.)

!        TEMPERATURE

        CALL FACILE(IREP,NINISH,'S',JLEV,'TEMPERATURE',ZSPECI,.TRUE.)
        CALL SPREORD(1,ZSPECI,ZSPEC)
        CALL SPEREESM(1,1,ZSPEC,ZREEL,LLPOLE)

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'TEMPERATURE',ZWORK,.FALSE.)


!        SPECIFIC HUMIDITY

        CALL FACILE(IREP,NINISH,'S',JLEV,'HUMI.SPECIFIQUE',ZSPECI,
     &   .TRUE.)
        CALL SPREORD(1,ZSPECI,ZSPEC)
        CALL SPEREESM(1,1,ZSPEC,ZREEL,LLPOLE)

        INDEX=0
        DO JGL=ISL,IEL
          DO JLON=1,NLOEN(JGL)
            ZWORK(INDEX+JLON) = ZREEL(JLON+NSTAGP(JGL))
          ENDDO
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

        CALL FAIENC(IREP,NINIGG,CLPREF,JLEV,'HUMI.SPECIF',ZWORK,.FALSE.)


      ENDDO



      RETURN
      END SUBROUTINE SAC
