      SUBROUTINE GAC

!**** *GAC*  - Grid - point Array Copy for 2D fields

!     Purpose.
!     --------
!           Reads 2D grid point arrays from original *FA1*. Then
!       the data are simply written to the *FA1 GRID* in order that
!       there is a completed grid - point input to job NOEUD 2.

!**   Interface.
!     ----------
!        *CALL* *GAC

!        Explicit arguments :
!        --------------------
!        None


!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMDPHY
!        YOMLUN
!        YOMPHYDS
!        YOM926
!        YOMGEM
!        YOMGC

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FACILE
!        FAIENC

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-17
!        Modified : 92-11-01 M.Hamrud - surface IO scheme
!        Modified : 93-01-14 M. Hortal
!        Modified : 93-05-29 R. Bubnova - Orientation of s.g.s. orography
!                            with respect to geographical coordinates
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSM
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMDPHY  , ONLY : NVOC     ,NVSO     ,NVEG     ,NVSC     ,
     &            NVSG     ,NVRS     ,NVWV     ,NVXP     ,NVXP2    ,
     &            NCOC     ,NCSS     ,NCSV     ,NCSN     ,NCWV     ,
     &            NCXP     ,NVSF     ,NVCLIP
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NINIGG
      USE YOMPHYDS , ONLY : COCEAN   ,CSOILB   ,CVEGET   ,CSNOWC   ,
     &            CSNOWG   ,CRESVR   ,CWAVES   ,CEXTRP   ,CXTRP2   ,
     &            CVARSF   ,CVCLIP
      USE YOM926   , ONLY : NCLIMA   ,LANISO   ,LTPREC
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGC    , ONLY : GNORDL   ,GNORDM

      IMPLICIT LOGICAL(L)


!*    Local arrays:

      REAL ZWORK((NDLSM+1)*(NDGEN-NDGSA+1))
      REAL ZORIM(0:NDLSM,NDGSA:NDGEN)
      REAL ZORIG((NDLSM+1)*(NDGEN-NDGSA+1))

!     ZWORK         Working array for reading and writing to
!                              *FA1 GRID*

!     ZORIM         Working array for Orientation of s.g.s orography in
!                               the geometry of *FA1*

!     ZORIG         Working array for Orientation of s.g.s orography in
!                               geographical coordinates (North, East)

!      ---------------------------------------------------------------


!*       1.    COPY PROGNOSTIC FIELDS.
!              -----------------------


      WRITE(UNIT=NULOUT,FMT='(A45)')
     &   ' GRID POINT INITIAL DATA TO BE COPIED  '

      IF(NDGSA.LE.0.AND.LRPOLE) THEN
        ISL=0
        IEL=NDGL+1
      ELSE
        ISL=1
        IEL=NDGL
      ENDIF

      DO JLAT = NDGSA,NDGEN
        DO JLON = 0, NDLSM
          ZORIM(JLON,JLAT) = 0.
        ENDDO
      ENDDO

!*       1.1   OCEAN
      DO JC=1,NCOC
        DO JV=1,NVOC
          IF(COCEAN(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,COCEAN(JC,JV)(1:4),1,
     &       COCEAN(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',COCEAN(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,COCEAN(JC,JV)(1:4),1,
     &       COCEAN(JC,JV)(5:),ZWORK,.FALSE.)
          ENDIF
        ENDDO
      ENDDO

!*       1.2   SOILB
      DO JC=1,NCSS
        DO JV=1,NVSO
          IF(CSOILB(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,CSOILB(JC,JV)(1:4),1,
     &       CSOILB(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',CSOILB(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,CSOILB(JC,JV)(1:4),1,
     &       CSOILB(JC,JV)(5:),ZWORK,.FALSE.)
          ENDIF
        ENDDO
      ENDDO

!*       1.3   VEGET
      DO JC=1,NCSV
        DO JV=1,NVEG
          IF(CVEGET(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,CVEGET(JC,JV)(1:4),1,
     &       CVEGET(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',CVEGET(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,CVEGET(JC,JV)(1:4),1,
     &       CVEGET(JC,JV)(5:),ZWORK,.FALSE.)

          ENDIF
        ENDDO
      ENDDO

!*       1.4   SNOWC
      DO JC=1,NCSN
        DO JV=1,NVSC
          IF(CSNOWC(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,CSNOWC(JC,JV)(1:4),1,
     &       CSNOWC(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',CSNOWC(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,CSNOWC(JC,JV)(1:4),1,
     &       CSNOWC(JC,JV)(5:),ZWORK,.FALSE.)
          ENDIF
        ENDDO
      ENDDO

!*       1.5   SNOWG
      DO JV=1,NVSG
        IF(CSNOWG(JV).NE.'                ') THEN
          CALL FACILE(IREP,NINISH,CSNOWG(JV)(1:4),1,
     &     CSNOWG(JV)(5:),ZWORK,.FALSE.)
          WRITE(NULOUT,*) '  FIELD ',CSNOWG(JV),'  COPIED'
          CALL FAIENC(IREP,NINIGG,CSNOWG(JV)(1:4),1,
     &     CSNOWG(JV)(5:),ZWORK,.FALSE.)
        ENDIF
      ENDDO

!*       1.6   RESVR
      DO JV=1,NVRS
        IF(CRESVR(JV).NE.'                ') THEN
          CALL FACILE(IREP,NINISH,CRESVR(JV)(1:4),1,
     &     CRESVR(JV)(5:),ZWORK,.FALSE.)
          WRITE(NULOUT,*) '  FIELD ',CRESVR(JV),'  COPIED'
          CALL FAIENC(IREP,NINIGG,CRESVR(JV)(1:4),1,
     &     CRESVR(JV)(5:),ZWORK,.FALSE.)
        ENDIF
      ENDDO

!*       1.7   WAVES
      DO JC=1,NCWV
        DO JV=1,NVWV
          IF(CWAVES(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,CWAVES(JC,JV)(1:4),1,
     &       CWAVES(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',CWAVES(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,CWAVES(JC,JV)(1:4),1,
     &       CWAVES(JC,JV)(5:),ZWORK,.FALSE.)
          ENDIF
        ENDDO
      ENDDO

!*       1.8   EXTRP
      DO JC=1,NCXP
        DO JV=1,NVXP
          IF(CEXTRP(JC,JV).NE.'                ') THEN
            CALL FACILE(IREP,NINISH,CEXTRP(JC,JV)(1:4),1,
     &       CEXTRP(JC,JV)(5:),ZWORK,.FALSE.)
            WRITE(NULOUT,*) '  FIELD ',CEXTRP(JC,JV),'  COPIED'
            CALL FAIENC(IREP,NINIGG,CEXTRP(JC,JV)(1:4),1,
     &       CEXTRP(JC,JV)(5:),ZWORK,.FALSE.)
          ENDIF
        ENDDO
      ENDDO

!*       1.9   XTRP2
      DO JV=1,NVXP2
        IF(CXTRP2(JV).NE.'                ') THEN
          CALL FACILE(IREP,NINISH,CXTRP2(JV)(1:4),1,
     &     CXTRP2(JV)(5:),ZWORK,.FALSE.)
          WRITE(NULOUT,*) '  FIELD ',CXTRP2(JV),'  COPIED'
          CALL FAIENC(IREP,NINIGG,CXTRP2(JV)(1:4),1,
     &     CXTRP2(JV)(5:),ZWORK,.FALSE.)
        ENDIF
      ENDDO

!*       1.10  PRECIPITATION FIELDS

      IF(LTPREC) THEN
        CALL FACILE(IREP,NINISH,'SURF',1,
     &   'PREC.EAU.CON',ZWORK,.FALSE.)
        CALL FAIENC(IREP,NINIGG,'SURF',1,
     &   'PREC.EAU.CON',ZWORK,.FALSE.)
        CALL FACILE(IREP,NINISH,'SURF',1,
     &   'PREC.NEI.CON',ZWORK,.FALSE.)
        CALL FAIENC(IREP,NINIGG,'SURF',1,
     &   'PREC.NEI.CON',ZWORK,.FALSE.)
        CALL FACILE(IREP,NINISH,'SURF',1,
     &   'PREC.EAU.GEC',ZWORK,.FALSE.)
        CALL FAIENC(IREP,NINIGG,'SURF',1,
     &   'PREC.EAU.GEC',ZWORK,.FALSE.)
        CALL FACILE(IREP,NINISH,'SURF',1,
     &   'PREC.NEI.GEC',ZWORK,.FALSE.)
        CALL FAIENC(IREP,NINIGG,'SURF',1,
     &   'PREC.NEI.GEC',ZWORK,.FALSE.)
      ENDIF
!     ------------------------------------------------------------------

!        2.    COPY CLIMATOLOGICAL FIELDS.
!              ---------------------------


!*       2.1   VARSF
      IVSF = NVSF
      IF(NCLIMA.EQ.1.OR..NOT.LANISO) IVSF = 6
      DO JV=1,IVSF
        IF(CVARSF(JV).NE.'                ') THEN
          CALL FACILE(IREP,NINISH,CVARSF(JV)(1:4),1,
     &     CVARSF(JV)(5:),ZWORK,.FALSE.)
          WRITE(NULOUT,*) '  FIELD ',CVARSF(JV),'  COPIED'

          IF(JV.EQ.8) THEN
            INDEX = 0
            DO JLAT = ISL, IEL
              DO JLON = 1, NLOEN(JLAT)
                ZORIM(JLON,JLAT) = ZWORK(INDEX + JLON)
              ENDDO
              INDEX = INDEX + NLOEN(JLAT)
            ENDDO

!*                  Rotation

            INDEX = 0
            DO JLAT = ISL, IEL
              DO JLON = 1, NLOEN(JLAT)
                ZXX = COS(ZORIM(JLON,JLAT))
                ZYY = SIN(ZORIM(JLON,JLAT))
                ZCSAL = GNORDM(JLON+NSTAGP(JLAT))
                ZSNAL = GNORDL(JLON+NSTAGP(JLAT))

                ZORIG(INDEX + JLON) = ATAN((ZXX*ZSNAL+ZYY*ZCSAL)/
     &           (ZXX*ZCSAL-ZYY*ZSNAL))
              ENDDO
              INDEX = INDEX + NLOEN(JLAT)
            ENDDO

            CALL FAIENC(IREP,NINIGG,CVARSF(JV)(1:4),1,
     &                  'VAR.GPGC.DIR',ZORIG,.FALSE.)

          ENDIF

          CALL FAIENC(IREP,NINIGG,CVARSF(JV)(1:4),1,
     &     CVARSF(JV)(5:),ZWORK,.FALSE.)
        ENDIF
      ENDDO

!*       2.2   VCLIP
      DO JV=1,NVCLIP
        IF(CVCLIP(JV).NE.'                ') THEN
          CALL FACILE(IREP,NINISH,CVCLIP(JV)(1:4),1,
     &     CVCLIP(JV)(5:),ZWORK,.FALSE.)
          WRITE(NULOUT,*) '  FIELD ',CVCLIP(JV),'  COPIED'
          CALL FAIENC(IREP,NINIGG,CVCLIP(JV)(1:4),1,
     &     CVCLIP(JV)(5:),ZWORK,.FALSE.)
        ENDIF
      ENDDO

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE GAC
