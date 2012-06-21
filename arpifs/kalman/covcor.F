      SUBROUTINE COVCOR

!**** *COVCOR*  - Output of selected streamfunction correlation fields

!     Purpose.
!     --------
!           Kalman Filter covariances check

!**   Interface.
!     ----------
!        *CALL* *COVCOR

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        RCOVK input matrix
!        NCORREL,ALACORR,ALOCORR (YOMKAL) coordinates
!        NULUSR3 output fields in ascii
!        NULUSR5 trash unit

!     Method.
!     -------
!        1. Convert vort covariances to gridpoint stream correlations
!        2. Extract selected fields
!        3. Write them

!     Externals.
!     ----------
!        COVSPRE, COVOUT

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-11 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3  ,NULUSR5
      USE YOMCVA   , ONLY : RCOVK
      USE YOMKAL   , ONLY : NCORREL  ,ALACORR  ,ALOCORR
      USE YOMLAP   , ONLY : NASN0    ,RLAPIN

      IMPLICIT LOGICAL(L)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL),ZCOR(NDLON,NDGL)

!*    1. Build correlation matrix
!        ------------------------

      WRITE(NULOUT,*) 'EXTRACTING CORRELATION FIELDS FROM RCOVK'

!       1.1 Save RCOVK

      CLOSE(NULUSR5)
      OPEN(NULUSR5,FORM='UNFORMATTED')
      WRITE(NULUSR5) RCOVK

!       1.2 Into Streamfunction

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPIN(JN)
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPIN(JN)
          ENDDO
        ENDDO
      ENDDO

!       1.3 Into Gridpoint space

      CALL COVSPRE(ZPDG)

!       1.4 Recover RCOVK

      REWIND(NULUSR5)
      READ(NULUSR5) RCOVK
      CLOSE(NULUSR5)

!       1.5 Into correlation matrix

      DO JLON=1,NDLON
        DO JGL=1,NDGL
          ZCOR(JLON,JGL)=ZPDG(JLON,JGL,JLON,JGL)
        ENDDO
      ENDDO
      JNEG=0
      DO JLON=1,NDLON
        DO JGL=1,NDGL
          IF (ZCOR(JLON,JGL).LT.0.) THEN
            JNEG=JNEG+1
            IF (JNEG.LT.20) THEN
              WRITE(NULOUT,*)'WARNING: NEG. VARIANCE AT(',JLON,',',
     &         JGL,')'
              WRITE(NULOUT,*) '         IT WILL BE RESET TO ZERO.'
            ENDIF
            IF (JNEG.EQ.50) WRITE(NULOUT,*) '    ETC...ETC...'
          ENDIF
          IF (ZCOR(JLON,JGL).LT.1.E-90) THEN
            DO J1=1,NDLON
              DO J2=1,NDGL
                ZPDG(JLON,JGL,J1,J2)=0.
                ZPDG(J1,J2,JLON,JGL)=0.
              ENDDO
            ENDDO
          ELSE
            ZCOR(JLON,JGL)=SQRT(ZCOR(JLON,JGL))
            DO J1=1,NDLON
              DO J2=1,NDGL
                ZPDG(JLON,JGL,J1,J2)=ZPDG(JLON,JGL,J1,J2)/ZCOR(JLON,JGL)
                ZPDG(J1,J2,JLON,JGL)=ZPDG(J1,J2,JLON,JGL)/ZCOR(JLON,JGL)
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDDO

!*    2. Extract correlation fields
!        ---------------------------

      IF (NCORREL.EQ.0) THEN
        WRITE(NULOUT,*)'WARNING: CALLING COVCOR WITH NCORREL=0 IS SILLY'
      ELSE
        WRITE(NULOUT,*) NCORREL,' CORRELATION FIELDS TO EXTRACT'
        DO JCOR=1,NCORREL
          JILO=INT(ALOCORR(JCOR))
          JIGL=INT(ALACORR(JCOR))
!cc        ZLO=ALACORR(JCOR)*RPI/180.
!cc        ZLA=ALOCORR(JCOR)*RPI/180.
!cc        WRITE(NULOUT,*) '   CORREL NO.',JCOR,'=(',ZLO,',',ZLA,') rad'
          WRITE(NULOUT,*) '   CORREL NO.',JCOR,'=(',JILO,',',JIGL,') '
!         interpolation outside Gauss grid is not yet implemented
!         look at the closest gridpoint, instead.

!        2.1 Find closest JLON

!cc        ZLO=MOD(ZLO,2.*RPI)
!cc        DO 211 JLON=1,NDLON
!cc        IF (GELAM(JLON,1,1)+2.*RPI/FLOAT(NDLON).GT.ZLO) THEN
!cc          JILO=JLON
!cc          GOTO 212
!cc        ENDIF
!cc        JILO=NDLON
212       CONTINUE

!         2.2 Find closest JGL

!cc        DO 221 JGL=1,NDGL
!cc        IF (GELAT(1,1,JGL)+RPI/FLOAT(NDGL).GT.ZLA) THEN
!cc          JIGL=JGL
!cc          GOTO 222
!cc        ENDIF
!cc        JILO=NDLON
222       CONTINUE

!         2.3 Extract correl field

          WRITE(NULOUT,*) 'Coordinates on Gauss grid :(',JILO,',',
     &     JIGL,')'
          DO JLON=1,NDLON
            DO JGL=1,NDGL
              ZCOR(JLON,JGL)=ZPDG(JLON,JGL,JILO,JIGL)
            ENDDO
          ENDDO

!*    3. Write the field
!        ---------------

          CALL COVOUT(NULUSR3,'Streamfunct.correl.   ',JCOR,ZCOR)
          WRITE(NULOUT,*) ' '

!      End loop on JCOR

        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE COVCOR
