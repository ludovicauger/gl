      SUBROUTINE COVDIA

!**** *COVDIA*  - Diagnostics on streamfunction correlation fields

!     Purpose.
!     --------
!           Global characterization of covariance matrix

!**   Interface.
!     ----------
!        *CALL* *COVDIA

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        NCORDIA configuration
!        RCOVK covariances
!        NULUSR5 trash unit
!        NULUSR3 output unit in ascii

!     Method.
!     -------
!     1. Compute correlation matrix
!     2.  According to NCORDIA:
!        1. Influence radius : see CORDIS
!        2. Anisotropy : see CORANIS
!        3. Connex components : see CORCON
!        4. Composits : see CORGLOB
!        5. =1+2
!        6. =1+2+3
!        7. =1.2.3.4
!        8. Matrix projection on obs operators


!     Externals.
!     ----------
!        COVSPRE,CORDIS,CORANIS,CORCON,CORGLOB,COROBS

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-11 Francois Bouttier
!                   93-07-22 F.Bouttier add COROBS
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3  ,NULUSR5
      USE YOMCVA   , ONLY : RCOVK
      USE YOMKAL   , ONLY : NCORDIA  ,NKALTIM
      USE YOMLAP   , ONLY : NASN0    ,RLAPIN

      IMPLICIT LOGICAL(L)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL),ZCOR(NDLON,NDGL)
      REAL ZDIA(NDLON,NDGL),ZDIA2(NDLON,NDGL)

!*    1. Build correlation matrix
!        ------------------------

      WRITE(NULOUT,*) 'COMPUTING GLOBAL CORRELATION DIAGNOSTICS '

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
              WRITE(NULOUT,*)'         IT WILL BE RESET TO ZERO.'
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

!*    2. Call diagnostic routines
!        ------------------------

      IF (NCORDIA.EQ.0) THEN
        WRITE(NULOUT,*)'WARNING:CALLING COVDIA WITH NCORDIA=0 IS SILLY'
      ENDIF
      IF (NCORDIA.EQ.1) THEN
        WRITE(NULOUT,*) 'INFLUENCE RADIUS'
        CALL CORDIS(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Influence radius            ',NKALTIM,ZDIA)
      ENDIF
      IF (NCORDIA.EQ.2) THEN
        WRITE(NULOUT,*) 'ANISOTROPY'
        CALL CORANIS(ZPDG,ZDIA,ZDIA2)
        CALL COVOUT(NULUSR3,'Oblateness                 ',NKALTIM,ZDIA)
        CALL COVOUT(NULUSR3,'Preferred direction        ',NKALTIM,ZDIA2)
      ENDIF
      IF (NCORDIA.EQ.3) THEN
        WRITE(NULOUT,*) 'CONNEX COMPONENTS'
        CALL CORCONX(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Number of connex components ',NKALTIM,ZDIA)
      ENDIF
      IF (NCORDIA.EQ.4) THEN
        WRITE(NULOUT,*) 'GLOBAL COMPOSITS'
        CALL CORGLOB(ZPDG)
      ENDIF
      IF (NCORDIA.EQ.5) THEN
        WRITE(NULOUT,*) 'INFLUENCE RADIUS AND ANISOTROPY'
        CALL CORDIS(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Influence radius            ',NKALTIM,ZDIA)
        CALL CORANIS(ZPDG,ZDIA,ZDIA2)
        CALL COVOUT(NULUSR3,'Oblateness                  ',NKALTIM,ZDIA)
        CALL COVOUT(NULUSR3,'Preferred direction        ',NKALTIM,ZDIA2)
      ENDIF
      IF (NCORDIA.EQ.6) THEN
        WRITE(NULOUT,*)'INFLUENCE RADIUS,ANISOTROPY, CONNEX COMPONENTS'
        CALL CORDIS(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Influence radius            ',NKALTIM,ZDIA)
        CALL CORANIS(ZPDG,ZDIA,ZDIA2)
        CALL COVOUT(NULUSR3,'Oblateness                  ',NKALTIM,ZDIA)
        CALL COVOUT(NULUSR3,'preferred direction        ',NKALTIM,ZDIA2)
        CALL CORCONX(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Number of connex components ',NKALTIM,ZDIA)
      ENDIF
      IF (NCORDIA.EQ.7) THEN
        WRITE(NULOUT,*) 'INFL.RADIUS,ANISOTROPY,CONNEX COMPS,COMPOSITS'
        CALL CORDIS(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Influence radius            ',NKALTIM,ZDIA)
        CALL CORANIS(ZPDG,ZDIA,ZDIA2)
        CALL COVOUT(NULUSR3,'Oblateness                  ',NKALTIM,ZDIA)
        CALL COVOUT(NULUSR3,'preferred direction        ',NKALTIM,ZDIA2)
        CALL CORCONX(ZPDG,ZDIA)
        CALL COVOUT(NULUSR3,'Number of connex components ',NKALTIM,ZDIA)
        CALL CORGLOB(ZPDG)
      ENDIF
      IF (NCORDIA.EQ.8) THEN
        WRITE(NULOUT,*) 'COMPOSIT BETWEEN OBS LOCATIONS'
        CALL COROBS(ZPDG)
      ENDIF

      RETURN
      END SUBROUTINE COVDIA
