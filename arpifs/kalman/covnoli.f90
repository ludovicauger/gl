      SUBROUTINE COVNOLI

!**** *COVNOLI*  - Correct error covariances for non-linear effects

!     Purpose.
!     --------
!           Nonlinear saturation effect on the Kalman filter

!**   Interface.
!     ----------
!        *CALL* *COVNOLI

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : parameters in YOMKAL
!                z500 climatological error stddev field on file ERRCLIM
!                reference gdpt correlation matrix in file CORREF
!        input/output : RCOVK matrix is updated

!     Method.
!     -------
!        1. Read the reference stddev field
!     It is a z500 T21 gridpoint field (a climatological stddev)
!        2. Build gridpoint height error matrix
!     with Inverse Laplacian and COVSPRE
!        3. Empirical correction to the variances
!              Idea: saturation occurs somewhere around 50% of the
!     climatological variability (or anything else !) the error level
!     must remain less than that level (say 2/3 of it) because there
!     is always some residual skill thanks to from surface obs,
!     satellite obs, etc.
!              Algorithm:
!     -.if sigma/sigmaclim<1/3, there is no non linear effect
!     (actually there is some but I don't want to see it)
!     -.if sigma>sigmaclim, we set sigma to 2/3sigmaclim
!     -.in between, there is a smooth link (to avoid small waves)
!     using y=1/12(-1+18x-9x2) as response curve
!             Something should be done for correlations as well
!        4. Relax the correlations toward a reference correl matrix
!     in file CORREF
!        5. Rebuild spectral vorticity matrix
!     with Laplacian and COVRESP

!     Externals.
!     ----------
!        COVSPRE,COVRESP.

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-04-14 Francois Bouttier
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2
      USE YOMCVA   , ONLY : RCOVK
      USE YOMCST   , ONLY : RG
      USE YOMLAP   , ONLY : NASN0    ,RLAPDI   ,RLAPIN
      USE YOMGC    , ONLY : RCORI    ,GELAT
      USE YOMGEM   , ONLY : NSTAGP

      IMPLICIT LOGICAL(L)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL)
      REAL ZCLI(NDLON,NDGL),ZREF(NDLON,NDGL)
      LOGICAL LLEXIST

!*    1. Read the reference stddev z field
!        ---------------------------------

      WRITE(NULOUT,*) '  NONLINEAR SATURATION PARAMETERIZATION:'
      WRITE(NULOUT,*) 'Reading reference level field on file ERRCLIM'
      OPEN(NULUSR2,FILE='ERRCLIM')
      READ(NULUSR2,*)
      READ(NULUSR2,*)
      READ(NULUSR2,*)
      READ(NULUSR2,*)
      READ(NULUSR2,*) ((ZCLI(J1,J2),J1=1,NDLON),J2=1,NDGL)
      CLOSE(NULUSR2)
      WRITE(NULOUT,*) 'Read successful. e.g. value=',ZCLI(8,8),'m'

!*    2. Build gridpoint height error matrix
!        -----------------------------------

      WRITE(NULOUT,*) 'EXTRACTING HEIGHT STANDARD ERROR FROM RCOVK'

!       2.1 Into Streamfunction

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPIN(JN)
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPIN(JN)
          ENDDO
        ENDDO
      ENDDO

!       2.2 Into Gridpoint space

      CALL COVSPRE(ZPDG)

!*    3. Empirical correction to the variances
!        -------------------------------------

      WRITE(NULOUT,*) 'Std errors reduced above 1/3 of clim'
      WRITE(NULOUT,*) '           bounded by 2/3 of clim'
      JCOUNT=0
      DO JLON=1,NDLON
        DO JGL=1,NDGL
          ZZ=RCORI(JLON+NSTAGP(JGL)+1)/RG
          ZIN2=ZPDG(JLON,JGL,JLON,JGL)*ZZ*ZZ
          ZC=ZCLI(JLON,JGL)
          IF((ZIN2.GT.0.).AND.(ABS(GELAT(JLON+NSTAGP(JGL))).GT.0.5))THEN
            ZIN=SQRT(ZIN2)
            ZX=ZIN/ZC
            IF(ZX.GT.1./3.)THEN
              IF(ZX.GT.1.)THEN
                ZY=2./3.
              ELSE
                ZY=(-1.+18.*ZX-9.*ZX*ZX)/12.
              ENDIF
              ZRED=ZY/ZX
              JCOUNT=JCOUNT+1
              DO JJ=1,NDLON
                DO JK=1,NDGL
                  ZPDG(JLON,JGL,JJ,JK)=ZPDG(JLON,JGL,JJ,JK)*ZRED
                  ZPDG(JJ,JK,JLON,JGL)=ZPDG(JJ,JK,JLON,JGL)*ZRED
                ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      WRITE(NULOUT,*) ' Number of modified gridpoints :',JCOUNT

!*    4. Correction on correlation structure
!        -----------------------------------

      WRITE(NULOUT,*) 'RELAXING CORRELATIONS TO FILE CORREF:'
      ZLAX=0.04
      WRITE(NULOUT,*) ' relaxation factor=',ZLAX
      DO JLON=1,NDLON
        DO JGL=1,NDGL
          ZCLI(JLON,JGL)=SQRT(ZPDG(JLON,JGL,JLON,JGL))
        ENDDO
      ENDDO
      OPEN(NULUSR2,FILE='CORREF',FORM='UNFORMATTED')
      DO J1=1,NDLON
        DO J2=1,NDGL
          READ(NULUSR2) ((ZREF(JJ,JK),JJ=1,NDLON),JK=1,NDGL)
          DO JJ=1,NDLON
            DO JK=1,NDGL
              ZPDG(J1,J2,JJ,JK)=(1.-ZLAX)*ZPDG(J1,J2,JJ,JK)+
     &         ZLAX*ZREF(JJ,JK)*ZCLI(JJ,JK)*ZCLI(J1,J2)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CLOSE(NULUSR2)

!*    5. Rebuild spectral vorticity matrix
!        ---------------------------------


!       5.1 Into Gridpoint space

      CALL COVRESP(ZPDG)

!       5.2 Into Vorticity

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPDI(JN)
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPDI(JN)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE COVNOLI
