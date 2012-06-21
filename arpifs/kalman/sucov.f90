      SUBROUTINE SUCOV

!**** *SUCOV*  - Setup of the initial covariance matrix

!     Purpose.
!     --------
!           Initialize the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *SUCOV

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Input: parameters in common YOMKAL:
!                 NSUCOV configuration
!                 RADINIT influence radius for the correlation model
!                 ERRSINI sigma-Psi for NSUCOV=0
!                 ERRZNOR,ERRSOU,ERRTROP params for NSUCOV=1(see below)
!               data in external files for NSUCOV=2,3 (see below)
!        Output: RCOVK spectral matrix in YOMCVA

!     Method.
!     -------
!        Depending on configuration NSUCOV.
!        NSUCOV=1: isotropic correlation matrix in spectral space
!        NSUCOV=2: see SUCOVZO
!        NSUCOV=3: see SUCOVAN
!        NSUCOV=4: see COVRD

!     Externals.
!     ----------
!        SUCOVZO,SUCOVAN,COVRD

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified 91-06-24 Pierre Gauthier use homogeneous-isotropic
!                          correlations from SUGERCO
!        Modified 92-09-08 Francois Bouttier *METEO-FRANCE* cleanup
!                          and various configurations
!        Modified 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZPHYS layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2
      USE YOMCVA   , ONLY : NVADIM   ,RCOVK
      USE YOMKAL   , ONLY : NSUCOV   ,RADINIT  ,ERRSINI
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA       ,RG
      USE YOMGC    , ONLY : GELAT
      USE YOMLAP   , ONLY : NASN0    ,NASM0    ,RLAPDI
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL(L)
      REAL ZPHYS(NBDYSZ),ZSPEC(1,NSPEC2)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) '--------------------------------------'
      WRITE(NULOUT,*) 'SETUP OF THE INITIAL COVARIANCE MATRIX'
      WRITE(NULOUT,*) '--------------------------------------'

!         1.1 Reset matrix

      DO J1=1,NVADIM
        DO J2=1,NVADIM
          RCOVK(J1,J2)=0.
        ENDDO
      ENDDO

!         1.2 Build correlation model (if any) around the pole

      IF ((NSUCOV.EQ.0).OR.(NSUCOV.EQ.1).OR.(NSUCOV.EQ.2)) THEN
        WRITE(NULOUT,*) 'HOMOGENEOUS ISOTROPIC CORRELATION MODEL :'
        WRITE(NULOUT,*) ' Gaussian correl exp(-r2/2a2)'
        WRITE(NULOUT,*) 'a=',RADINIT,' 1.414a=',SQRT(2.)*RADINIT
        DO J2=1,NDGL
          ZDIST=RA*(RPI/2.-GELAT(1+NSTAGP(J2)))
          ZCOR=EXP(-(ZDIST*ZDIST)/(2.*RADINIT*RADINIT))
          DO J1=1,NDLON
            ZPHYS(J1+NSTAGP(J2))=ZCOR
          ENDDO
        ENDDO

!         1.3 Compute estimate of spectral attenuation = pole value

        CALL REESPESM(1,1,ZSPEC,ZPHYS)
        ZPOLE=0.
        DO JN=0,NSMAX
          ZPOLE=ZPOLE+ZSPEC(1,NASM0(0)+JN*2)*SQRT(REAL(2*JN+1))
        ENDDO
      ENDIF
      WRITE(NULOUT,*) 'Correcting the attenuation on pole=',ZPOLE

!*    2. Build homogeneous isotropic matrix in spectral space
!        ----------------------------------------------------

      IF (NSUCOV.EQ.0) THEN

!         2.1 Renormalize to ensure pole value is unity

        DO JJ=1,NSPEC2
          ZSPEC(1,JJ)=ZSPEC(1,JJ)/ZPOLE
        ENDDO

!         2.2 Scale by streamfunction standard error

        WRITE(NULOUT,*) 'Uniform streamfunction standard error:'
        WRITE(NULOUT,*) ' sigma-Psi=',ERRSINI,' m2.s-1'
        WRITE(NULOUT,*) 'Equivalent z500 height std error at 45N:'
        WRITE(NULOUT,*) ' sigma-z500=',
     &   ERRSINI*2.*ROMEGA*SIN(RPI/4.)/RG,'m'
        DO JJ=1,NSPEC2
          ZSPEC(1,JJ)=ZSPEC(1,JJ)*ERRSINI*ERRSINI
        ENDDO

!         2.3 Fill homogeneous isotropic vorticity matrix
!             ZSPEC has spectral model state form, whereas RCOVK use
!             'old' model state form.

        DO JN=1,NSMAX
          JN0=NASN0(JN)
          JNSP=NASM0(0)+JN*2
          ZCODI=ZSPEC(1,JNSP)/SQRT(REAL(2*JN+1))*RLAPDI(JN)*RLAPDI(JN)
          RCOVK(JN0,JN0)=ZCODI
          DO JM=1,JN
            RCOVK(JN0+JM,JN0+JM)=ZCODI/2.
            RCOVK(JN0-JM,JN0-JM)=ZCODI/2.
          ENDDO
        ENDDO
        WRITE(NULOUT,*) 'HOMOGENEOUS ISOTROPIC VORTICITY MATRIX'
        WRITE(NULOUT,*) 'HAS BEEN SET UP BY SUBROUTINE SUCOV.'
      ENDIF

!*    3. Analytic zonal setup
!        --------------------

      IF (NSUCOV.EQ.1) THEN
        WRITE(NULOUT,*) 'GAUSSIAN CORRELATIONS+ANALYTIC ZONAL STDERR'
        CALL SUCOVZO(ZPOLE)
        WRITE(NULOUT,*) 'ZONAL VORTICITY COVARIANCE MATRIX'
        WRITE(NULOUT,*) 'HAS BEEN SET UP BY SUBROUTINE SUCOVZO.'
      ENDIF

!*    4. Read standard error field
!        -------------------------

      IF (NSUCOV.EQ.2) THEN
        WRITE(NULOUT,*) 'GAUSSIAN CORRELATIONS+USER SPECIFIED STDERR'
        CALL SUCOVAN(ZPOLE)
        WRITE(NULOUT,*) 'VORTICITY COVARIANCE MATRIX'
        WRITE(NULOUT,*) 'HAS BEEN SET UP BY SUBROUTINE SUCOVAN.'
      ENDIF

!*    5. Read matrix
!        -----------

      IF (NSUCOV.EQ.3) THEN
        WRITE(NULOUT,*)'USER-SPECIFIED MATRIX READ IN FILE COVINI000'
        OPEN(NULUSR2,FILE='COVINI000',FORM='UNFORMATTED')
        CALL COVREAD(NULUSR2)
        CLOSE(NULUSR2)
        WRITE(NULOUT,*) 'VORTICITY COVARIANCE MATRIX'
        WRITE(NULOUT,*) 'HAS BEEN READ IN BY SUBROUTINE COVRD.'
      ENDIF

      RETURN
      END SUBROUTINE SUCOV
