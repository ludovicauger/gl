      SUBROUTINE SUJBCOV


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMJG    , ONLY : LNONSEP  ,LSTABAL  ,LJBTEST  ,LJBENER  ,
     &            NJBVERB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : LEKF
      USE YOMKAL   , ONLY : LEXPJB

#ifdef DOC
!**** *SUJBCOV* - Setup of the background error constraint Jb

!     Purpose. Set up the error covariance model.
!     --------

!     Interface. CALL SUJBCOV
!     ----------

!     Implicit arguments : parameters in common YOMJG (already set up in SUJB)
!     -------------------- and Jb-related files.

!     Method.
!     -------
!        Read data from specific files.
!        Build error covariance operator or its inverse, including
!         spectral and gridpoint correlations, gridpoint variances,
!         mapping from model to error variables (e.g. balance).
!        Initialize Jb operator.
!        Diagnose the implied variances and/or structure functions.

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!     96-07-16 F.Bouttier : create stat bal config for John Derber
!     97-09-24 E.Holm     : include ozone (stabal96 and GSA file only)
!     97-11-13 JN.Thepaut : New Jb at DMN also
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!       Type of Jb setup (use it to maintain self-consistent options !)
!       Shall depend only on namelist variables
      CHARACTER CLJBTYPE*10
!       Covariance matrices for each parameter :
      REAL,ALLOCATABLE :: ZCOVTPS(:,:,:)    ! (T,Ps) for diagnostics
      REAL,ALLOCATABLE :: ZCOVP(:,:,:)      ! Balanced mass
      REAL,ALLOCATABLE :: ZCOVU(:,:,:)      ! Unbalanced mass
      REAL,ALLOCATABLE :: ZCOVD(:,:,:)      ! Divergence
      REAL,ALLOCATABLE :: ZCOVQ(:,:,:)      ! Specific humidity
      REAL,ALLOCATABLE :: ZCOVO3 (:,:,:)    ! Ozone mass mixing ratio
      CHARACTER*35 CLINE
!     -----------------------------------------------------------------

      CLINE='----------------------------------'

!        1. Set up parameters and data

!     (namelist NAMJG has already been set up in SUJB under SU0YOMA)

!           1.1 Select and describe type of Jb configuration

      IF (LNONSEP .AND. .NOT.LSTABAL .AND. .NOT.LJBENER) THEN
        CLJBTYPE='NONSEP93'
        WRITE(NULOUT,*) ' Using non-separable formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' developed at ECMWF in 1993 ',
     &    'by F. Rabier, E. Andersson, T. McNally'
      ELSEIF (LNONSEP .AND. LSTABAL) THEN
        CLJBTYPE='STABAL96'
        WRITE(NULOUT,*) ' Using stat balance formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' developed at ECMWF in 1996 ',
     &    'by J. Derber'
      ELSEIF (LJBENER) THEN
        CLJBTYPE='TOTENRGY'
        WRITE(NULOUT,*) ' Using a total energy formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' to simulate a scaled energy inner product ',
     &      ' (J. Barkmeijer, F. Bouttier ECMWF 1996)'
      ELSE
        CLJBTYPE='SEP91'
        WRITE(NULOUT,*) ' Using separable formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' developed at ECMWF in 1991 ',
     &   ' by W. Heckley, J.-N. Thepaut, P. Courtier'
        CALL ABOR1
     &   ('SUJBCOV:Jb option no longer implemented (no SUVPECM)')
      ENDIF

!     Insert above your favourite Jb configuration

!          1.2 Allocate work arrays

      IF ((CLJBTYPE.EQ.'NONSEP93').OR.
     &    (CLJBTYPE.EQ.'STABAL96').OR.
     &    (CLJBTYPE.EQ.'TOTENRGY')    ) THEN
!       covariances are function of total wavenumber n
        ALLOCATE (ZCOVTPS(NFLEVG+1,NFLEVG+1,0:NSMAX))
        ALLOCATE (ZCOVP  (NFLEVG,  NFLEVG,  0:NSMAX))
        ALLOCATE (ZCOVU  (NFLEVG,  NFLEVG,  0:NSMAX))
        ALLOCATE (ZCOVD  (NFLEVG,  NFLEVG,  0:NSMAX))
        ALLOCATE (ZCOVQ  (NFLEVG,  NFLEVG,  0:NSMAX))
        ALLOCATE (ZCOVO3 (NFLEVG,  NFLEVG,  0:NSMAX))
      ELSE
        CALL ABOR1('SUJBCOV:BAD CLJBTYPE FOR ARRAY ALLOCATION')
      ENDIF

!     Read data from ad hoc files for model geometry & variables
!     Also compute the P->(T,Ps) operator when converting covTPs into covP
      IF (CLJBTYPE.EQ.'STABAL96') THEN
        CALL SUJBDAT(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &               ZCOVO3,SIZE(ZCOVP,1),SIZE(ZCOVP,3))
      ELSE
        CALL SUJBDON(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &               SIZE(ZCOVP,1),SIZE(ZCOVP,3))
      ENDIF

!        2. Set up error covariance operator

!     Set up main correlation operator (spectral)
      CALL SUJBCOR(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &             ZCOVO3,SIZE(ZCOVP,1),SIZE(ZCOVP,3))
!     Set up standard error operator (gridpoint)
      CALL SUJBSTD(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &             ZCOVO3,SIZE(ZCOVP,1),SIZE(ZCOVP,3))
      IF (CLJBTYPE/='TOTENRGY') THEN
!     Set up balance constraints (multivariate correlations)
        CALL SUJBBAL(CLJBTYPE,NJBVERB)
      ENDIF
!     Set up modification operators
      CALL SUJBMOD(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,
     &             SIZE(ZCOVP,1),SIZE(ZCOVP,3))
!     Set up mapping between model and error space
      CALL SUJBMAP
      IF (LEKF) THEN
        WRITE(NULOUT,*) '---- Set up Explicit Kalman filter --',CLINE
        CALL SUFKAL
        WRITE(NULOUT,*) '---- Resuming Jb setups -------------',CLINE
        IF (LEXPJB) CALL SUJBKAL
      ENDIF

!        3. Postprocessing

!     Diagnose implied variances and correlations
      CALL SUJBDIAG(CLJBTYPE,NJBVERB)
!     Statistics to update the covariances
      CALL SUJBSTAT
!     Rewrite useful data files
      CALL SUJBWRIT

      IF ((CLJBTYPE.EQ.'NONSEP93').OR.
     &    (CLJBTYPE.EQ.'STABAL96').OR.
     &    (CLJBTYPE.EQ.'TOTENRGY')    ) THEN
        DEALLOCATE (ZCOVTPS)
        DEALLOCATE (ZCOVP)
        DEALLOCATE (ZCOVU)
        DEALLOCATE (ZCOVD)
        DEALLOCATE (ZCOVQ)
        DEALLOCATE (ZCOVO3)
      ENDIF

      WRITE(NULOUT,*) 'Jb covariances have been set up now'
      WRITE(NULOUT,*) ' '

!        4. Debugging

!     Test the correctness of Jb code (activate by hand)
      IF (LJBTEST) CALL SUJBTEST(NJBVERB)

      RETURN
      END SUBROUTINE SUJBCOV
