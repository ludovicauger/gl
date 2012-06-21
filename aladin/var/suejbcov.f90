      SUBROUTINE SUEJBCOV


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : LELAM
      USE YOMJG    , ONLY : LNONSEP  ,LSTABAL  ,NJBVERB   ,LJBTEST ,
     &            LJBENER 
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *SUEJBCOV* - Setup of the background error constraint Jb for ALADIN

!     Purpose. Set up the error covariance model.
!     --------

!     Interface. CALL SUEJBCOV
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

!     Author : Andras Horanyi *CNRM/GMAP/EXT* (based on SUJBCOV)
!     --------

!     Modifications :
!     ---------------
!     97-11-?? Original     
!     98-04-20 : M. Siroka : adaptation of new Jb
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

!     -----------------------------------------------------------------

!        1. Set up parameters and data

!     (namelist NAMJG has already been set up in SUJB under SU0YOMA)

!           1.1 Select and describe type of Jb configuration

      IF (LNONSEP .AND. .NOT.LSTABAL .AND. .NOT.LJBENER) THEN
        CLJBTYPE='NONSEP93'
        WRITE(NULOUT,*) ' Using non-separable formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' developed at ECMWF in 1993 ',
     &    'by F. Rabier, E. Andersson, T. McNally'
        WRITE (NULOUT,*) 
     &   ' IN ALADIN THIS OPTION IS DEVELOPED AS FIRST TRIAL, BUT
     &   SHOULD DISAPPEAR IN CASE OF PROPERLY WORKING STABAL96'
!        CALL ABOR1 (' ABORT CALLED IN SUEJBCOV ')
 
      ELSEIF (LNONSEP .AND. LSTABAL) THEN
        CLJBTYPE='STABAL96'
        WRITE(NULOUT,*) ' Using stat balance formulation ',CLJBTYPE
        WRITE(NULOUT,*) ' developed at ECMWF in 1996 ',
     &    'by J. Derber'
        WRITE (NULOUT,*) 
     &   ' REMARK: THIS WILL BE THE ONLY VALID OPTION FOR Jb IN 
     &    IN THE FUTURE ALADIN'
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
     &    (CLJBTYPE.EQ.'STABAL96')    ) THEN
!       covariances are function of total wavenumber n
!        they are function of efficient wavenumber k*
        ALLOCATE (ZCOVTPS(NFLEVG+1,NFLEVG+1,0:NSMAX))
        ALLOCATE (ZCOVP(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE (ZCOVU(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE (ZCOVD(NFLEVG,NFLEVG,0:NSMAX))
        ALLOCATE (ZCOVQ(NFLEVG,NFLEVG,0:NSMAX))
      ELSE
        CALL ABOR1('SUEJBCOV:BAD CLJBTYPE FOR ARRAY ALLOCATION')
      ENDIF

!     Read data from ad hoc files for model geometry & variables
!     Also compute the P->(T,Ps) operator when converting covTPs into covP
 
      IF (CLJBTYPE.EQ.'NONSEP93') THEN
        CALL SUEJBDAT(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &                SIZE(ZCOVP,1),SIZE(ZCOVP,3))
      ELSEIF (CLJBTYPE.EQ.'STABAL96') THEN
        CALL SUEJBDAT96(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,
     &                  ZCOVQ,SIZE(ZCOVP,1),SIZE(ZCOVP,3))
      ENDIF


!        2. Set up error covariance operator

!     Set up main correlation operator (spectral)
      CALL SUEJBCOR(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &             SIZE(ZCOVP,1),SIZE(ZCOVP,3))
!     Set up standard error operator (gridpoint)
      CALL SUEJBSTD(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,ZCOVU,ZCOVD,ZCOVQ,
     &             SIZE(ZCOVP,1),SIZE(ZCOVP,3))
!     Set up balance constraints (multivariate correlations)
      CALL SUEJBBAL(CLJBTYPE,NJBVERB)
!     Set up modification operators
      CALL SUEJBMOD(CLJBTYPE,NJBVERB,ZCOVTPS,ZCOVP,
     &             SIZE(ZCOVP,1),SIZE(ZCOVP,3))
!
!  4 routines bellow are NOT DEVELOPPED for ALADIN yet !
!                                  (jun 1998  M. Siroka)
!
!     Set up mapping between model and error space
!ms      CALL SUEJBMAP

!        3. Postprocessing

!     Diagnose implied variances and correlations
!ms      CALL SUEJBDIAG(CLJBTYPE,NJBVERB)
!     Statistics to update the covariances
!ms      CALL SUEJBSTAT
!     Rewrite useful data files
!ms      CALL SUEJBWRIT

      IF ((CLJBTYPE.EQ.'NONSEP93').OR.
     &    (CLJBTYPE.EQ.'STABAL96')    ) THEN
        DEALLOCATE (ZCOVTPS)
        DEALLOCATE (ZCOVP)
        DEALLOCATE (ZCOVU)
        DEALLOCATE (ZCOVD)
        DEALLOCATE (ZCOVQ)
      ENDIF

      WRITE(NULOUT,*) 'Jb covariances have been set up now'
      WRITE(NULOUT,*) ' '

!        4. Debugging
!     Test the correctness of Jb code (activate by hand) 
      IF (LJBTEST) CALL SUEJBTEST(NJBVERB)

      RETURN
      END SUBROUTINE SUEJBCOV
