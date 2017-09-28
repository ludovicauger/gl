MODULE YOMJG

USE PARKIND1                    , ONLY : JPIM     ,JPRB
USE YOMWAVELET                  , ONLY : TYPE_WAVELETJB_CONFIG, TYPE_WAVELETJB_DATA,     &
                                       & TYPE_WAVELETJB_VCOR_STRUCT, TYPE_WAVELETJB_GRID_STRUCT
USE YEMWAVELET                  , ONLY : TYPE_LAMWAVELETJB_CONFIG, TYPE_LAMWAVELETJB_INFO,   &
                                       & TYPE_LAMWAVELET_VCOR_STRUCT, &
                                       & TYPE_LAMWAVELET_GRID_STRUCT
USE YOMJBCHVAR                  , ONLY : TYPE_JBCHVAR, DEALLOCATE_JBCHVAR
USE SPECTRAL_FIELDS_MOD         , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_VARIABLES_MOD      , ONLY : SPECTRAL_VARIABLES
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC :: TYPE_JB_STRUCT, TYPE_JB_CONFIG, TYPE_JB_CONFIG2, &
        & TYPE_JBCHVAR, JB_STRUCT, JPAEROCV, &
        & TYPE_JB_DATA, TYPE_FCEMN_STRUCT, TYPE_VCORS_STRUCT, &
        & TYPE_SPJB_VARS_INFO_STRUCT, TYPE_WAVELETJB_CONFIG, &
        & TYPE_WAVELETJB_DATA, TYPE_WAVELETJB_VCOR_STRUCT, &
        & TYPE_WAVELETJB_GRID_STRUCT, TYPE_LAMWAVELETJB_CONFIG, &
        & TYPE_LAMWAVELETJB_INFO, TYPE_LAMWAVELET_VCOR_STRUCT, &
        & TYPE_LAMWAVELET_GRID_STRUCT, &
        & DEALLOCATE_JB_STRUCT

!*
!      /YOMJG/ - Jb RELEVANT PARAMETERS

!     BILL HECKLEY     *ECMWF*

!     --------- definition of Jb through namelist NAMJG --------------------

!     LCFCE  : .T. ===> Use horizontally constant background errors   T= YES
!     LSPFCE : .T. ===> background error normalization in spectral space
!     L3DBGERR:.T. ===> Use 3d (nonseperable) variances of background error
!     LJBTEST  To activate the technical test of Jb components
!     REDNMC   Rate of standard deviation reduction from the NMC covariances
!     REDQGLOLAM: Factor between sigmab(q) from GLObal model Arpege and the LAM Aladin  
!     LFACHRO: Increase climate variance in tropics using ad hoc factor
!     LCLMSFCE: Use climatalogical variances in error growth model
!     LRDQERR: T=Read background error for Q from file. F=Calculate it.
!     LSBLATLONG: T=errgrib on lat/lon grid, F=errgrib on Gaussian grid
!     NGEOCOR:   1 ===> (default) homogeneous correlations on work sphere
!                2 ===> homogeneous correls on geographical sphere using SPDICO
!                 OPTION REMOVED
!     NJBVERB  level of diagnostics printouts in Jb setups : (default is 1)
!              0=terse  1=normal  2=verbose
!     LJBENER  make Jb equal to a total energy scalar product
!     RAMENER  amount of energy vs. standard Jb (LJBENER option)
!     RSCENER  scaling of the total energy Jb (LJBENER option)
!     LCORCOSU enforce compactly supported correlations
!     LCORCOSU_VCOR compact support on vertical correlations (instead of covariances)
!     LJGNRSGP normalize forecast gridpoint fields (q and o3) in spectral space
!     L_JBVCOORD:  .T. ===> correlations in "Jb vertical coordinates"
!     LJB_UNIVARIATE:    .T. => Jb is univariate. No balance operators.
!     LJB_OMEGA_BALANCE: .T. => balance operator includes an omega equation
!     LJB_OMEGA_BALANCE_RELAX : .T. => Apply optional scale-dependent relaxation of omega balance
!     LJB_NONLINEAR_BALANCE: .T. => use the linearized nonlinear balance eqn.
!     LJB_NONLINEAR_BALANCE_RELAX : .T. => Apply optional scale-dependent relaxation of non linear balance
!     LJB_NONLINEAR_BALANCE_THR : .T. => Apply optional threshold on the background vorticity used to linearize non linear balance
!     LJB_NONLINEAR_CVHUM: .T. => use the nonlinearly normalized relative
!                                 humidity control variable
!                                 (linearized in the inner loops)
!     LJB_NONLINEAR_CVO3: .T. => use the nonlinearly normalized ozone
!                                 control variable
!                                 (linearized in the inner loops)
!     LJB_SUPSAT: .T. => humidity cv with supersaturation and q-T balance
!     LJB_EDAQERR: .T. => relative errors read in and used in humidity control variable 
!                         instead of normalization look-up table. Option under LJB_NONLINEAR_CVHUM=.T.
!     LJB_SEPQERR: .T. => standard modification of errors to prescribed global mean profile
!     LJBBALBETA: .T. => use the beta-plane balance for Aladin Jb
!     NPSMAX: truncation of the bi-Fourier f for the beta-plane in Aladin Jb
!     TMEANUVER: Vertical profiles of std dev for Aladin mean wind components (U,V)
!     ELC is a length-scale at which the omega and non-linear balances
!     are (optionally) relaxed to a zero value
!     THRVORTNL is the threshold value applied (optionnaly) on the background vorticity of non linear balance
!     LJB_TLBALSTAT: .T. => Use TL instead of full balance operators when 
!                           generating BG statistics
!     RJB_CSLEN: Compact support length scale when generating BG statistics
!     LBALSTRATO: .T. => use the balance operators in stratosphere
!     NLEVBAL0, NLEVBAL1: levels for switching off balance in the stratoshere
!     COEQTERMJB: Weight given to humidity term in total-energy Jb
!     --------------------  Jb Internal arrays ------------------------

!     FGSCNM3D: INVERSE HORIZONTAL PREDICTION ERROR CORRELATION MATRIX
!               IN SPECTRAL SPACE - FOR VARIABLES IN SPA3JB
!     FGSCNM2D: INVERSE HORIZONTAL PREDICTION ERROR CORRELATION MATRIX
!               IN SPECTRAL SPACE - FOR VARIABLES IN SPA2JB

!     FP2TPS  : P TO T,PS OPERATOR - NEEDED FOR CVAR2IN/AD

!     FCEMN3D : global mean profiles of bg errors for fields in SPA3JB
!     FCEMN2D : global mean profiles of bg errors for fields in SPA2JB
!     FCEMN   : global mean bg errors for fields not in JB
!                     (Used in the forecast-error calculation, only.)
!         %PS : Global rms values of background errors (lnsp)
!         %U  : Global rms values of background errors (zonal wind component)
!         %Z  : Global rms values of background errors (height)
!         %T  : Global rms values of background errors (temperature)

!     FCEIMN  : Global rms values of input background errors

!     VCORS   : Structure containing vertical correlation matrices
!     VCORS%EVALS : MATRIX OF EIGENVALUES OF VERTICAL CORRELATIONS
!     VCORS%EVECS : MATRIX OF EIGENVECTORS OF VERTICAL CORRELATIONS

!     FGMWNE : MASS-WEIGHTED NORMALIZED FC ERRORS FROM OI

!     STPS(:,:,:),SDIV(:,:,:),SO3(:,:,:),BFACT1(:),BFACT2(:) : coefficients
!        of the generalized statistical balance operator (J. Derber)
!     SHUM(:,:,:),BFACT(:) - extension of new JB for ALADIN
!     SCORI_R(:),SCORI_I(:) : bi-Fourier f for JB in ALADIN

!     N_SPJB_VARS    : number of model variables that have a
!                      spectral representation in SPA3JB/SPA2JB.
!     M_GRIBCODES     : Used for NAMELIST input of the GRIB codes that
!                       identify each variable in Jb. These codes are
!                       used to match Jb variable with model variables.
!     M_GRIBCODES_FCE : Used for NAMELIST input of the GRIB codes that
!                       identify the forecast error fields.
!     C_COR_STRINGS   : Used for NAMELIST input of they strings that
!                       identify each variable in Jb. These strings are
!                       used to match Jb variables with data in the ".cv"
!                       statistics file.
!     SPJB_VARS_INFO : information about the fields in SPA3JB/SPA2JB.

!     FCEBUF          : buffer for forecast error standard deviations
!     FCERENBUF       : buffer for optional fce normalisation factors
!     GPBUF_JBVCOORD  : buffer to hold Jb vertical levels
!     BLTOP           : pressure at the top of the boundary layer


!     --------------- Jb internal variables ----------------------------

!     LCTLFG   Keep FG in control space (i.e. do not use LSUBBG)
!     LSUBBG   .T. ===> CHAVAR subtracts background
!              .F. ===> CHAVAR assumes background already subtracted
!              This is an internal switch used to control the
!              operation of routines CVAR2, CVAR3, CVARBL, FLTRG and
!              their inverses and adjoints.

!     NOFCEF : Number of fields on forecast error file
!     NOMSPEC : Number of variables spectral in model space

!     NSMAX_JB max meridian wave number for B stats.
!     NMSMAX_JB max zonal wave number for B stats.
!-------------- GEMS specific variables ------------------------
!     NAEROCV: Number of aerosol-related control variables
!     JPAEROCV: Max number of aerosol-related control variables

!-------------- Ensemble bg statistics calculation ----------------

!     LFLTBGVARENS  .T. Filter the ensemble variances
!     LFLTBGVARENS_STORE  .T. Store members or calculate variances on the fly
!     LFLTBGCALC_CRT      .T. Filter the variances on the fly with criterion
!     LFLTBGCALC_GAUSS    .T. Use Gaussian version of the criterion (general otherwise)
!     LFLTBGCALC    .T. Calculate objectives filters for ens variances
!     LOBJTRUNC     .T. Calculate objective truncation of the filter
!     NSMAXT        Calculations are performed on a grid NSMAX, while
!                   results are truncated to NSMAXT (to avoid aliasing)
!     NFLEVTR       Vertical geometry of the input truncation file

!-------------- Inflation of ensemble members ---------------------
!     LINFLATCALC   .T. Calculate inflation factors
!     LENSMEAN_CALC .T. Calculate ensemble mean

!-------------- Specific Humidity variances inflation --------------
!     LREDNMCQ
!     REDNMC_Q
!     LSBQ_STRATOLOW .T. Set stratospheric values to 1.E-8
!
! Modifications
! -------------
!     M. Fisher   7-March-2012 Moved DEALLOCATES out of DEALGES into module
!-------------------------------------------------------------------------------


INTEGER(KIND=JPIM), PARAMETER :: JPAEROCV=1 ! Change to 2 if running with dual control variable

TYPE TYPE_JB_CONFIG   ! Namelist variables
  LOGICAL :: LRDQERR
  LOGICAL :: LREDNMCQ
  LOGICAL :: L3DBGERR
  LOGICAL :: LCFCE
  LOGICAL :: LCTLFG
  LOGICAL :: LSBLATLONG
  LOGICAL :: LJBTEST
  LOGICAL :: LSPFCE
  LOGICAL :: LJBENER
  LOGICAL :: LFACHRO
  LOGICAL :: LCLMSFCE
  LOGICAL :: LCORCOSU
  LOGICAL :: LCORCOSU_VCOR
  LOGICAL :: L_JBVCOORD
  LOGICAL :: LJB_UNIVARIATE
  LOGICAL :: LJB_OMEGA_BALANCE
  LOGICAL :: LJB_OMEGA_BALANCE_RELAX
  LOGICAL :: LJB_NONLINEAR_BALANCE
  LOGICAL :: LJB_NONLINEAR_BALANCE_RELAX
  LOGICAL :: LJB_NONLINEAR_BALANCE_THR
  LOGICAL :: LJB_NONLINEAR_CVHUM
  LOGICAL :: LJB_NONLINEAR_CVO3
  LOGICAL :: LJB_SUPSAT
  LOGICAL :: LJB_EDAQERR
  LOGICAL :: LJB_SEPQERR
  LOGICAL :: LJBBALBETA
  LOGICAL :: LJB_PSOT 
  LOGICAL :: LFLTBGVARENS
  LOGICAL :: LFLTBGVARENS_STORE
  LOGICAL :: LFLTBGCALC
  LOGICAL :: LFLTBGCALC_CRT
  LOGICAL :: LFLTBGCALC_GAUSS
  LOGICAL :: LJBSIGB_UV
  LOGICAL :: LGP_FLTBGCALC 
  LOGICAL :: LOBJTRUNC
  LOGICAL :: LJB_TLBALSTAT
  LOGICAL :: LBALSTRATO
  LOGICAL :: LSBQ_STRATOLOW
  LOGICAL :: LINFLATCALC
  LOGICAL :: LENSMEAN_CALC
  LOGICAL :: LJB_NETCDF_IO
  
  INTEGER(KIND=JPIM) :: NGEOCOR
  INTEGER(KIND=JPIM) :: NJBVERB
  INTEGER(KIND=JPIM) :: NPSMAX
  INTEGER(KIND=JPIM) :: NSMAXT
  INTEGER(KIND=JPIM) :: NFLEVTR
  INTEGER(KIND=JPIM) :: NLEVBAL0
  INTEGER(KIND=JPIM) :: NLEVBAL1
  INTEGER(KIND=JPIM) :: NLEV_REDINC
  INTEGER(KIND=JPIM) :: N_SPJB_VARS
  INTEGER(KIND=JPIM) :: NSMAX_JB
  INTEGER(KIND=JPIM) :: NMSMAX_JB
  INTEGER(KIND=JPIM) :: NBALTYPE_PSOT
  INTEGER(KIND=JPIM) :: NLOC_PSOT_I
  INTEGER(KIND=JPIM) :: NLOC_PSOT_J
  INTEGER(KIND=JPIM) :: NLOC_PSOT_K
  
  REAL(KIND=JPRB) :: REDNMC
  REAL(KIND=JPRB) :: REDNMC_Q
  REAL(KIND=JPRB) :: REDQGLOLAM
  REAL(KIND=JPRB) :: RAMENER
  REAL(KIND=JPRB) :: RSCENER
  REAL(KIND=JPRB) :: RJB_CSLEN
  REAL(KIND=JPRB) :: ELC
  REAL(KIND=JPRB) :: THRVORTNL
  REAL(KIND=JPRB) :: COEQTERMJB

  TYPE(SPECTRAL_VARIABLES) :: SPVARS
END TYPE TYPE_JB_CONFIG

TYPE TYPE_JB_CONFIG2   ! Namelist variables that must be set up after the
                       ! variables in TYPE_JB_CONFIG
  INTEGER(KIND=JPIM), DIMENSION(100) :: M_GRIBCODES
  INTEGER(KIND=JPIM), DIMENSION(100) :: M_GRIBCODES_FCE
  CHARACTER(LEN=40) , DIMENSION(100) :: C_COR_STRINGS
END TYPE TYPE_JB_CONFIG2

TYPE TYPE_JB_DATA
  LOGICAL :: LJGNRSGP
  LOGICAL :: LSUBBG
  INTEGER(KIND=JPIM) :: NOFCEF
  INTEGER(KIND=JPIM) :: NAEROCV
  INTEGER(KIND=JPIM) :: NOMSPEC
  INTEGER(KIND=JPIM),ALLOCATABLE :: ISPECFIDS(:)

  REAL(KIND=JPRB), POINTER :: REDINC(:)               => NULL()
  REAL(KIND=JPRB), POINTER :: FP2TPS(:,:,:)           => NULL()
  REAL(KIND=JPRB), POINTER :: FGSCNM3D(:,:,:)         => NULL()
  REAL(KIND=JPRB), POINTER :: FGSCNM2D(:,:)           => NULL()
  REAL(KIND=JPRB), POINTER :: TMEANUVER(:,:)          => NULL()
  REAL(KIND=JPRB), POINTER :: FCEMN3D(:,:)            => NULL()
  REAL(KIND=JPRB), POINTER :: FCEMN2D(:)              => NULL()
  REAL(KIND=JPRB), POINTER :: FCEIMN(:)               => NULL()
  REAL(KIND=JPRB), POINTER :: FGMWNE(:)               => NULL()
  REAL(KIND=JPRB), POINTER :: STPS(:,:,:)             => NULL()
  REAL(KIND=JPRB), POINTER :: SDIV(:,:,:)             => NULL()
  REAL(KIND=JPRB), POINTER :: SO3(:,:,:)              => NULL()
  REAL(KIND=JPRB), POINTER :: BFACT1(:)               => NULL()
  REAL(KIND=JPRB), POINTER :: BFACT2(:)               => NULL()
  REAL(KIND=JPRB), POINTER :: SHUM(:,:,:)             => NULL()
  REAL(KIND=JPRB), POINTER :: BFACT(:)                => NULL()
  REAL(KIND=JPRB), POINTER :: SCORI_R(:)              => NULL()
  REAL(KIND=JPRB), POINTER :: SCORI_I(:)              => NULL()
  REAL(KIND=JPRB), POINTER :: BLTOP(:)                => NULL()

  REAL (KIND=JPRB), POINTER :: FCEBUF (:,:,:)         => NULL ()
  REAL (KIND=JPRB), POINTER :: FCERENBUF (:,:,:)      => NULL ()
  LOGICAL                   :: LFILLED_FCEBUF         = .FALSE.
  LOGICAL                   :: LFILLED_FCERENBUF      = .FALSE.
  REAL (KIND=JPRB), POINTER :: GPBUF_JBVCOORD (:,:,:) => NULL ()
  TYPE(SPECTRAL_FIELD)     :: SPJB
END TYPE TYPE_JB_DATA

TYPE TYPE_FCEMN_STRUCT
  REAL(KIND=JPRB) :: PS
  REAL(KIND=JPRB) :: PSU
  REAL(KIND=JPRB), POINTER :: U (:)           => NULL()
  REAL(KIND=JPRB), POINTER :: Z (:)           => NULL()
  REAL(KIND=JPRB), POINTER :: T (:)           => NULL()
  REAL(KIND=JPRB), POINTER :: O3(:)           => NULL()
END TYPE TYPE_FCEMN_STRUCT

TYPE TYPE_VCORS_STRUCT
  REAL(KIND=JPRB), POINTER :: EVALS(:,:)      => NULL()
  REAL(KIND=JPRB), POINTER :: EVECS(:,:,:)    => NULL()
END TYPE TYPE_VCORS_STRUCT

TYPE TYPE_SPJB_VARS_INFO_STRUCT
  INTEGER(KIND=JPIM) :: IFID        ! Field identifier
  INTEGER(KIND=JPIM) :: IGRIBCODE     ! GRIB code for model field
  INTEGER(KIND=JPIM) :: IGRIBCODE_FCE ! GRIB code for background error
  INTEGER(KIND=JPIM) :: IPT         ! index into model (SPA3/SPA2/SPGFL/GLF)
  INTEGER(KIND=JPIM) :: IPTJB       ! index into SPA3JB/SPA2JB
  INTEGER(KIND=JPIM) :: IPTFCE      ! index into FCEBUF
  INTEGER(KIND=JPIM) :: IPTBG       ! index into SP7A3, GP7A3 or SP7A2
  LOGICAL            :: L_IN_SPA3   ! .T. => maps to model SPA3 array
  LOGICAL            :: L_IN_SPA2   ! .T. => maps to model SAP2 array
  LOGICAL            :: L_IN_SPGFL  ! .T. => maps to model SPGFL array
  LOGICAL            :: L_IN_GPGFL  ! .T. => maps to model GPGFL array
  LOGICAL            :: L_SPEC_MODEL ! True if spectral field in model
  CHARACTER(LEN=40)  :: COR_STRING  ! Identifying string in ".cv" file
END TYPE TYPE_SPJB_VARS_INFO_STRUCT

TYPE TYPE_JB_STRUCT
  TYPE (TYPE_JB_CONFIG)                        :: CONFIG
  TYPE (TYPE_JB_CONFIG2)                       :: CONFIG2
  TYPE (TYPE_JB_DATA)                          :: JB_DATA
  TYPE (TYPE_FCEMN_STRUCT)                     :: FCEMN
  TYPE (TYPE_VCORS_STRUCT),            POINTER :: VCORS(:)           => NULL()
  TYPE (TYPE_SPJB_VARS_INFO_STRUCT),   POINTER :: SPJB_VARS_INFO(:)  => NULL()
  TYPE (TYPE_WAVELETJB_CONFIG)                 :: WJBCONF
  TYPE (TYPE_WAVELETJB_DATA)                   :: WJBDATA
  TYPE (TYPE_WAVELETJB_VCOR_STRUCT),   POINTER :: WAVELET_VCORS(:,:) =>NULL()
  TYPE (TYPE_WAVELETJB_GRID_STRUCT),   POINTER :: GRID_DEFINITION(:) =>NULL()
  TYPE (TYPE_LAMWAVELETJB_CONFIG)              :: LAMWAVELET_CONFIG
  TYPE (TYPE_LAMWAVELETJB_INFO)                :: LAMWAVELET_INFO
  TYPE (TYPE_LAMWAVELET_VCOR_STRUCT)           :: LAMWAVELET_VCOR
  TYPE (TYPE_LAMWAVELET_GRID_STRUCT)           :: LAMWAVELET_GRID
  TYPE (TYPE_JBCHVAR)                          :: JBCHVAR
END TYPE TYPE_JB_STRUCT

TYPE(TYPE_JB_STRUCT), POINTER :: JB_STRUCT => NULL()

!     ------------------------------------------------------------------

CONTAINS

!     ------------------------------------------------------------------

SUBROUTINE DEALLOCATE_JB_DATA (YD_JBD)
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE SPECTRAL_FIELDS_MOD, ONLY : ALLOCATED_SPEC, DEALLOCATE_SPEC

  TYPE(TYPE_JB_DATA), INTENT(INOUT) :: YD_JBD
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_JB_DATA',0,ZHOOK_HANDLE)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%REDINC)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FP2TPS)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FGSCNM3D)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FGSCNM2D)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%TMEANUVER)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FCEMN3D)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FCEMN2D)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FCEIMN)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%FGMWNE)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%STPS)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%SDIV)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%SO3)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%BFACT1)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%BFACT2)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%SHUM)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%BFACT)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%SCORI_R)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%SCORI_I)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_JBD%BLTOP)

  IF (ASSOCIATED (YD_JBD%FCEBUF)) THEN
    DEALLOCATE (YD_JBD%FCEBUF)
    NULLIFY (YD_JBD%FCEBUF)
    YD_JBD%LFILLED_FCEBUF = .FALSE.
  ENDIF

  IF (ASSOCIATED (YD_JBD%FCERENBUF)) THEN
    DEALLOCATE (YD_JBD%FCERENBUF)
    NULLIFY (YD_JBD%FCERENBUF)
    YD_JBD%LFILLED_FCERENBUF = .FALSE.
  ENDIF

  IF (ASSOCIATED (YD_JBD%GPBUF_JBVCOORD)) THEN
    DEALLOCATE (YD_JBD%GPBUF_JBVCOORD)
    NULLIFY (YD_JBD%GPBUF_JBVCOORD)
  ENDIF

  IF (ALLOCATED_SPEC(YD_JBD%SPJB)) CALL DEALLOCATE_SPEC(YD_JBD%SPJB)
  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_JB_DATA',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_JB_DATA 

!     ------------------------------------------------------------------

SUBROUTINE DEALLOCATE_FCEMN_STRUCT (YD_FS)
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  TYPE(TYPE_FCEMN_STRUCT), INTENT(INOUT) :: YD_FS
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_FCEMN_STRUCT',0,ZHOOK_HANDLE)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_FS%U )
  CALL DEALLOCATE_IF_ASSOCIATED(YD_FS%Z )
  CALL DEALLOCATE_IF_ASSOCIATED(YD_FS%T )
  CALL DEALLOCATE_IF_ASSOCIATED(YD_FS%O3)
  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_FCEMN_STRUCT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_FCEMN_STRUCT

!     ------------------------------------------------------------------

SUBROUTINE DEALLOCATE_VCORS_STRUCT (YD_VS)
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  TYPE(TYPE_VCORS_STRUCT), INTENT(INOUT) :: YD_VS
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_VCORS_STRUCT',0,ZHOOK_HANDLE)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_VS%EVALS)
  CALL DEALLOCATE_IF_ASSOCIATED(YD_VS%EVECS)
  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_VCORS_STRUCT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_VCORS_STRUCT

!     ------------------------------------------------------------------

SUBROUTINE DEALLOCATE_JB_STRUCT (YD_JBS)
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMWAVELET, ONLY : DEALLOCATE_WAVELETJB_DATA, &
                       & DEALLOCATE_WAVELETJB_VCOR_STRUCT, &
                       & DEALLOCATE_WAVELETJB_GRID_STRUCT
  USE YEMWAVELET, ONLY : DEALLOCATE_LAMWAVELETJB_INFO, &
                       & DEALLOCATE_LAMWAVELET_VCOR_STRUCT, &
                       & DEALLOCATE_LAMWAVELET_GRID_STRUCT

  TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JBS

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM) :: J, JI, JJ

  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_JB_STRUCT',0,ZHOOK_HANDLE)

  CALL DEALLOCATE_JB_DATA (YD_JBS%JB_DATA)
  CALL DEALLOCATE_FCEMN_STRUCT (YD_JBS%FCEMN)

  IF (ASSOCIATED(YD_JBS%VCORS)) THEN
    DO J=1,SIZE(YD_JBS%VCORS)
      CALL DEALLOCATE_VCORS_STRUCT (YD_JBS%VCORS(J))
    ENDDO
    DEALLOCATE(YD_JBS%VCORS)
    YD_JBS%VCORS => NULL()
  ENDIF

  IF(ASSOCIATED(YD_JBS%SPJB_VARS_INFO)) DEALLOCATE(YD_JBS%SPJB_VARS_INFO)

  CALL DEALLOCATE_WAVELETJB_DATA (YD_JBS%WJBDATA)

  IF (ASSOCIATED(YD_JBS%WAVELET_VCORS)) THEN
    DO JJ=LBOUND(YD_JBS%WAVELET_VCORS,2),UBOUND(YD_JBS%WAVELET_VCORS,2)
      DO JI=LBOUND(YD_JBS%WAVELET_VCORS,1),UBOUND(YD_JBS%WAVELET_VCORS,1)
        CALL  DEALLOCATE_WAVELETJB_VCOR_STRUCT (YD_JBS%WAVELET_VCORS(JI,JJ))
      ENDDO
    ENDDO
    DEALLOCATE (YD_JBS%WAVELET_VCORS)
    YD_JBS%WAVELET_VCORS => NULL()
  ENDIF

  IF (ASSOCIATED(YD_JBS%GRID_DEFINITION)) THEN
    DO J=1,SIZE(YD_JBS%GRID_DEFINITION)
      CALL DEALLOCATE_WAVELETJB_GRID_STRUCT(YD_JBS%GRID_DEFINITION(J))
    ENDDO
    DEALLOCATE(YD_JBS%GRID_DEFINITION)
    YD_JBS%GRID_DEFINITION => NULL()
  ENDIF

  CALL DEALLOCATE_LAMWAVELETJB_INFO (YD_JBS%LAMWAVELET_INFO)
  CALL DEALLOCATE_LAMWAVELET_VCOR_STRUCT (YD_JBS%LAMWAVELET_VCOR)
  CALL DEALLOCATE_LAMWAVELET_GRID_STRUCT (YD_JBS%LAMWAVELET_GRID)
  CALL DEALLOCATE_JBCHVAR(YD_JBS%JBCHVAR)
  
  IF (LHOOK) CALL DR_HOOK('YOMJG:DEALLOCATE_JB_STRUCT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_JB_STRUCT

!     ------------------------------------------------------------------

END MODULE YOMJG

