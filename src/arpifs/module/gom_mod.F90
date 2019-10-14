MODULE GOM_MOD
!
! Purpose.
! --------
!
! Manages the interpolation from model to observation space.
! There are four stages in this process:

!   1) Copy from model variables into GOM (cobs.F90) -
!         "Pre interpolation buffer" - variables are in model space
!   2) Do the interpolation -
!         "Post interpolation buffer" - variables are in observation space but on the wrong PE
!   3) Do the message passing -
!         "Pool buffer" - variables are in observation space on the correct PE
!   4) GOM variables can be used in the observation operator (hop.F90)

! User access to GOM variables is via functions that access private storage 
! areas (e.g. the pre, post and pool storage areas). 

! When adding a new GOM variable, search for "GOM**" to see
! the places where it needs to be specified: 

! GOM**1 - increase the number of GOM variables appropriately
! GOM**2 - set up the ID name of the new variable
! GOM**3 - add ID numbers in sequence
! GOM**4 - define the ID name as a string, and specify the number of dimensions
! GOM**5 - (cobs.F90 and cobsad.F90) Copy model variables to/from GOM
! GOM**6 - (preint*.F90 and below) Copy GOM variables from/to hop*.F90 "packets" 
! GOM**7 - (sugoms.F90) Define how interpolation should be done for 
!          each variable and turn on interpolation for the relevant 
!          observation types.

! There are also a few special cases:

! GOM**8  - (here) Surface U/V wind polar interpolation 
! GOM**9  - (sugoms.F90) If adding a new 3D variable, specify its size

! Elsewhere, GOM variables will be treated generically. 

! Author.
! -------
!
! Alan Geer *ECMWF* 22-Mar-2012 

! Modifications.
! --------------
! 10-Jun-2012  John Hague        Optimisation
! 08-Jan-2013  Antje Inness      Add chemistry fields (chem_assim)
! T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
! 06-May-2015  Alan Geer         Transfer grib codes through the GOM, for OOPS
! 31-Aug-2015  Alan Geer         Check bit reprod using SHA256 hash (checksum)
!  1-Feb-2016  Niels Bormann     Make latitude/longitude available
! 03-Apr-2016  Alan Geer         Works under supergom now
! 07-Apr-2016  Alan Geer         Self-checksum using SHA256 - defence against OOPS
!                                passing us a duff pointer
! 24-May-2017  Philippe Lopez    Moved accumulated precipitation from model to GOM.
! 24-Sep-2018  F. Duruisseau     Add hydrometeors conv for bayrad

!----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARDIMO  , ONLY : JPNOTP
USE YOMGLOBS , ONLY : TGLOBS
USE YOMMP0   , ONLY : NPRCIDS, MYPROC, NPROC
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE,ONLY : MPL_SEND, MPL_RECV, MPL_WAIT, MPL_ALLREDUCE, &
 & JP_BLOCKING_STANDARD, JP_NON_BLOCKING_STANDARD,MPL_COMM_OML, &
 & MPL_GATHERV, MPL_BYTES
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMLOCS, ONLY : TOBSLOCS
USE ECSORT_MIX , ONLY : KEYSORT
#ifdef __PGI
USE, INTRINSIC :: ISO_C_BINDING
#else
USE ISO_C_BINDING, ONLY : C_LOC, C_SIZEOF, C_INT8_T, C_INT64_T
#endif
USE SHA256_WRAPPER, ONLY : SHA256_HASH
USE TESTVAR_MIX, ONLY : LGOM_CHECKSUM

IMPLICIT NONE

SAVE
PRIVATE

INTERFACE GOM_MODEL_SET
  MODULE PROCEDURE GOM_MODEL_SET_1D, GOM_MODEL_SET_2D, GOM_MODEL_SET_3D
END INTERFACE

INTERFACE GOM_MODEL_GET
  MODULE PROCEDURE GOM_MODEL_GET_1D, GOM_MODEL_GET_2D, GOM_MODEL_GET_3D
END INTERFACE

INTERFACE GOM_ACCESS
  MODULE PROCEDURE GOM_ACCESS_1D, GOM_ACCESS_2D, GOM_ACCESS_3D
END INTERFACE

INTERFACE GOM_GET
  MODULE PROCEDURE GOM_GET_1D, GOM_GET_2D, GOM_GET_3D
END INTERFACE

INTERFACE GOM_SET
  MODULE PROCEDURE GOM_SET_1D, GOM_SET_2D, GOM_SET_3D
END INTERFACE

PUBLIC GID, GINTERP, TYPE_GOM, NGOMVAR, TYPE_GOM_INTERP, &
  & TYPE_GOM_ID, GOM_MISSING_VALUE, TYPE_PRE_INTERP_ACCESS
PUBLIC GOM_INITIALISE, GOM_DESTROY, &
  & GOM_MAKE_PRE_INTERP, GOM_FINISH_PRE_INTERP, &
  & GOM_MAKE_POST_INTERP, GOM_FINISH_POST_INTERP, &
  & GOM_GET_INTERPOLATION_BUFFERS, GOM_GET_PRE_BUFFER, &
  & GOM_MESSAGE_PASSING, GOM_MESSAGE_PASSING_AD, &
  & GOM_MODEL_GET, GOM_MODEL_SET, &
  & GOM_GET, GOM_SET, &
  & GOM_SET_ALL, GOM_SET_RANDOM,GOM_COPY, GOM_PRINT_RMS, GOM_DOTPROD, &
  & GOM_IS_INTERPOLATED, GOM_SET_INTERPOLATED, GOM_SET_INTERP_TYPE, &
  & GOM_PRE_INTERP_ACCESS, GOM_PRE_ON, &
  & GOM_SENDOBS_NUMBER, GOM_SENDOBS_DETAILS, & 
  & GOM_SENDOBS_NUMBER_AD, GOM_SENDOBS_DETAILS_AD, &
  & GOM_SUBVAR_CODES_SET, GOM_SUBVAR_CODES_GET, &
  & GOM_SUBVAR_NUMBER, GOM_NFLEVG, GOM_NHORIZ, &
  & GOM_ROTATE_UV, GOM_ROTATE_UV_AD, &
  & GOM_SELF_CHECKSUM, NHASH

! Interpolation strategy 
<<<<<<< HEAD
type type_gom_interp
  integer(kind=jpim) :: default               ! One of the following two, according to obshor:  
  integer(kind=jpim) :: bilinear_4point       ! laidliobs (NOBSHOR=201)
  integer(kind=jpim) :: bidimensional_12point ! laiddiobs (NOBSHOR=203)
  integer(kind=jpim) :: bilinear_4point_lsm   ! LSM dependent mode for Canari
  integer(kind=jpim) :: bilinear_4point_ocean ! Ocean-only mode for Canari
  integer(kind=jpim) :: nearest_neighbour     ! laidlic   
  integer(kind=jpim) :: nearest_neighbour_lsm ! laidlic with LSM dependence   
  integer(kind=jpim) :: set_zero   
  integer(kind=jpim) :: set_one    
end type

integer(kind=jpim), parameter :: ngomvar = 69 ! Number of GOM variables (GOM**1)
 
type type_gvar
  character(len=10)  :: var_name
  integer(kind=jpim) :: ndims
end type

type type_gom_index

  private
=======
TYPE TYPE_GOM_INTERP
  INTEGER(KIND=JPIM) :: DEFAULT               ! One of the following two, according to obshor:  
  INTEGER(KIND=JPIM) :: BILINEAR_4POINT       ! laidliobs (NOBSHOR=201)
  INTEGER(KIND=JPIM) :: BIDIMENSIONAL_12POINT ! laiddiobs (NOBSHOR=203)
  INTEGER(KIND=JPIM) :: BILINEAR_4POINT_LSM   ! LSM dependent mode for Canari
  INTEGER(KIND=JPIM) :: BILINEAR_4POINT_OCEAN ! Ocean-only mode for Canari
  INTEGER(KIND=JPIM) :: NEAREST_NEIGHBOUR     ! laidlic   
  INTEGER(KIND=JPIM) :: NEAREST_NEIGHBOUR_LSM ! laidlic with LSM dependence   
  INTEGER(KIND=JPIM) :: SET_ZERO   
  INTEGER(KIND=JPIM) :: SET_ONE    
  INTEGER(KIND=JPIM) :: SET_LAT               ! Returns the latitude to interpolate to
  INTEGER(KIND=JPIM) :: SET_LON               ! Returns the longitude to interpolate to  
END TYPE

!LLL INTEGER(KIND=JPIM), PARAMETER :: NGOMVAR = 67 ! Number of GOM variables (GOM**1)
INTEGER(KIND=JPIM), PARAMETER :: NGOMVAR = 78 ! Number of GOM variables (GOM**1)

TYPE TYPE_GVAR
  CHARACTER(LEN=10)  :: VAR_NAME
  INTEGER(KIND=JPIM) :: NDIMS
END TYPE

TYPE TYPE_GOM_INDEX

  PRIVATE
>>>>>>> mf-CY46T1_bf.02

  ! For one observation: indexes in the storage area plus other configuration.
  INTEGER(KIND=JPIM) :: ISTART_OBS           ! Start point of the observation record
  INTEGER(KIND=JPIM) :: IEND_OBS             ! End point 
  INTEGER(KIND=JPIM) :: ISTART(NGOMVAR)      ! Start point of a variable in the storage area
  INTEGER(KIND=JPIM) :: IEND(NGOMVAR)        ! End point of a variable 
  INTEGER(KIND=JPIM) :: INTERP_TYPE(NGOMVAR) ! Type of interpolation (see ginterp)
  LOGICAL            :: LINTERP(NGOMVAR)     ! Is this variable required or not?
  INTEGER(KIND=JPIM) :: INPROFILES           ! Size of dimensions: "multipoint" fields 
  INTEGER(KIND=JPIM) :: IOBTYP               ! Obs type of this observation

END TYPE

TYPE TYPE_GOM_STORE

  PRIVATE

  ! Storage area for GOM observation-space data, and its size
  REAL(KIND=JPRB),POINTER :: STORAGE(:) => NULL()
  INTEGER(KIND=JPIM)      :: ILEN_STORAGE

  ! Per-observation details for the interpolation
  TYPE(TYPE_GOM_INDEX),POINTER :: INDEX(:) => NULL()

END TYPE

! Pre-interpolation buffer and its indexing 
TYPE TYPE_PRE_INTERPOLATION

  PRIVATE

  REAL(KIND=JPRB),POINTER :: STORAGE(:,:) => NULL() ! Storage area: (grid points , fields)
  REAL(KIND=JPRB),POINTER :: RPAROB1(:)   => NULL() ! Parities for interpolation across pole (grid points) 
  INTEGER(KIND=JPIM)      :: ILEN_STORAGE ! Total fields (e.g. sum over variables and levels)
  LOGICAL                 :: ON(NGOMVAR)  ! Is this variable required for interpolation?

  INTEGER(KIND=JPIM) :: ISIZE(NGOMVAR)   ! Number of fields for this variable (e.g. number of levels)
  INTEGER(KIND=JPIM) :: ISTART(NGOMVAR)  ! Start point in the storage area for this variable
  INTEGER(KIND=JPIM) :: IEND(NGOMVAR)    ! End point in the storage area for this variable
  INTEGER(KIND=JPIM) :: ISTRIDE(NGOMVAR) ! For "3D" variables, e.g. GHG, PHYS, the size of each sub-field
  LOGICAL            :: FILLED(NGOMVAR)  ! Has the user stored anything? 

END TYPE

! Public access for slextpol in cobsall and rparob1 in slint..
TYPE TYPE_PRE_INTERP_ACCESS

  REAL(KIND=JPRB),POINTER :: STORAGE(:,:) => NULL() ! Storage area: (grid points , fields)
  REAL(KIND=JPRB),POINTER :: RPAROB1(:)   => NULL() ! Parities for interpolation across pole (grid points) 
  INTEGER(KIND=JPIM)      :: ILEN_STORAGE ! Total fields (e.g. sum over variables and levels)

END TYPE

TYPE TYPE_GOM

  PRIVATE

  ! Pre interpolation buffer (model space)
  TYPE(TYPE_PRE_INTERPOLATION)  :: PRE

  ! (observation space) GOM info  
  TYPE(TYPE_GOM_STORE) :: POST ! After interpolation on my PE
  TYPE(TYPE_GOM_STORE) :: POOL ! In observation space on my PE

  ! Interpolation settings
  INTEGER(KIND=JPIM),PUBLIC :: NOBSHOR ! 201 Bilinear, 203 BiCubic

  ! Interpolation settings on a per obstype, per variable basis
  INTEGER(KIND=JPIM) :: INTERP_TYPE(JPNOTP,NGOMVAR)
  LOGICAL            :: LINTERP(JPNOTP,NGOMVAR)

  ! Field sizes 
  INTEGER(KIND=JPIM) :: INLEVELS           ! Number of vertical levels
  INTEGER(KIND=JPIM) :: IVAR_NLEV(NGOMVAR) ! =1 if it's a surface variable, else =inlevels
  INTEGER(KIND=JPIM) :: INSUBVAR(NGOMVAR)  ! Normally 1 but not for GHG, PHYS etc.

  ! GRIB codes of each sub-variable (only used for GEMS variables so far)
  INTEGER(KIND=JPIM),POINTER :: ISUBVAR_CODE(:,:) => NULL()

  ! Mapping of the message passing (set up by mkglobstab)
  TYPE(TGLOBS),POINTER :: GLOB => NULL()

END TYPE

TYPE(TYPE_GOM_INTERP), PARAMETER :: GINTERP=TYPE_GOM_INTERP(1,2,3,4,5,6,7,8,9,10,11)

! One ID name for each variable in the GOMS. (GOM**2)
<<<<<<< HEAD
type type_gom_id
  integer(kind=jpim) :: u, v, t, q, o3, l, i, a, ghg,  aero, phys, s, r, g,  &
    & ul, vl, tl, ql, sp, orog, cori, gnordl, gnordm, sb_q, sg_f, rr_t, rr_w, rr_ic, &
    & cl_tcls, cl_hucls, cl_ucls, cl_vcls, cl_nucls, cl_nvcls, &
    & x2_prwa, x2_prsn, vf_z0f, vf_albf, vf_emisf, vf_lsm, vf_veg, vf_cvl, &
    & vf_cvh, vf_tvl, vf_tvh, vf_ci, vf_ucur, vf_vcur, vv_arg, vv_sab, vv_hv, vv_z0h, &
    & ws_char, vd_10nu, vd_10nv, vd_upd, vd_z0f, vx_oro, vx_tsc, vx_sno, est, esn, et2, eh2, &
    & ev1, ez, eh, rr_t_ocean, chem_assim
end type
=======
TYPE TYPE_GOM_ID
!LLL  INTEGER(KIND=JPIM) :: LAT, LON, U, V, T, Q, O3, L, I, A, GHG,  AERO, PHYS, S, R, G,  &
  INTEGER(KIND=JPIM) :: LAT, LON, U, V, T, Q, O3, L, I, A, GHG,  AERO, PHYS, S, R, G, PREC_ACCUM,  &
    & UL, VL, TL, QL, SP, OROG, CORI, GNORDL, GNORDM, SB_Q, SG_F, RR_T, RR_W, RR_IC, CL_TCLS, &
    & CL_HUCLS, CL_UCLS, CL_VCLS, CL_NUCLS, CL_NVCLS, &
    & X2_PRWA, X2_PRSN, VF_Z0F, VF_ALBF, VF_EMISF, VF_LSM, VF_VEG, VF_CVL, &
    & VF_CVH, VF_TVL, VF_TVH, VF_CI, VF_UCUR, VF_VCUR, VF_SDFOR, VV_ARG, VV_SAB, VV_HV, VV_Z0H, &
!LLL    & WS_CHAR, VD_10NU, VD_10NV, VD_UPD, VD_Z0F, VX_ORO, VX_TSC, VX_SNO, EST, ESN, ET2, EH2, &
    & WS_CHAR, VD_10NU, VD_10NV, VD_UPD, VD_Z0F, VD_2T, VX_ORO, VX_TSC, VX_SNO, EST, ESN, ET2, EH2, &
    & EV1, EZ, EH, RR_T_OCEAN, CHEM_ASSIM, L_SUM, I_SUM, R_SUM, S_SUM
END TYPE
>>>>>>> mf-CY46T1_bf.02

! (GOM**3) ID pointers for the GOM variables (F95 allows default initialisations
! in the type definition above, e.g. u=1, v=2 etc. which would be better)
TYPE(TYPE_GOM_ID), PARAMETER :: GID=TYPE_GOM_ID(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,&
  & 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,&
<<<<<<< HEAD
  & 43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,&
  & 66,67,68,69)
=======
  & 43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,&
  & 70,71,72,73,74,75,76,77,78)
>>>>>>> mf-CY46T1_bf.02

! GOM**4 GOM names and number of dimensions
! NOTE: due to Fortran 90 rules, each string here must be padded to 10 characters.
TYPE(TYPE_GVAR), PARAMETER :: GVAR(NGOMVAR) = (/&
  & TYPE_GVAR('lat       ',1),&! Latitude [deg]
  & TYPE_GVAR('lon       ',1),&! Longitude [deg]
  ! GMV
  & TYPE_GVAR('u         ',2),&! Horizontal wind component
  & TYPE_GVAR('v         ',2),&! Horizontal wind component
  & TYPE_GVAR('t         ',2),&! Temperature
  ! GFL
  & TYPE_GVAR('q         ',2),&! Specific humidity
  & TYPE_GVAR('o3        ',2),&! Ozone
  & TYPE_GVAR('l         ',2),&! Cloud liquid water content
  & TYPE_GVAR('i         ',2),&! Cloud ice content
  & TYPE_GVAR('a         ',2),&! Cloud fraction
  & TYPE_GVAR('ghg       ',3),&! Greenhouse gases
  & TYPE_GVAR('aero      ',3),&! Aerosols
  & TYPE_GVAR('phys      ',3),&! Diagnostic moist physics
  & TYPE_GVAR('s         ',2),&! Snow water content
  & TYPE_GVAR('r         ',2),&! Rain water content
  & TYPE_GVAR('g         ',2),&! Graupel water content
!LLL
  & TYPE_GVAR('prec_accum',1),&! Accumulated precipitation
!LLL
  ! Lowest model level  
  ! (used by surface operators to save interpolating whole profile) 
  & TYPE_GVAR('ul        ',1),&! Lowest model level U
  & TYPE_GVAR('vl        ',1),&! Lowest model level V
  & TYPE_GVAR('tl        ',1),&! Lowest model level T
  & TYPE_GVAR('ql        ',1),&! Lowest model level Q
  ! GMVS
  & TYPE_GVAR('sp        ',1),&! Surface pressure (GMVS)
  ! Constants
  & TYPE_GVAR('orog      ',1),&! Orography 
  & TYPE_GVAR('cori      ',1),&! Coriolis parameter 
  & TYPE_GVAR('gnordl    ',1),&! Zonal component of vector directed towards geographic North.
  & TYPE_GVAR('gnordm    ',1),&! Meridional component       "  
  ! Surface
  ! Group SB
  & TYPE_GVAR('sb_q      ',1),&! Liquid water content (group SB=SOILB)
  ! Group SG
  & TYPE_GVAR('sg_f      ',1),&! Content of surface snow (group SG=SNOWG)
  ! Group RR
  & TYPE_GVAR('rr_t      ',1),&! Skin temperature (Ts) (group RR=RESVR)
  & TYPE_GVAR('rr_w      ',1),&! Superficial reservoir water content (Ws) (group RR=RESVR)
  & TYPE_GVAR('rr_ic     ',1),&! Superficial reservoir ice (group RR=RESVR)
  ! Group CL
<<<<<<< HEAD
  & type_gvar('cl_tcls   ',1), & ! 2m temperature (group CL=CLS)
  & type_gvar('cl_hucls  ',1), & ! 2m humidity (group CL=CLS)
  & type_gvar('cl_ucls   ',1), & ! 10m u-wind (group CL=CLS)
  & type_gvar('cl_vcls   ',1), & ! 10m v-wind (group CL=CLS)
  & type_gvar('cl_nucls  ',1), & ! 10m neutral u-wind (group CL=CLS)
  & type_gvar('cl_nvcls  ',1), & ! 10m neutral v-wind (group CL=CLS)
=======
  & TYPE_GVAR('cl_tcls   ',1),&! 2m temperature (group CL=CLS)
  & TYPE_GVAR('cl_hucls  ',1),&! 2m humidity (group CL=CLS)
  & TYPE_GVAR('cl_ucls   ',1),&! 10m u-wind (group CL=CLS)
  & TYPE_GVAR('cl_vcls   ',1),&! 10m v-wind (group CL=CLS)
  & TYPE_GVAR('cl_nucls  ',1),&! 10m neutral u-wind (group CL=CLS)
  & TYPE_GVAR('cl_nvcls  ',1),&! 10m neutral v-wind (group CL=CLS)
>>>>>>> mf-CY46T1_bf.02
  ! Group X2
  & TYPE_GVAR('x2_prwa   ',1),&! Liquid precipitation fields in CANARI (group X2=XTRP2)
  & TYPE_GVAR('x2_prsn   ',1),&! Solid precipitation fields in CANARI (group X2=XTRP2)
  ! Group VF
  & TYPE_GVAR('vf_z0f    ',1),&! Gravity times surface roughness length (group VF=VARSF)
  & TYPE_GVAR('vf_albf   ',1),&! Surface shortwave albedo (group VF=VARSF)
  & TYPE_GVAR('vf_emisf  ',1),&! Surface longwave emissivity (group VF=VARSF)
  & TYPE_GVAR('vf_lsm    ',1),&! Land-sea mask (group VF=VARSF)
  & TYPE_GVAR('vf_veg    ',1),&! Vegetation cover (group VF=VARSF)
  & TYPE_GVAR('vf_cvl    ',1),&! Low vegetation cover (group VF=VARSF)
  & TYPE_GVAR('vf_cvh    ',1),&! High vegetation cover (group VF=VARSF)
  & TYPE_GVAR('vf_tvl    ',1),&! Low vegetation type (group VF=VARSF)
  & TYPE_GVAR('vf_tvh    ',1),&! High vegetation type (group VF=VARSF)
  & TYPE_GVAR('vf_ci     ',1),&! Sea ice fraction (group VF=VARSF)
  & TYPE_GVAR('vf_ucur   ',1),&! U-component of the ocean current (group VF=VARSF)
  & TYPE_GVAR('vf_vcur   ',1),&! V-component of the ocean current (group VF=VARSF)
!LLL
  & TYPE_GVAR('vf_sdfor  ',1),&! Standard deviation of filtered orography (group VF=VARSF)
!LLL
  ! Group VV
  & TYPE_GVAR('vv_arg    ',1),&! Silt percentage within soil (group VV=VCLIV)
  & TYPE_GVAR('vv_sab    ',1),&! Percentage of sand within the soil (group VV=VCLIV)
  & TYPE_GVAR('vv_hv     ',1),&! Resistance to evapotranspiration (group VV=VCLIV)
  & TYPE_GVAR('vv_z0h    ',1),&! Gravity times roughness length for heat (group VV=VCLIV)
  ! Group WS
  & TYPE_GVAR('ws_char   ',1),&! Charnock parameter as modified by the wave model (group WS=WAVES)
!LLL
  ! Group VD
!LLL
  & TYPE_GVAR('vd_10nu   ',1),&! 10m neutral U-wind (group VD=VDIAG)
  & TYPE_GVAR('vd_10nv   ',1),&! 10m neutral V-wind (group VD=VDIAG)
  & TYPE_GVAR('vd_upd    ',1),&! Indicates if model has run - neutral wind hack
  & TYPE_GVAR('vd_z0f    ',1),&! Gravity times surface roughness length (group VD=VDIAG)
!LLL
  & TYPE_GVAR('vd_2t     ',1),&! 2m temperature (group VD=VDIAG)
!LLL
  ! Group VX
  & TYPE_GVAR('vx_oro    ',1),&! Climatological surface geopotential (group VX=VCLIX)
  & TYPE_GVAR('vx_tsc    ',1),&! Climatological surface temperature (group VX=VCLIX)
  & TYPE_GVAR('vx_sno    ',1),&! Climatological snow cover (group VX=VCLIX)
  ! Canari 2D and 3D model errors
  & TYPE_GVAR('est       ',1),&! 2D model errors statistics
  & TYPE_GVAR('esn       ',1),&! 2D model errors statistics
  & TYPE_GVAR('et2       ',1),&! 2D model errors statistics
  & TYPE_GVAR('eh2       ',1),&! 2D model errors statistics
  & TYPE_GVAR('ev1       ',1),&! 2D model errors statistics
  & TYPE_GVAR('ez        ',2),&! 3D model errors statistics
  & TYPE_GVAR('eh        ',2),&! 3D model errors statistics
  ! Special canari ocean-only skin temperature
  & TYPE_GVAR('rr_t_ocean',1) ,&
  & type_gvar('chem_assim',3) ,& ! Chemistry fields
  ! Sum of Convective and Resolved content
  & type_gvar('l_sum     ',2), & ! Conv + Res cloud liquid water content
  & type_gvar('i_sum     ',2), & ! Conv + Res cloud ice content
  & type_gvar('r_sum     ',2), & ! Conv + Res rain water content
  & type_gvar('s_sum     ',2) /) ! Conv + Res snow water content

CHARACTER(LEN=100) :: SERR ! Used to construct informative error messages

REAL(KIND=JPRB)    :: GOM_MISSING_VALUE ! Value supplied when GOM data is not available

INTEGER(KIND=JPIM), PARAMETER :: NHASH = 8 ! AJGDB belongs somewhere else really

#include "abor1.intfb.h"
#include "mkglobstab_model.intfb.h"
#include "rmglobstab.intfb.h"

CONTAINS

! -------------------------------------------------------------
! Initialise the GOMs
! -------------------------------------------------------------
SUBROUTINE GOM_INITIALISE(YDGEOMETRY,YDSLREP,YDOBSLOCS,KLEV,KFIELDS3D,G)

USE YOMSLREP , ONLY : TSLREP
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TSLREP)   ,INTENT(INOUT):: YDSLREP
TYPE(TOBSLOCS), INTENT(IN) :: YDOBSLOCS
INTEGER(KIND=JPIM), INTENT(IN) :: KLEV       ! Number of vertical levels
INTEGER(KIND=JPIM), INTENT(IN) :: KFIELDS3D(:) ! Number of sub-variables in 3D variables
TYPE(TYPE_GOM),     INTENT(INOUT) :: G

INTEGER(KIND=JPIM) :: INOBS_POOL, ISIZE, ID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_INITIALISE',0,ZHOOK_HANDLE)

ALLOCATE(G%GLOB)
CALL MKGLOBSTAB_MODEL(YDGEOMETRY,YDSLREP,YDOBSLOCS,G%GLOB)

! -- Basic dimensions
G%INLEVELS    = KLEV
G%INSUBVAR(:) = KFIELDS3D(:)
DO ID=1,NGOMVAR
  ! Does this variable need a vertical dimension?
  IF (GVAR(ID)%NDIMS == 1) THEN
    G%IVAR_NLEV(ID) = 1
  ELSE
    G%IVAR_NLEV(ID) = G%INLEVELS
  ENDIF
ENDDO

! GOM return value when data is not available 
! (intended to quickly trigger obvious bugs/NaNs if mistakenly used)
GOM_MISSING_VALUE = -HUGE(GOM_MISSING_VALUE)

! -- Initialise the pool buffer
INOBS_POOL=SIZE(YDOBSLOCS%IOTP) ! YDOBSLOCS%IOTP = Observation type (per observation)
ALLOCATE(G%POOL%INDEX(INOBS_POOL)) 
CALL GOM_CONSTRUCT_OBS(YDOBSLOCS%INPROFS, YDOBSLOCS%IOTP, G, G%POOL) ! YDOBSLOCS%INPROFS = Number of profiles (per observation)
ALLOCATE(G%POOL%STORAGE(G%POOL%ILEN_STORAGE))

! -- Initialise the invariant parts of the pre-interpolation buffer
G%PRE%ON     = .FALSE.
G%PRE%ISTART = 0
G%PRE%IEND   = 0

! For the pre-buffer creation later, establish the complete 
! set of GOM variables in use, and their sizes, across all 
! processors. 
G%PRE%ISIZE   = 0
G%PRE%ISTRIDE = 0
DO ID=1,NGOMVAR
  IF(ANY(G%POOL%INDEX(:)%LINTERP(ID))) THEN
    G%PRE%ISIZE(ID)   = G%IVAR_NLEV(ID) * G%INSUBVAR(ID)
    G%PRE%ISTRIDE(ID) = G%IVAR_NLEV(ID) 
  ENDIF
ENDDO 

CALL MPL_ALLREDUCE(G%PRE%ISIZE,  'MAX',CDSTRING='GOM_MOD:GOM_INITIALISE:')
CALL MPL_ALLREDUCE(G%PRE%ISTRIDE,'MAX',CDSTRING='GOM_MOD:GOM_INITIALISE:')

G%PRE%ILEN_STORAGE = 0
DO ID=1,NGOMVAR
  IF(G%PRE%ISIZE(ID) > 0) THEN
    G%PRE%ON(ID)       = .TRUE.
    G%PRE%ISTART(ID)   = G%PRE%ILEN_STORAGE + 1
    G%PRE%IEND(ID)     = G%PRE%ILEN_STORAGE + G%PRE%ISIZE(ID) 
    G%PRE%ILEN_STORAGE = G%PRE%IEND(ID) 
  ENDIF    
ENDDO

! Space for the GRIB codes associated with chemistry sub-variables
ALLOCATE(G%ISUBVAR_CODE(MAXVAL(G%INSUBVAR),NGOMVAR))
G%ISUBVAR_CODE = -1

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_INITIALISE',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_INITIALISE

! -------------------------------------------------------------
! Deallocate GOMS
! Not called in the IFS but will be useful to OOPS
! -------------------------------------------------------------
SUBROUTINE GOM_DESTROY(G)
TYPE(TYPE_GOM), INTENT(INOUT) :: G

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_DESTROY',0,ZHOOK_HANDLE)

IF (ASSOCIATED(G%POOL%STORAGE)) DEALLOCATE(G%POOL%STORAGE)
IF (ASSOCIATED(G%POOL%INDEX))   DEALLOCATE(G%POOL%INDEX)

IF (    ASSOCIATED(G%POST%STORAGE) .OR. ASSOCIATED(G%POST%INDEX) &
 & .OR. ASSOCIATED(G%PRE%STORAGE)  .OR. ASSOCIATED(G%PRE%RPAROB1) ) THEN
  CALL ABOR1('GOM_MOD: Should already have called gom_finish_pre/post_interp')
  ! Why? because the pre and post interpolation storage is meant to be temporary
  ! so whenever there is a "gom_make_pre/post.." there should be a matching "gom_finish_.."
ENDIF

IF(ASSOCIATED(G%ISUBVAR_CODE)) DEALLOCATE(G%ISUBVAR_CODE)

IF(ASSOCIATED(G%GLOB)) THEN
  CALL RMGLOBSTAB(G%GLOB)
  DEALLOCATE(G%GLOB)
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_DESTROY',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_DESTROY

! -------------------------------------------------------------
! Construct storage area and its index
! -------------------------------------------------------------
SUBROUTINE GOM_CONSTRUCT_OBS(KPROF, KOBTYP, G, S)

INTEGER(KIND=JPIM), INTENT(IN) :: KPROF(:)  ! Number of profiles, per observation
INTEGER(KIND=JPIM), INTENT(IN) :: KOBTYP(:) ! Observation type, per observation
TYPE(TYPE_GOM), INTENT(INOUT)  :: G
TYPE(TYPE_GOM_STORE), INTENT(INOUT) :: S ! Storage area (may be post-interp or pool)

INTEGER(KIND=JPIM) :: INOBS, JOBS, ID, IKID , ISIZE, ISIZE_OBS(SIZE(KOBTYP))
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_CONSTRUCT_OBS',0,ZHOOK_HANDLE)

! Number of observations
INOBS=SIZE(KOBTYP)

! Compute the basic sizes of each GOM variable on a per-observation basis
ISIZE_OBS(:) = 0
!$OMP PARALLEL DO PRIVATE(JOBS, IKID)
DO JOBS=1,INOBS

  ! Third dimension: used by the "2D" GOMs, but usually size 1. 
  S%INDEX(JOBS)%INPROFILES=KPROF(JOBS)

  DO IKID=1,NGOMVAR
    IF(G%LINTERP(KOBTYP(JOBS),IKID)) THEN

      ISIZE_OBS(JOBS) = ISIZE_OBS(JOBS) + &
        & G%IVAR_NLEV(IKID) * G%INSUBVAR(IKID) * S%INDEX(JOBS)%INPROFILES

    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! Allocate a position in the storage area for each observation 
! (cannot be done in parallel)
ISIZE=0
DO JOBS=1,INOBS
  S%INDEX(JOBS)%ISTART_OBS = ISIZE+1
  S%INDEX(JOBS)%IEND_OBS   = ISIZE
  ISIZE = ISIZE + ISIZE_OBS(JOBS)
ENDDO
S%ILEN_STORAGE = ISIZE

CALL GSTATS(1136,0)
!$OMP PARALLEL DO PRIVATE(JOBS,ID,ISIZE)
DO JOBS=1,INOBS

  ! Finish setting up the GOM indexes
  DO ID=1,NGOMVAR

    ! Observation type
    S%INDEX(JOBS)%IOBTYP = KOBTYP(JOBS)

    IF( G%LINTERP(KOBTYP(JOBS),ID) ) THEN

      ! How this field will be used
      S%INDEX(JOBS)%LINTERP(ID)     = .TRUE.
      S%INDEX(JOBS)%INTERP_TYPE(ID) = G%INTERP_TYPE(KOBTYP(JOBS),ID)

      ! Area of storage to be used for this GOM record
      ISIZE = G%IVAR_NLEV(ID) * G%INSUBVAR(ID) * S%INDEX(JOBS)%INPROFILES
      S%INDEX(JOBS)%ISTART(ID) = S%INDEX(JOBS)%IEND_OBS+1
      S%INDEX(JOBS)%IEND(ID) = S%INDEX(JOBS)%IEND_OBS+ISIZE
      S%INDEX(JOBS)%IEND_OBS = S%INDEX(JOBS)%IEND_OBS+ISIZE

    ELSE

      ! This GOM variable not used
      S%INDEX(JOBS)%LINTERP(ID) = .FALSE.
      S%INDEX(JOBS)%INTERP_TYPE(ID) = -1
      S%INDEX(JOBS)%ISTART(ID) = 0
      S%INDEX(JOBS)%IEND(ID) = 0

    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1136,1)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_CONSTRUCT_OBS',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_CONSTRUCT_OBS

! -------------------------------------------------
! Finalizes the structure of the pre-interpolation
! buffer and does allocation
! -------------------------------------------------
SUBROUTINE GOM_MAKE_PRE_INTERP(KNPOINTS, G)

INTEGER(KIND=JPIM), INTENT(IN) :: KNPOINTS
TYPE(TYPE_GOM), INTENT(INOUT) :: G

INTEGER(KIND=JPIM) :: ID
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MAKE_PRE_INTERP',0,ZHOOK_HANDLE)

IF (ASSOCIATED(G%PRE%STORAGE).OR.ASSOCIATED(G%PRE%RPAROB1)) &
  & CALL ABOR1( 'GOM_MOD: not allowed' )

ALLOCATE(G%PRE%STORAGE(KNPOINTS,G%PRE%ILEN_STORAGE))
G%PRE%STORAGE(:,:) = 0.0_JPRB ! strictly only needed for adjoint
ALLOCATE(G%PRE%RPAROB1(G%PRE%ILEN_STORAGE))
G%PRE%FILLED=.FALSE.

! Compute parities for extension over pole.
! Initial setting to 1:
G%PRE%RPAROB1=1.0_JPRB

! U and V interpolation special cases (GOM**8)

! Change into -1 for U and V (GMV):
IF (G%PRE%ON(GID%U)) G%PRE%RPAROB1(G%PRE%ISTART(GID%U):G%PRE%IEND(GID%U))=-1.0_JPRB
IF (G%PRE%ON(GID%V)) G%PRE%RPAROB1(G%PRE%ISTART(GID%V):G%PRE%IEND(GID%V))=-1.0_JPRB

! Change into -1 for UL and VL (U/V option containing only the lowest model level):
IF (G%PRE%ON(GID%UL)) G%PRE%RPAROB1(G%PRE%ISTART(GID%UL):G%PRE%IEND(GID%UL))=-1.0_JPRB
IF (G%PRE%ON(GID%VL)) G%PRE%RPAROB1(G%PRE%ISTART(GID%VL):G%PRE%IEND(GID%VL))=-1.0_JPRB

! Change into -1 for UCUR and VCUR (VF=VARSF surface variables):
IF (G%PRE%ON(GID%VF_UCUR)) G%PRE%RPAROB1(G%PRE%ISTART(GID%VF_UCUR):G%PRE%IEND(GID%VF_UCUR))=-1.0_JPRB
IF (G%PRE%ON(GID%VF_VCUR)) G%PRE%RPAROB1(G%PRE%ISTART(GID%VF_VCUR):G%PRE%IEND(GID%VF_VCUR))=-1.0_JPRB

! Change into -1 for 10NU and 10NV (VD=VDIAG surface variables):
IF (G%PRE%ON(GID%VD_10NU)) G%PRE%RPAROB1(G%PRE%ISTART(GID%VD_10NU):G%PRE%IEND(GID%VD_10NU))=-1.0_JPRB
IF (G%PRE%ON(GID%VD_10NV)) G%PRE%RPAROB1(G%PRE%ISTART(GID%VD_10NV):G%PRE%IEND(GID%VD_10NV))=-1.0_JPRB

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MAKE_PRE_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MAKE_PRE_INTERP

! -------------------------------------------------
! Deallocates the pre-interpolation buffer
! -------------------------------------------------
SUBROUTINE GOM_FINISH_PRE_INTERP(G)

TYPE(TYPE_GOM), INTENT(INOUT) :: G

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_FINISH_PRE_INTERP',0,ZHOOK_HANDLE)

DEALLOCATE(G%PRE%STORAGE, G%PRE%RPAROB1)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_FINISH_PRE_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_FINISH_PRE_INTERP

! -------------------------------------------------
! Makes the post-interpolation buffer
! -------------------------------------------------
SUBROUTINE GOM_MAKE_POST_INTERP(KLEV,KTSLOT,G,LDAD)

INTEGER(KIND=JPIM), INTENT(IN) :: KLEV       ! Number of vertical levels
INTEGER(KIND=JPIM), INTENT(IN) :: KTSLOT     ! Timeslot 
TYPE(TYPE_GOM),TARGET,INTENT(INOUT) :: G
LOGICAL, OPTIONAL,  INTENT(IN) :: LDAD       ! If we are in the adjoint, ldad = true

INTEGER(KIND=JPIM) :: INOBS_POST, IOBS, IOFFTS, IRET
INTEGER(KIND=JPIM),ALLOCATABLE :: IPROFS(:)  ! Number of profiles per obs - always 1 here
INTEGER(KIND=JPIM),ALLOCATABLE :: IOBSTYP(:) ! Observation type
INTEGER(KIND=JPIM),ALLOCATABLE :: ISORT(:,:) ! Used in sorting ad entries

INTEGER(KIND=JPIM),POINTER :: IGLOB_NOBS(:,:), IGLOB_TYPE(:)
INTEGER(KIND=JPIM)         :: ISIZE, JOBS
LOGICAL                    :: LLAD

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MAKE_POST_INTERP',0,ZHOOK_HANDLE)

CALL GSTATS(2023,0)

IF (ASSOCIATED(G%POST%INDEX).OR.ASSOCIATED(G%POST%STORAGE)) &
  & CALL ABOR1('GOM_MOD: not allowed')

! Decide if we are in adjoint or not, and then use the appropriate glob mapping
IF (PRESENT(LDAD)) THEN
  LLAD = LDAD
ELSE
  LLAD = .FALSE.
ENDIF
IF (LLAD) THEN

  IGLOB_NOBS  => G%GLOB%NOBSRECVAD(:,:)
  IOFFTS      =  G%GLOB%NSTARECVAD(1,KTSLOT) 
  IGLOB_TYPE  => G%GLOB%NTYPRECVAD(:)

ELSE

  IGLOB_NOBS  => G%GLOB%NOBSSEND(:,:)
  IOFFTS      =  G%GLOB%NSTASEND(1,KTSLOT)
  IGLOB_TYPE  => G%GLOB%NTYPSEND(:)

ENDIF

INOBS_POST = SUM(IGLOB_NOBS(:,KTSLOT))

ALLOCATE(G%POST%INDEX(INOBS_POST)) 
ALLOCATE(IPROFS(INOBS_POST))
ALLOCATE(IOBSTYP(INOBS_POST))

! Observation details required to set up the storage area
DO IOBS=1,INOBS_POST
  IPROFS(IOBS)  = 1
  IOBSTYP(IOBS) = MOD(IGLOB_TYPE(IOFFTS+IOBS),100)
ENDDO

IF (LLAD) THEN

  ! For adjoint, we need to order the storage as specified by nglobkeyad
  ALLOCATE(ISORT(INOBS_POST,3))
  DO IOBS=1,INOBS_POST
    ISORT(IOBS,1) = IPROFS(IOBS)                   ! To be sorted
    ISORT(IOBS,2) = IOBSTYP(IOBS)                  ! To be sorted
    ISORT(IOBS,3) = G%GLOB%NGLOBKEYAD(IOFFTS+IOBS) ! Sort by: adjoint index in post buffer
  ENDDO

  ! Sort in place
  CALL KEYSORT(IRET,ISORT,INOBS_POST,MULTIKEY=(/3/))
  IF (IRET /= INOBS_POST) CALL ABOR1('GOM_MOD: adjoint sort failed')
  
  ! Use new ordering
  IPROFS(:)  = ISORT(:,1)
  IOBSTYP(:) = ISORT(:,2)
  DEALLOCATE(ISORT)

ENDIF

CALL GSTATS(2023,1)

! Construct the storage area and its index
G%POST%INDEX%ISTART_OBS = 0
CALL GOM_CONSTRUCT_OBS(IPROFS, IOBSTYP, G, G%POST)
ALLOCATE(G%POST%STORAGE(G%POST%ILEN_STORAGE))

DEALLOCATE(IPROFS,IOBSTYP)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MAKE_POST_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MAKE_POST_INTERP

! -------------------------------------------------
! Deallocates the post-interpolation buffer
! -------------------------------------------------
SUBROUTINE GOM_FINISH_POST_INTERP(G)

TYPE(TYPE_GOM), INTENT(INOUT) :: G

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_FINISH_POST_INTERP',0,ZHOOK_HANDLE)

DEALLOCATE(G%POST%INDEX, G%POST%STORAGE)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_FINISH_POST_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_FINISH_POST_INTERP

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (scalars)
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_SET_1D(G,KROF,KID,PMODEL_FIELD)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
REAL(KIND=JPRB), INTENT(IN)    :: PMODEL_FIELD
TYPE(TYPE_GOM), INTENT(INOUT)  :: G

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_1D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN

  IF (G%PRE%IEND(KID) /= G%PRE%ISTART(KID)) CALL ABOR1('GOM_MOD: not a scalar variable')  
  G%PRE%STORAGE(KROF,G%PRE%ISTART(KID)) = PMODEL_FIELD

  ! Record that the user has stored something in this variable. We do not know 
  ! whether it has been done properly for every single model point (because 
  ! some points are halo points that are filled by slcomm) but this is a good start.
!!$OMP CRITICAL (GOM_MODEL_SET_1D_LOCK)
  G%PRE%FILLED(KID) = .TRUE.
!!$OMP END CRITICAL (GOM_MODEL_SET_1D_LOCK)

ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_1D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_SET_1D

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (vectors)
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_SET_2D(G,KROF,KID,PMODEL_FIELDS)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
REAL(KIND=JPRB), INTENT(IN)    :: PMODEL_FIELDS(:)
TYPE(TYPE_GOM), INTENT(INOUT)  :: G

INTEGER(KIND=JPIM) :: ISTART, IEND
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_2D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN

!LLL  IF ((G%PRE%IEND(KID)-G%PRE%ISTART(KID)+1)/=SIZE(PMODEL_FIELDS)) &
!LLL    & CALL ABOR1('GOM: variable size mismatch') 
  IF ((G%PRE%IEND(KID)-G%PRE%ISTART(KID)+1)/=SIZE(PMODEL_FIELDS)) THEN
    WRITE(0,*) 'GOM: variable size mismatch for KID =',KID
    CALL ABOR1('GOM: variable size mismatch') 
  ENDIF
!LLL

  G%PRE%STORAGE(KROF,G%PRE%ISTART(KID):G%PRE%IEND(KID)) = PMODEL_FIELDS(:)

!!$OMP CRITICAL (GOM_MODEL_SET_2D_LOCK)
  G%PRE%FILLED(KID) = .TRUE.
!!$OMP END CRITICAL (GOM_MODEL_SET_2D_LOCK)

ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_2D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_SET_2D

! ----------------------------------------------------------
! Store a variable in the pre-interpolation buffer (vectors)
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_SET_3D(G,KROF,KID,K3D,PMODEL_FIELDS)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
INTEGER(KIND=JPIM), INTENT(IN) :: K3D  ! Field number 
REAL(KIND=JPRB), INTENT(IN)    :: PMODEL_FIELDS(:)
TYPE(TYPE_GOM), INTENT(INOUT)  :: G

INTEGER(KIND=JPIM) :: ISTART, IEND
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_3D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN

  ! Handle "3D" fields like GHG, PHYS in chunks
  ISTART = G%PRE%ISTART(KID)+G%PRE%ISTRIDE(KID)*(K3D-1)
  IEND   = G%PRE%ISTART(KID)+G%PRE%ISTRIDE(KID)*(K3D)-1
  IF(IEND <= G%PRE%IEND(KID)) THEN
    G%PRE%STORAGE(KROF,ISTART:IEND) = PMODEL_FIELDS(:)
  ELSE
    CALL ABOR1('GOM_MOD: incorrect mapping of sub-variables into 3D variable')
  ENDIF

!!$OMP CRITICAL (GOM_MODEL_SET_3D_LOCK)
  G%PRE%FILLED(KID) = .TRUE.
!!$OMP END CRITICAL (GOM_MODEL_SET_3D_LOCK)

ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_SET_3D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_SET_3D

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (scalars)
! Used by the adjoint.
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_GET_1D(G,KROF,KID,PMODEL_FIELD,PGC)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
REAL(KIND=JPRB), INTENT(INOUT) :: PMODEL_FIELD
TYPE(TYPE_GOM), INTENT(IN)     :: G    ! GOM "object"
REAL(KIND=JPRB), INTENT(IN)    :: PGC  ! Multiplication factor (if not needed, set to 1)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_1D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN
  IF (G%PRE%IEND(KID) /= G%PRE%ISTART(KID)) CALL ABOR1('GOM_MOD: not a scalar variable') 
  PMODEL_FIELD = PMODEL_FIELD + G%PRE%STORAGE(KROF,G%PRE%ISTART(KID))*PGC
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_1D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_GET_1D

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (vectors)
! Used by the adjoint.
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_GET_2D(G,KROF,KID,PMODEL_FIELDS,PGC)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
REAL(KIND=JPRB), INTENT(INOUT) :: PMODEL_FIELDS(:)
TYPE(TYPE_GOM), INTENT(IN)     :: G    ! GOM "object"
REAL(KIND=JPRB), INTENT(IN)    :: PGC  ! Multiplication factor (if not needed, set to 1)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_2D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN
  IF ((G%PRE%IEND(KID)-G%PRE%ISTART(KID)+1)/=SIZE(PMODEL_FIELDS)) &
    & CALL ABOR1('GOM_MOD: variable size mismatch') 
  PMODEL_FIELDS(:) = PMODEL_FIELDS(:) &
                 & + G%PRE%STORAGE(KROF,G%PRE%ISTART(KID):G%PRE%IEND(KID))*PGC
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_2D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_GET_2D

! ----------------------------------------------------------
! Get a variable from the pre-interpolation buffer (vectors)
! Used by the adjoint.
! ----------------------------------------------------------
SUBROUTINE GOM_MODEL_GET_3D(G,KROF,KID,K3D,PMODEL_FIELDS,PGC)

INTEGER(KIND=JPIM), INTENT(IN) :: KID  ! GOM variable ID 
INTEGER(KIND=JPIM), INTENT(IN) :: KROF ! Model grid point number
INTEGER(KIND=JPIM), INTENT(IN) :: K3D  ! Field number 
REAL(KIND=JPRB), INTENT(INOUT) :: PMODEL_FIELDS(:)
TYPE(TYPE_GOM), INTENT(IN)     :: G    ! GOM "object"
REAL(KIND=JPRB), INTENT(IN)    :: PGC  ! Multiplication factor (if not needed, set to 1)

INTEGER(KIND=JPIM) :: ISTART, IEND
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_3D',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN

  ! Handle "3D" fields like GHG, PHYS in chunks
  ISTART = G%PRE%ISTART(KID)+G%PRE%ISTRIDE(KID)*(K3D-1)
  IEND   = G%PRE%ISTART(KID)+G%PRE%ISTRIDE(KID)*(K3D)-1
  IF(IEND <= G%PRE%IEND(KID)) THEN
    PMODEL_FIELDS(:) = PMODEL_FIELDS(:) + G%PRE%STORAGE(KROF,ISTART:IEND)*PGC
  ELSE
    CALL ABOR1('GOM_MOD: incorrect mapping of sub-variables into 3D variable')
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MODEL_GET_3D',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MODEL_GET_3D

! ------------------------------------------------------
! Gets contiguous runs of GOM variables using the same
! type of interpolation, and returns pointers to
! the pre- and post-interpolation buffers to allow
! the caller (slint) to do the actual interpolation.
!
! Designed to be called inside a do while loop, with
! the caller passing in kid_start=1 to initialise. Each
! call returns either: 
!   - a new pair of buffers (with linterp=true)
!   - no more buffers are available (with linterp=false)
! -------------------------------------------------------
SUBROUTINE GOM_GET_INTERPOLATION_BUFFERS(KOBS,G,KID_START,LINTERP,&
  & KLEN,KINTERP_TYPE,PPRE,PPOST,LDAD)

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS   ! Observation number
TYPE(TYPE_GOM), INTENT(IN)       :: G

INTEGER(KIND=JPIM),INTENT(INOUT) :: KID_START ! GOM ID (updated internally: caller initialise to 1)
LOGICAL, INTENT(OUT)             :: LINTERP   ! Signals a new run is ready to interpolate

INTEGER(KIND=JPIM),INTENT(OUT)      :: KLEN         ! Number of variables/levels
INTEGER(KIND=JPIM),INTENT(OUT)      :: KINTERP_TYPE ! Interpolation type
REAL(KIND=JPRB),POINTER             :: PPRE(:,:), PPOST(:) ! pointers to GOM storage areas 

LOGICAL, OPTIONAL, INTENT(IN)       :: LDAD ! true if we are in adjoint

INTEGER(KIND=JPIM) :: ISTART_MODEL, ISTART_OBS, IEND_MODEL, IEND_OBS, ID
LOGICAL :: LLEND_OF_RUN, LLAD
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_GET_INTERPOLATION_BUFFERS',0,ZHOOK_HANDLE)

IF (PRESENT(LDAD)) THEN
  LLAD = LDAD
ELSE
  LLAD = .FALSE.
ENDIF

LINTERP=.FALSE.
LLEND_OF_RUN=.FALSE.
DO ID = KID_START,NGOMVAR

  IF (G%POST%INDEX(KOBS)%LINTERP(ID)) THEN

    IF( .NOT. LINTERP ) THEN
      ISTART_MODEL = G%PRE%ISTART(ID)  
      ISTART_OBS   = G%POST%INDEX(KOBS)%ISTART(ID) 
      KINTERP_TYPE = G%POST%INDEX(KOBS)%INTERP_TYPE(ID)
      LINTERP      = .TRUE. 
    ENDIF
   
    IF( G%POST%INDEX(KOBS)%INTERP_TYPE(ID) == KINTERP_TYPE ) THEN

      ! Interpolation types are the same - we have a run.
      IEND_MODEL   = G%PRE%IEND(ID)
      IEND_OBS     = G%POST%INDEX(KOBS)%IEND(ID)  
      KLEN         = IEND_MODEL - ISTART_MODEL + 1

      ! Check that the user has at least tried to fill this pre-interpolation
      ! buffer (this is a much neater solution than, say, initialising
      ! the buffer with unpleasant numbers and waiting for something 
      ! horrible to happen.) To test further still, use EC_FILL_NANS.
      ! Exception: setting of latitude/longitudes, where no pre-interpolation 
      ! buffer is needed.
      IF (.NOT.G%PRE%FILLED(ID) .AND. .NOT.LLAD &
       &  .AND. KINTERP_TYPE /= GINTERP%SET_LAT .AND. KINTERP_TYPE /= GINTERP%SET_LON) THEN
        WRITE(SERR,'(I10)') ID
        CALL ABOR1('GOM_MOD: interpolation on variable '//TRIM(SERR)//' but it has not been filled.')
      ENDIF

    ELSE
      ! Interpolation types differ
      LLEND_OF_RUN  = .TRUE.
    ENDIF

  ELSE
    IF(LINTERP .AND. G%PRE%ON(ID)) THEN
      ! The pre-interpolation buffer has a variable switched 
      ! on that is off in the post-interpolation buffer. Therefore 
      ! we have reached the end of the continuous data section
      LLEND_OF_RUN  = .TRUE.
    ENDIF
  ENDIF

  IF (LLEND_OF_RUN) EXIT   
ENDDO

IF(LINTERP) THEN
  PPRE  => G%PRE%STORAGE(:,ISTART_MODEL:IEND_MODEL)
  PPOST => G%POST%STORAGE(ISTART_OBS:IEND_OBS)
  KID_START=ID ! Keep the current ID number for the next call
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_GET_INTERPOLATION_BUFFERS',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_GET_INTERPOLATION_BUFFERS

! --------------------------------------------------------------
! Given a GOM variable ID, returns a pointer to that variable
! in the pre-interpolation storage area. Used by slint_canari.
! Not intended for public use.
! --------------------------------------------------------------
SUBROUTINE GOM_GET_PRE_BUFFER(G,KID,PPRE)

TYPE(TYPE_GOM),    INTENT(IN) :: G   ! 
INTEGER(KIND=JPIM),INTENT(IN) :: KID ! GOM variable ID
REAL(KIND=JPRB),POINTER       :: PPRE(:,:)  ! pointer into GOM storage area 

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_GET_PRE_BUFFER',0,ZHOOK_HANDLE)

IF (G%PRE%ON(KID)) THEN
  PPRE => G%PRE%STORAGE(:,G%PRE%ISTART(KID):G%PRE%IEND(KID))
ELSE
  PPRE => NULL()
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_GET_PRE_BUFFER',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_GET_PRE_BUFFER

! ---------------------------------------------------
! Does the message passing (formerly done by MPOBSEQ)
! ---------------------------------------------------
SUBROUTINE GOM_MESSAGE_PASSING(KTSLOT,KTAG,G)

INTEGER(KIND=JPIM), INTENT(IN) :: KTSLOT ! Timeslot to be passed
INTEGER(KIND=JPIM), INTENT(IN) :: KTAG   ! Tag ID to use in message passing
TYPE(TYPE_GOM), INTENT(INOUT)  :: G

INTEGER(KIND=JPIM) :: ISTART_BUF,IEND_BUF,ISIZE_BUF,ISIZE_POST_OBS
INTEGER(KIND=JPIM) :: ISEND,IRECV,JROC,ICOUNT,IOBS_GLOB,IOBS_POOL
INTEGER(KIND=JPIM) :: INPROF,IVAR,ISTART_POST,IEND_POST
INTEGER(KIND=JPIM) :: ISTART_GLOB,IEND_GLOB
INTEGER(KIND=JPIM) :: ISENDREQ(NPROC),IRECV_BUF_START(NPROC),IRECV_BUF_END(NPROC)
REAL(KIND=JPRB), ALLOCATABLE :: ZRECV_BUF(:)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MESSAGE_PASSING',0,ZHOOK_HANDLE)

CALL GSTATS_BARRIER(767)
CALL GSTATS(513,0)

! No send buffer is required: send straight out of the "post" storage area
DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(G%GLOB%NOBSSEND(ISEND,KTSLOT) > 0) THEN

    ! start and end points in the gom post-interpolation storage buffer
    ISTART_POST = G%GLOB%NSTASEND(ISEND,KTSLOT) - SUM(G%GLOB%NOBSSEND(:,1:KTSLOT-1)) + 1 
    IEND_POST   = ISTART_POST + G%GLOB%NOBSSEND(ISEND,KTSLOT) - 1
    ISTART_BUF  = G%POST%INDEX(ISTART_POST)%ISTART_OBS
    IEND_BUF    = G%POST%INDEX(IEND_POST)%IEND_OBS

    CALL MPL_SEND(G%POST%STORAGE(ISTART_BUF:IEND_BUF),KDEST=NPRCIDS(ISEND),KTAG=KTAG, &
      & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
      & CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING:') 

  ENDIF
ENDDO

! Set up the receive buffer: same size as the pool buffer, but observations are received
! in "glob" order and in the "multipoint" case, as separate points.
ALLOCATE(ZRECV_BUF(G%POOL%ILEN_STORAGE))

! Compute pointers into the recieve buffer
ISIZE_BUF=0
DO JROC = 1,NPROC
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(G%GLOB%NOBSRECV(IRECV,KTSLOT) > 0) THEN

    ! start and end observation number in "globstab" ordering
    ISTART_GLOB = G%GLOB%NSTARECV(IRECV,KTSLOT) + 1 
    IEND_GLOB   = ISTART_GLOB + G%GLOB%NOBSRECV(IRECV,KTSLOT) - 1

    IRECV_BUF_START(IRECV) = ISIZE_BUF + 1
    DO IOBS_GLOB = ISTART_GLOB, IEND_GLOB
      IOBS_POOL  = G%GLOB%NLOCRECV(IOBS_GLOB)

      ! size of storage of one point in the post buffer 
      ISIZE_POST_OBS  = (G%POOL%INDEX(IOBS_POOL)%IEND_OBS - &
        & G%POOL%INDEX(IOBS_POOL)%ISTART_OBS + 1) / G%POOL%INDEX(IOBS_POOL)%INPROFILES 

      ISIZE_BUF = ISIZE_BUF + ISIZE_POST_OBS
    ENDDO
    IRECV_BUF_END(IRECV) = ISIZE_BUF

  ENDIF
ENDDO

!!$OMP PARALLEL DO PRIVATE(jroc,irecv,icount,isize_buf,istart_glob,iend_glob,&
!!$OMP&  iobs_glob,iobs_pool,istart_buf,iend_buf,inprof,isize_post_obs)
DO JROC = 1,NPROC
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(G%GLOB%NOBSRECV(IRECV,KTSLOT) > 0) THEN

    CALL MPL_RECV(ZRECV_BUF(IRECV_BUF_START(IRECV):IRECV_BUF_END(IRECV)), &
    & KSOURCE=NPRCIDS(IRECV), KMP_TYPE=JP_BLOCKING_STANDARD, KTAG=KTAG, &
    & KCOMM=MPL_COMM_OML(1), KOUNT=ICOUNT, CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING:')  

    IF(ICOUNT /= IRECV_BUF_END(IRECV)-IRECV_BUF_START(IRECV)+1) THEN
      WRITE(SERR,'(3i15)') ICOUNT, IRECV_BUF_START(IRECV), IRECV_BUF_END(IRECV)
      CALL ABOR1('GOM_MOD:GOM_MESSAGE_PASSING: size of send or receive vector incorrect'//TRIM(SERR))
    ENDIF

    ! Copy received observations into the pool buffer
    ISIZE_BUF=IRECV_BUF_START(IRECV)
    ISTART_GLOB = G%GLOB%NSTARECV(IRECV,KTSLOT) + 1 
    IEND_GLOB   = ISTART_GLOB + G%GLOB%NOBSRECV(IRECV,KTSLOT) - 1
    DO IOBS_GLOB = ISTART_GLOB, IEND_GLOB

      IOBS_POOL  = G%GLOB%NLOCRECV(IOBS_GLOB) 
      ISTART_BUF = G%POOL%INDEX(IOBS_POOL)%ISTART_OBS
      IEND_BUF   = G%POOL%INDEX(IOBS_POOL)%IEND_OBS
      INPROF     = G%POOL%INDEX(IOBS_POOL)%INPROFILES
      ISIZE_POST_OBS = (IEND_BUF - ISTART_BUF + 1)/INPROF
      IF(INPROF == 1) THEN

        ! Single point observation: easy
        G%POOL%STORAGE(ISTART_BUF:IEND_BUF) = &
         & ZRECV_BUF(ISIZE_BUF:ISIZE_BUF+ISIZE_POST_OBS-1)

      ELSE

        ! Multipoint observations: insert one point into a multipoint storage section       
        CALL GOM_SINGLEPOINT_TOFROM_MULTIPOINT(G, ZRECV_BUF, &
         & ISIZE_BUF, IOBS_POOL, G%GLOB%NLOCPROF(IOBS_GLOB), LDFORWARD=.TRUE.)
        
      ENDIF

      ISIZE_BUF = ISIZE_BUF + ISIZE_POST_OBS
    ENDDO

  ENDIF
ENDDO
!!$OMP END PARALLEL DO

DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(G%GLOB%NOBSSEND(ISEND,KTSLOT) > 0) THEN

    CALL MPL_WAIT(KREQUEST=ISENDREQ(JROC),CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING: WAIT FOR SEND' )  

  ENDIF
ENDDO

DEALLOCATE(ZRECV_BUF)

CALL GSTATS(513,1)
CALL GSTATS_BARRIER2(767)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MESSAGE_PASSING',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MESSAGE_PASSING

! ----------------------------------------------------------------------
! Does the message passing for the adjoint (formerly done by MPOBSEQ_AD)
! Because the adjoint mapping is not one to one, and is different from
! the direct/tl, we must create a send and recieve buffer into which to
! copy the observations. Assuming that message passing is much slower 
! than allocates and copies, this makes sense. 
! ----------------------------------------------------------------------
SUBROUTINE GOM_MESSAGE_PASSING_AD(KTSLOT,KTAG,G)

INTEGER(KIND=JPIM), INTENT(IN) :: KTSLOT ! Timeslot to be passed
INTEGER(KIND=JPIM), INTENT(IN) :: KTAG    ! Tag ID to use in message passing
TYPE(TYPE_GOM), INTENT(INOUT)  :: G

INTEGER(KIND=JPIM) :: IOBS,IBUFSIZE,IOBS_GLOB,IOBS_POOL,IOBS_POST,IOBSIZE
INTEGER(KIND=JPIM) :: ISEND,IRECV,JROC,ICOUNT,INPROF,IVAR,IBYTES
INTEGER(KIND=JPIM) :: ISENDREQ(NPROC)
INTEGER(KIND=JPIM) :: IRECVREQ(NPROC)
LOGICAL            :: LLAD

INTEGER(KIND=JPIM) :: JSNDSIZE(NPROC), JRCVSIZE(NPROC), JSNDOFF(NPROC), JRCVOFF(NPROC)
INTEGER(KIND=JPIM) :: IOFF

REAL(KIND=JPRB),    ALLOCATABLE :: ZSEND_BUF(:), ZRECV_BUF(:)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MESSAGE_PASSING_AD',0,ZHOOK_HANDLE)

CALL GSTATS_BARRIER(768)

!-------Create send and recv buffers for all processors-------
JSNDSIZE(:) = 0
JRCVSIZE(:) = 0
CALL GSTATS(1135,0)
!$OMP PARALLEL DO PRIVATE(JROC,ISEND,IRECV,IOBS,IOBS_GLOB,IOBS_POOL,INPROF,IOBS_POST,IOBSIZE)
DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(G%GLOB%NOBSSENDAD(ISEND,KTSLOT) > 0) THEN
    DO IOBS=1,G%GLOB%NOBSSENDAD(ISEND,KTSLOT)
      IOBS_GLOB = G%GLOB%NSTASENDAD(ISEND,KTSLOT) + IOBS
      IOBS_POOL = G%GLOB%NLOCSENDAD(IOBS_GLOB) ! i.e., "MAPOMM"
      INPROF    = G%POOL%INDEX(IOBS_POOL)%INPROFILES
      ! May need to break these obs down into individual points, if they are multipoint observations
      IOBSIZE   = (G%POOL%INDEX(IOBS_POOL)%IEND_OBS - G%POOL%INDEX(IOBS_POOL)%ISTART_OBS + 1)/INPROF
      JSNDSIZE(JROC) = JSNDSIZE(JROC) + IOBSIZE
    ENDDO
  ENDIF
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(G%GLOB%NOBSRECVAD(IRECV,KTSLOT) > 0) THEN
    DO IOBS=1,G%GLOB%NOBSRECVAD(IRECV,KTSLOT)
      IOBS_GLOB = G%GLOB%NSTARECVAD(IRECV,KTSLOT) + IOBS
      IOBS_POST = G%GLOB%NGLOBKEYAD(IOBS_GLOB)
      IOBSIZE   = G%POST%INDEX(IOBS_POST)%IEND_OBS - G%POST%INDEX(IOBS_POST)%ISTART_OBS + 1
      JRCVSIZE(JROC)  = JRCVSIZE(JROC) + IOBSIZE
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1135,1)
IBUFSIZE=SUM(JSNDSIZE(:))
ALLOCATE(ZSEND_BUF(IBUFSIZE))
IBUFSIZE=SUM(JRCVSIZE(:))
ALLOCATE(ZRECV_BUF(IBUFSIZE))
JSNDOFF(1)=1
JRCVOFF(1)=1
DO JROC=2,NPROC
  JSNDOFF(JROC)=JSNDOFF(JROC-1)+JSNDSIZE(JROC-1)
  JRCVOFF(JROC)=JRCVOFF(JROC-1)+JRCVSIZE(JROC-1)
ENDDO

  !-------- Fill send buffer------------
CALL GSTATS(1135,0)
!$OMP PARALLEL DO PRIVATE(JROC,ISEND,IBUFSIZE,IOBS,IOBS_GLOB,IOBS_POOL,INPROF,IOBSIZE)
DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(G%GLOB%NOBSSENDAD(ISEND,KTSLOT) > 0) THEN
    IBUFSIZE=0
    DO IOBS=1,G%GLOB%NOBSSENDAD(ISEND,KTSLOT)
      IOBS_GLOB = G%GLOB%NSTASENDAD(ISEND,KTSLOT) + IOBS
      IOBS_POOL = G%GLOB%NLOCSENDAD(IOBS_GLOB)
      INPROF    = G%POOL%INDEX(IOBS_POOL)%INPROFILES
      IOBSIZE   = (G%POOL%INDEX(IOBS_POOL)%IEND_OBS - G%POOL%INDEX(IOBS_POOL)%ISTART_OBS + 1)/INPROF
      IF(INPROF==1) THEN

        ! Single point observation: the straightforward case
        ZSEND_BUF(JSNDOFF(JROC)+IBUFSIZE:JSNDOFF(JROC)+IBUFSIZE+IOBSIZE-1) = &
           & G%POOL%STORAGE(G%POOL%INDEX(IOBS_POOL)%ISTART_OBS:G%POOL%INDEX(IOBS_POOL)%IEND_OBS)

      ELSE

        ! Extract one point from a multi-point observation  
        CALL GOM_SINGLEPOINT_TOFROM_MULTIPOINT(G, ZSEND_BUF, JSNDOFF(JROC)+IBUFSIZE, &
         & IOBS_POOL, G%GLOB%NLOCPROFAD(IOBS_GLOB), LDFORWARD=.FALSE.)
    
      ENDIF
      IBUFSIZE  = IBUFSIZE + IOBSIZE
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1135,1)

!---------Send/Recv-----
CALL GSTATS(514,0)
DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IBUFSIZE=JSNDSIZE(JROC)
  IF(G%GLOB%NOBSSENDAD(ISEND,KTSLOT) > 0) THEN
    CALL MPL_SEND(ZSEND_BUF(JSNDOFF(JROC):JSNDOFF(JROC)+IBUFSIZE-1),&
      &KDEST=NPRCIDS(ISEND),KTAG=KTAG, &
      & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ(JROC), &
      & CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING_AD:')
  ENDIF
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IBUFSIZE=JRCVSIZE(JROC)
  IF(G%GLOB%NOBSRECVAD(IRECV,KTSLOT) > 0) THEN
    CALL MPL_RECV(ZRECV_BUF(JRCVOFF(JROC):JRCVOFF(JROC)+IBUFSIZE-1), KSOURCE=NPRCIDS(IRECV), &
    & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KTAG=KTAG,&
    & KREQUEST=IRECVREQ(JROC), &
    & CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING_AD:')
  ENDIF
ENDDO
!-------Wait---------
DO JROC = 1,NPROC
  ISEND = MOD(MYPROC+JROC-1,NPROC)+1
  IF(G%GLOB%NOBSSENDAD(ISEND,KTSLOT) > 0) THEN
    CALL MPL_WAIT(KREQUEST=ISENDREQ(JROC),CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING_AD:' )
  ENDIF
ENDDO
DO JROC = 1,NPROC
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IF(G%GLOB%NOBSRECVAD(IRECV,KTSLOT) > 0) THEN
    IBYTES = MPL_BYTES(ZRECV_BUF(1))
    CALL MPL_WAIT(KREQUEST=IRECVREQ(JROC),KOUNT=ICOUNT,KBYTES=IBYTES, &
                & CDSTRING='GOM_MOD:GOM_MESSAGE_PASSING_AD:' )
    IF(ICOUNT /= JRCVSIZE(JROC)) THEN
      WRITE(SERR,'(3i15)') ICOUNT, JRCVSIZE(JROC)
      CALL ABOR1('GOM_MOD:GOM_MESSAGE_PASSING_AD: size of send or receive vector incorrect'//TRIM(SERR))
    ENDIF
  ENDIF
ENDDO
CALL GSTATS(514,1)

!---Copy observations into the post buffer, in the correct order---
!---for the adjoint sums (i.e. to ensure bit reproducibility)------
CALL GSTATS(1135,0)
!$OMP PARALLEL DO PRIVATE(JROC,IRECV,IOFF,IBUFSIZE,IOBS,IOBS_GLOB,IOBS_POST,IOBSIZE)
DO JROC = 1,NPROC
  IRECV = MOD(-JROC-1+MYPROC+NPROC,NPROC)+1
  IOFF=JRCVOFF(JROC)
  IBUFSIZE = 0
  DO IOBS=1,G%GLOB%NOBSRECVAD(IRECV,KTSLOT)
    IOBS_GLOB = G%GLOB%NSTARECVAD(IRECV,KTSLOT) + IOBS
    IOBS_POST = G%GLOB%NGLOBKEYAD(IOBS_GLOB)
    IOBSIZE   = G%POST%INDEX(IOBS_POST)%IEND_OBS - G%POST%INDEX(IOBS_POST)%ISTART_OBS + 1
    G%POST%STORAGE(G%POST%INDEX(IOBS_POST)%ISTART_OBS:G%POST%INDEX(IOBS_POST)%IEND_OBS) = &
      & ZRECV_BUF(IOFF+IBUFSIZE:IOFF+IBUFSIZE+IOBSIZE-1)
    IBUFSIZE  = IBUFSIZE + IOBSIZE
  ENDDO
ENDDO
!$END PARALLEL DO
CALL GSTATS(1135,1)

DEALLOCATE(ZRECV_BUF)
DEALLOCATE(ZSEND_BUF)

CALL GSTATS_BARRIER2(768)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_MESSAGE_PASSING_AD',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_MESSAGE_PASSING_AD

! ------------------------------------------------------
! Moves data to/from the pool-side message passing buffer
! into the actual pool storage area, as required by our  
! "multipoint" approach. The dark heart of the GOMs. 
! ------------------------------------------------------
SUBROUTINE GOM_SINGLEPOINT_TOFROM_MULTIPOINT(G,PBUFFER,KBUFFER,KOBS_POOL,KPROF_POOL,LDFORWARD)

TYPE(TYPE_GOM),  INTENT(INOUT) :: G
REAL(KIND=JPRB), INTENT(INOUT) :: PBUFFER(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KBUFFER    ! Start of the buffer section to be filled
INTEGER(KIND=JPIM), INTENT(IN) :: KOBS_POOL  ! Observation number in the pool
INTEGER(KIND=JPIM), INTENT(IN) :: KPROF_POOL ! Profile number within the multipoint observation
LOGICAL,            INTENT(IN) :: LDFORWARD

INTEGER(KIND=JPIM) :: IVAR, IBUFFER, ISTART_VAR, ISTRIDE_VAR
INTEGER(KIND=JPIM) :: IEND_VAR, ISTART_PT, IEND_PT, ISIZE_PT, INPROF
INTEGER(KIND=JPIM) :: ISTART_BUF, IEND_BUF

INPROF = G%POOL%INDEX(KOBS_POOL)%INPROFILES

IBUFFER = 0 
DO IVAR = 1,NGOMVAR
  IF(G%POOL%INDEX(KOBS_POOL)%LINTERP(IVAR)) THEN

    ! Start and end points of a multipoint variable
    ISTART_VAR = G%POOL%INDEX(KOBS_POOL)%ISTART(IVAR)
    IEND_VAR   = G%POOL%INDEX(KOBS_POOL)%IEND(IVAR)

    ! Its stride: 1D(nprofiles):1; 2D(nlevs,nprofiles):nlevs; 3D(nlevs,n3d,nprofiles):nlevs*n3d 
    ISTRIDE_VAR = (IEND_VAR - ISTART_VAR + 1)/INPROF 

    ! The array section for a single point
    ISTART_PT   = ISTART_VAR+ISTRIDE_VAR*(KPROF_POOL-1)
    IEND_PT     = ISTART_VAR+(ISTRIDE_VAR*KPROF_POOL)-1
    ISIZE_PT    = IEND_PT - ISTART_PT + 1

    ! The equivalent section in the buffer
    ISTART_BUF  = KBUFFER+IBUFFER
    IEND_BUF    = KBUFFER+IBUFFER+ISIZE_PT-1

    IF(LDFORWARD) THEN
      G%POOL%STORAGE(ISTART_PT:IEND_PT) = PBUFFER(ISTART_BUF:IEND_BUF)
    ELSE
      PBUFFER(ISTART_BUF:IEND_BUF) = G%POOL%STORAGE(ISTART_PT:IEND_PT)
    ENDIF

    IBUFFER = IBUFFER + ISIZE_PT
  ENDIF
ENDDO

END SUBROUTINE GOM_SINGLEPOINT_TOFROM_MULTIPOINT

! ---------------------------------------------------
! Rotation of wind vectors onto the N-S grid, for LAM and 
! other non-cartesian grids. It needs to be done after the
! horizontal interpolation using the interpolated compass. 
! It might be better done in the horizontal interpolation 
! (slint) but for historical reasons it is most easily put 
! here (using the gom_get and gom_set approach is easiest...)
! AJGDB the "trajectory" gom is just needed for access to the 
! interpolated compass in the TL/AD case. Hopefully this doesn't
! cause oops problems - if so, we would have to pre-interpolate 
! the compass for the adjoint operator, not trivial.
! ---------------------------------------------------
SUBROUTINE GOM_ROTATE_UV(KTSLOT,G,G5)

INTEGER(KIND=JPIM), INTENT(IN) :: KTSLOT ! Timeslot to be passed
TYPE(TYPE_GOM), INTENT(INOUT)  :: G
TYPE(TYPE_GOM), OPTIONAL, INTENT(IN) :: G5 ! Trajectory GOM, if in TL mode

INTEGER(KIND=JPIM) :: JROC,IOBS_GLOB,IOBS_POOL(1)
INTEGER(KIND=JPIM) :: INPROF
INTEGER(KIND=JPIM) :: ISTART_GLOB,IEND_GLOB
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_ROTATE_UV',0,ZHOOK_HANDLE)

! Typically we'd iterate through observation sets to access the 
! GOM data at observation locations, but as those aren't defined here
! we iterate through the observations in message passing order.

!!$OMP PARALLEL DO PRIVATE(jroc,istart_glob,iend_glob,&
!!$OMP&  iobs_glob,iobs_pool,inprof)
DO JROC = 1,NPROC
  IF(G%GLOB%NOBSRECV(JROC,KTSLOT) > 0) THEN
    ISTART_GLOB = G%GLOB%NSTARECV(JROC,KTSLOT) + 1
    IEND_GLOB   = ISTART_GLOB + G%GLOB%NOBSRECV(JROC,KTSLOT) - 1
    DO IOBS_GLOB = ISTART_GLOB, IEND_GLOB

      IOBS_POOL = G%GLOB%NLOCRECV(IOBS_GLOB) 
      INPROF    = G%POOL%INDEX(IOBS_POOL(1))%INPROFILES

      ! One obs can appear multiple times in this list if it is a "multipoint/2D" observation,
      ! so deal with each observation only once, on the first of the multipoint profiles.
      IF(G%GLOB%NLOCPROF(IOBS_GLOB) == 1) THEN

        CALL SET_ROTATE_UV(1,G%INLEVELS,INPROF,IOBS_POOL,G,G5)

      ENDIF
    ENDDO
  ENDIF
ENDDO
!!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_ROTATE_UV',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_ROTATE_UV

! ---------------------------------------------------
! Rotation of wind vectors onto the N-S grid, for LAM and 
! other non-cartesian grids. Adjoint version
! ---------------------------------------------------
SUBROUTINE GOM_ROTATE_UV_AD(KTSLOT,G,G5)

INTEGER(KIND=JPIM), INTENT(IN) :: KTSLOT ! Timeslot to be passed
TYPE(TYPE_GOM), INTENT(INOUT)  :: G
TYPE(TYPE_GOM), INTENT(IN)     :: G5 ! Trajectory GOM

INTEGER(KIND=JPIM) :: JROC,IOBS_GLOB,IOBS_POOL(1),IOBS
INTEGER(KIND=JPIM) :: INPROF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_ROTATE_UV_AD',0,ZHOOK_HANDLE)

!!$OMP PARALLEL DO PRIVATE(jroc,iobs,iobs_glob,iobs_pool,inprof)
DO JROC = 1,NPROC
  IF(G%GLOB%NOBSSENDAD(JROC,KTSLOT) > 0) THEN
    DO IOBS=1,G%GLOB%NOBSSENDAD(JROC,KTSLOT)

      IOBS_GLOB = G%GLOB%NSTASENDAD(JROC,KTSLOT) + IOBS
      IOBS_POOL = G%GLOB%NLOCSENDAD(IOBS_GLOB) 
      INPROF    = G%POOL%INDEX(IOBS_POOL(1))%INPROFILES

      ! One obs can appear multiple times in this list if it is a "multipoint/2D" observation,
      ! so deal with each observation only once, on the first of the multipoint profiles.
      IF(G%GLOB%NLOCPROFAD(IOBS_GLOB) == 1) THEN

        CALL SET_ROTATE_UV(1,G%INLEVELS,INPROF,IOBS_POOL,G,G5,LD_AD=.TRUE.)

      ENDIF
    ENDDO
  ENDIF
ENDDO
!!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_ROTATE_UV_AD',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_ROTATE_UV_AD


! ------------------------------------------------------
! Sets all GOM pool variables to a specified value
! ------------------------------------------------------
SUBROUTINE GOM_SET_ALL(G,PVAL)

TYPE(TYPE_GOM),  INTENT(INOUT) :: G
REAL(KIND=JPRB), INTENT(IN)    :: PVAL

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_SET_ALL',0,ZHOOK_HANDLE)

G%POOL%STORAGE(:) = PVAL

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_SET_ALL',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_SET_ALL
! ------------------------------------------------------
! Sets all GOM pool variables to random numbers
! ------------------------------------------------------
SUBROUTINE GOM_SET_RANDOM(G)

TYPE(TYPE_GOM),  INTENT(INOUT) :: G

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_SET_RANDOM',0,ZHOOK_HANDLE)

CALL RANDOM_NUMBER(G%POOL%STORAGE(:))

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_SET_RANDOM',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_SET_RANDOM

! --------------------------------------------------------
! Copies GOM pool variables from one structure to another
! --------------------------------------------------------
SUBROUTINE GOM_COPY(GIN,GOUT)

TYPE(TYPE_GOM),  INTENT(IN)  :: GIN
TYPE(TYPE_GOM),  INTENT(INOUT) :: GOUT

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_COPY',0,ZHOOK_HANDLE)


IF (GOUT%POOL%ILEN_STORAGE == GIN%POOL%ILEN_STORAGE) THEN
  GOUT%POOL%STORAGE(:) = GIN%POOL%STORAGE(:)
ELSE
  WRITE(0,*)'g%inlevels',GIN%INLEVELS,GOUT%INLEVELS
  WRITE(0,*)'gom_copy',GOUT%POOL%ILEN_STORAGE,GIN%POOL%ILEN_STORAGE,GOUT%GLOB%MTOTSENDOBS,GIN%GLOB%MTOTSENDOBS
  CALL ABOR1('GOM_MOD:GOM_COPY: GOM structures need to be identical')
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_COPY',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_COPY

! ----------------------------------------------------------
! Computes the RMS of GOM variables for diagnostic printouts
! The RMS algorithm is I hope "good enough" but it's:
!  - thread reproducible but not PE reproducible.
!  - affected by FP instability due to very large values 
!    in the square summation. 
! ----------------------------------------------------------
SUBROUTINE GOM_PRINT_RMS(G)

TYPE(TYPE_GOM),TARGET,  INTENT(IN) :: G ! GOM structure

TYPE(TYPE_GOM_STORE), POINTER :: S ! Storage area (may be post-interp or pool)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! Elements of the RMS computation as a "pseudo-2D" (jpnotp, ngomvar) array 
! inside a 1D array to allow an MPL_ALLREDUCE operation
REAL(KIND=JPRB)    :: ZSQUARE(JPNOTP * NGOMVAR) ! Sum of squares 
INTEGER(KIND=JPIM) :: INPTS  (JPNOTP * NGOMVAR) ! Number of model points
INTEGER(KIND=JPIM) :: INOBS  (JPNOTP * NGOMVAR) ! Number of observations

! Final values across all PEs, as real 2D arrays.
REAL(KIND=JPRB)    :: ZRMS_GLOBAL (JPNOTP, NGOMVAR) ! RMS
INTEGER(KIND=JPIM) :: INOBS_GLOBAL(JPNOTP, NGOMVAR) ! Number of observations 

INTEGER(KIND=JPIM) :: IOBS, IVAR, IOBTYP, ISTART
INTEGER(KIND=JPIM) :: INOBS_OBTYP, IEND, IPOS

! Hash computation
INTEGER(KIND=JPIM) :: IPROC, IACTION, ISIZE_HASH_PE

INTEGER(KIND=JPIM) :: IMYHASH(NHASH)
INTEGER(KIND=JPIM), TARGET :: IHASH_PE(NHASH,NPROC)
INTEGER(KIND=JPIM) :: IALLHASH(NHASH), IRECVCT(NPROC)

INTEGER(C_INT8_T)  :: IBLOCK(64,JPNOTP,NGOMVAR)
INTEGER(C_INT64_T) :: ILEN_BLOCK(JPNOTP,NGOMVAR)
INTEGER(KIND=JPIM), TARGET :: IMYHASH_2D(NHASH,JPNOTP,NGOMVAR)
INTEGER(KIND=JPIM), TARGET :: IHASH_PE_2D(NHASH,JPNOTP,NGOMVAR,NPROC)
INTEGER(KIND=JPIM) :: IALLHASH_2D(NHASH,JPNOTP,NGOMVAR)

INTEGER(C_INT64_T) :: INBYTES

INTEGER(KIND=JPIM),POINTER :: IHASH_FLAT(:), IMYHASH_FLAT(:)


IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_PRINT_RMS',0,ZHOOK_HANDLE)

CALL GSTATS(1999,0)

! It would be equally easy to produce post-interpolation buffer 
! statistics in debugging scenarios by changing this pointer to 
! "s=>g%post" - and obviously you would need to add calls 
! to gom_print_rms in places where gom%post is actually in use.
S => G%POOL

! Find local sum of squares
ZSQUARE(:) = 0.0_JPRB
INOBS  (:) = 0
INPTS  (:) = 0
DO IVAR = 1, NGOMVAR 

  ! Initialise hashes
  IF(LGOM_CHECKSUM) THEN
    INBYTES = 0
    DO IOBTYP = 1,JPNOTP
      CALL SHA256_HASH(C_LOC(S%STORAGE(1)),INBYTES,IMYHASH_2D(:,IOBTYP,IVAR),IBLOCK(:,IOBTYP,IVAR),ILEN_BLOCK(IOBTYP,IVAR),1)
!Fix for gfortran 
!rek      call sha256_hash(c_loc(s%storage),inbytes,imyhash_2d(:,iobtyp,ivar),iblock(:,iobtyp,ivar),ilen_block(iobtyp,ivar),1)
    ENDDO
  ENDIF

  DO IOBS = 1, SIZE(S%INDEX)
    IF (S%INDEX(IOBS)%LINTERP(IVAR)) THEN 

      IOBTYP = S%INDEX(IOBS)%IOBTYP  
      ISTART = S%INDEX(IOBS)%ISTART(IVAR) ! Start and end point in GOM storage area
      IEND   = S%INDEX(IOBS)%IEND(IVAR)
      IPOS   = (IVAR-1) * JPNOTP + IOBTYP ! Index in pseudo-2D (obtype, gom variable) 

      ZSQUARE(IPOS) = ZSQUARE(IPOS) + SUM(S%STORAGE(ISTART:IEND)**2)
      INPTS  (IPOS) = INPTS  (IPOS) + (IEND-ISTART+1)
      INOBS  (IPOS) = INOBS  (IPOS) + 1

      ! Build hash
#if defined(__GFORTRAN__)
INBYTES = (IEND-ISTART+1)*JPRB
#else
! c_sizeof is Fortran 2008
INBYTES = C_SIZEOF(S%STORAGE(ISTART:IEND))
#endif
      IF(LGOM_CHECKSUM) CALL SHA256_HASH(C_LOC(S%STORAGE(ISTART:IEND)),INBYTES,&
        & IMYHASH_2D(:,IOBTYP,IVAR),IBLOCK(:,IOBTYP,IVAR),ILEN_BLOCK(IOBTYP,IVAR),2)

    ENDIF
  ENDDO

  ! Complete hashes
  IF(LGOM_CHECKSUM) THEN
    INBYTES = 0
    DO IOBTYP = 1,JPNOTP
      CALL SHA256_HASH(C_LOC(S%STORAGE(1)),INBYTES,IMYHASH_2D(:,IOBTYP,IVAR),IBLOCK(:,IOBTYP,IVAR),ILEN_BLOCK(IOBTYP,IVAR),3)
    ENDDO
  ENDIF

ENDDO

! Sum over all processors
CALL GSTATS(666,0)
CALL MPL_ALLREDUCE(ZSQUARE,'SUM',LDREPROD=.TRUE.,CDSTRING='GOM_MOD:GOM_PRINT_RMS')
CALL MPL_ALLREDUCE(INPTS  ,'SUM',CDSTRING='GOM_MOD:GOM_PRINT_RMS')
CALL MPL_ALLREDUCE(INOBS  ,'SUM',CDSTRING='GOM_MOD:GOM_PRINT_RMS')
CALL GSTATS(666,1)

! Compute RMS and escape from the pseudo-2D world
DO IVAR = 1, NGOMVAR
  DO IOBTYP = 1, JPNOTP
    IPOS = (IVAR-1) * JPNOTP + IOBTYP ! Index in pseudo-2D
    IF(INPTS(IPOS) > 0) THEN
      ZRMS_GLOBAL(IOBTYP,IVAR) = SQRT(ZSQUARE(IPOS)/INPTS(IPOS))
    ELSE
      ZRMS_GLOBAL(IOBTYP,IVAR) = 0.0_JPRB
    ENDIF
    INOBS_GLOBAL(IOBTYP,IVAR) = INOBS(IPOS) 
  ENDDO
ENDDO

! Compute SHA256 hash - may sound like overkill but fast, well
! documented and supported. Plus obviously very good collision
! resistance, as our purpose here is to use it as a checksum.
! Hash is by nature serial, so a separate hash is computed on
! each PE and all those are gathered and themselves hashed together.
! Hopefully not a bad thing to do.

! Collect hashes and compute "hash of hashes" (see also below)
IF(LGOM_CHECKSUM) THEN
  IMYHASH_FLAT(1:SIZE(IMYHASH_2D))=>IMYHASH_2D
  IHASH_FLAT(1:SIZE(IHASH_PE_2D))=>IHASH_PE_2D
  IRECVCT(:)=NHASH*JPNOTP*NGOMVAR
  CALL MPL_GATHERV(KSENDBUF=IMYHASH_FLAT,KRECVBUF=IHASH_FLAT, &
    & KRECVCOUNTS=IRECVCT,CDSTRING='GOM_MOD 2D hashing')
  DO IVAR = 1, NGOMVAR
    DO IOBTYP = 1, JPNOTP
      IF(NPROC > 1) THEN
        DO IPROC = 1,NPROC
          IACTION = 2
          IF (IPROC == 1) IACTION = 1
          IF (IPROC == NPROC) IACTION = 3
#if defined(__GFORTRAN__)
INBYTES = SIZE(IHASH_PE_2D,DIM=1)*JPIM
#else
INBYTES = C_SIZEOF(IHASH_PE_2D(:,IOBTYP,IVAR,IPROC))
#endif
          CALL SHA256_HASH(C_LOC(IHASH_PE_2D(:,IOBTYP,IVAR,IPROC)),&
            & INBYTES, IALLHASH_2D(:,IOBTYP,IVAR),&
            & IBLOCK(:,IOBTYP,IVAR), ILEN_BLOCK(IOBTYP,IVAR), IACTION)
        ENDDO
      ELSE
        IALLHASH_2D(:,IOBTYP,IVAR) = IHASH_PE_2D(:,IOBTYP,IVAR,1)
      ENDIF
    ENDDO
  ENDDO
ENDIF

! Compulsory hash over the full GOM storage area (not broken down by variable)
#if defined(__GFORTRAN__) || defined(__PGI)
INBYTES = SIZE(S%STORAGE)*JPRB
#else
INBYTES = C_SIZEOF(S%STORAGE)
#endif
CALL SHA256_HASH(C_LOC(S%STORAGE(1)),INBYTES,IMYHASH,IBLOCK(:,1,1),ILEN_BLOCK(1,1),0)
IRECVCT(:)=NHASH
ISIZE_HASH_PE=SIZE(IHASH_PE)
IHASH_FLAT(1:ISIZE_HASH_PE)=>IHASH_PE
CALL MPL_GATHERV(KSENDBUF=IMYHASH,KRECVBUF=IHASH_FLAT, &
   & KRECVCOUNTS=IRECVCT,CDSTRING='GOM_MOD hashing')
#if defined(__GFORTRAN__)
INBYTES = SIZE(IHASH_PE)*JPIM
#else
INBYTES = C_SIZEOF(IHASH_PE)
#endif
CALL SHA256_HASH(C_LOC(IHASH_PE(1,1)),INBYTES,IALLHASH(:),IBLOCK(:,1,1),ILEN_BLOCK(1,1),0)

! Print
WRITE(NULOUT,*) '-------------------------------------------------------'
WRITE(NULOUT,*) 'Norm of interpolation operator (GOM) variables - start'
WRITE(NULOUT,*) '(not reproducible with different numbers of processors)'
WRITE(NULOUT,*) '-------------------------------------------------------'

WRITE(NULOUT,'("Checksum over all GOM variables: ",8Z8.8)') IALLHASH

DO IOBTYP = 1,JPNOTP
  INOBS_OBTYP = MAXVAL(INOBS_GLOBAL(IOBTYP,:))
  IF (INOBS_OBTYP > 0) THEN
    WRITE(NULOUT,*) 'Observation type:',IOBTYP,'Number of obs:',INOBS_OBTYP
    IF(LGOM_CHECKSUM) THEN
      WRITE(NULOUT,*) '  GOM variable                RMS                                Checksum'
    ELSE
      WRITE(NULOUT,*) '  GOM variable                RMS'
    ENDIF
    DO IVAR = 1, NGOMVAR
      IF(INOBS_GLOBAL(IOBTYP,IVAR) > 0) THEN
        IF(LGOM_CHECKSUM) THEN
          WRITE(NULOUT,'(3x,a,e30.23,2x,8z8.8)') GVAR(IVAR)%VAR_NAME, ZRMS_GLOBAL(IOBTYP,IVAR), IALLHASH_2D(:,IOBTYP,IVAR)
        ELSE
          WRITE(NULOUT,'(3x,a,e30.23,2x,8z8.8)') GVAR(IVAR)%VAR_NAME, ZRMS_GLOBAL(IOBTYP,IVAR)
        ENDIF
      ENDIF
    ENDDO
    WRITE(NULOUT,*) '-------------------------------------------------------' 
  ENDIF
ENDDO

WRITE(NULOUT,*) 'Norm of interpolation operator (GOM) variables - end'
WRITE(NULOUT,*) '-------------------------------------------------------'

CALL GSTATS(1999,1)

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_PRINT_RMS',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_PRINT_RMS

! -------------------------------------------------
! Compute dot product
! -------------------------------------------------
SUBROUTINE GOM_DOTPROD(G1, G2, PROD)

TYPE(TYPE_GOM),TARGET,  INTENT(IN) :: G1, G2 ! GOM structure
REAL(KIND=JPRB), INTENT(OUT) :: PROD

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_DOTPROD',0,ZHOOK_HANDLE)

! Reasonable but not exhaustive test of compatibility between the two GOMs
IF (G1%POOL%ILEN_STORAGE /= G2%POOL%ILEN_STORAGE) CALL ABOR1('GOM_MOD:GOM_DOTPROD: Incompatible GOMs')

! Being able to implement this in 2 lines of code somewhat justifies all the work... (AJGDB 5/4/2016)
PROD = SUM(G1%POOL%STORAGE * G2%POOL%STORAGE)
CALL MPL_ALLREDUCE(PROD,'SUM',LDREPROD=.TRUE.,CDSTRING='GOM_MOD:GOM_DOTPROD')

IF (LHOOK) CALL DR_HOOK('GOM_MOD:GOM_DOTPROD',1,ZHOOK_HANDLE)
END SUBROUTINE GOM_DOTPROD

! -------------------------------------------------
! Maps a field pointer to the correct part of the
! storage area: level fields
! -------------------------------------------------
SUBROUTINE POINTER_ASSIGN_1D(KNDIM1,PSTORAGE_AREA,PGOM_COMPONENT)

INTEGER(KIND=JPIM), INTENT(IN) :: KNDIM1
REAL(KIND=JPRB), TARGET,  INTENT(IN)  :: PSTORAGE_AREA(KNDIM1)
REAL(KIND=JPRB), POINTER              :: PGOM_COMPONENT(:)

! Do not add DR HOOK to this routine: it causes very poor performance

PGOM_COMPONENT => PSTORAGE_AREA

END SUBROUTINE POINTER_ASSIGN_1D

! ------------------------------------------------------
! Maps the field pointer to the correct part of the
! storage area: column fields
! This is achieved by using an F77 function interface to 
! convert part of a 1D storage area to a pointer with the 
! correct 2D shape. This is hacky but the only way to do it
! in Fortran 90/95. We should be able to eliminate these "assign" 
! routines when we go to a more recent Fortran standard, 
! where this is allowed to be done directly:
!   pgom(:,:) => pstorage(:) 
! Note that this all assumes and requires a contiguous 
! memory allocation in the "storage" array.
! ------------------------------------------------------
SUBROUTINE POINTER_ASSIGN_2D(KNDIM1,KNDIM2,PSTORAGE_AREA,PGOM_COMPONENT)

INTEGER(KIND=JPIM), INTENT(IN) :: KNDIM1,KNDIM2
REAL(KIND=JPRB), TARGET,  INTENT(IN)  :: PSTORAGE_AREA(KNDIM1,KNDIM2)
REAL(KIND=JPRB), POINTER              :: PGOM_COMPONENT(:,:)

! Do not add DR HOOK to this routine: it causes very poor performance

PGOM_COMPONENT => PSTORAGE_AREA

END SUBROUTINE POINTER_ASSIGN_2D

! ----------------------------------------------------
! Maps the field pointer to the correct part of the
! storage area: 3d fields. See comments to _2d version
! ----------------------------------------------------
SUBROUTINE POINTER_ASSIGN_3D(KNDIM1,KNDIM2,KNDIM3,PSTORAGE_AREA,PGOM_COMPONENT)

INTEGER(KIND=JPIM), INTENT(IN) :: KNDIM1,KNDIM2,KNDIM3
REAL(KIND=JPRB), TARGET,  INTENT(IN)  :: PSTORAGE_AREA(KNDIM1,KNDIM2,KNDIM3)
REAL(KIND=JPRB), POINTER              :: PGOM_COMPONENT(:,:,:)

! Do not add DR HOOK to this routine: it causes very poor performance

PGOM_COMPONENT => PSTORAGE_AREA

END SUBROUTINE POINTER_ASSIGN_3D

! ----------------------------------------------------------
! Direct access to the contents of the GOM storage area
! by means of a pointer. There is one version for each
! shape of GOM variable (e.g. 1D, 2D, 3D). 

! Returns TRUE if the variable is available, FALSE otherwise

! NOTE: Direct access can be unsafe (e.g. the possibility 
! of dangling pointers) so it is not recommended for normal
! use. Use GOM_GET or GOM_SET by preference. 
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_ACCESS_1D(G, KOBS, KID, PVAR, LDPOST)

TYPE(TYPE_GOM),TARGET,  INTENT( IN)  :: G    ! GOM structure
INTEGER(KIND=JPIM),     INTENT( IN)  :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),     INTENT( IN)  :: KID  ! GOM variable ID
REAL(KIND=JPRB),POINTER              :: PVAR(:)
LOGICAL, OPTIONAL,      INTENT( IN)  :: LDPOST ! Accesses POST buffer instead of the default POOL buffer.

TYPE(TYPE_GOM_STORE), POINTER :: S    ! GOM storage area
REAL(KIND=JPRB),POINTER  :: ZNEW (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

IF (GVAR(KID)%NDIMS /= 1) THEN
  CALL ABOR1('GOM_MOD:GOM_ACCESS_1D: '//GVAR(KID)%VAR_NAME//' is not a 1D variable')
ENDIF

S => G%POOL
IF(PRESENT(LDPOST)) THEN
  IF(LDPOST) S => G%POST
ENDIF

IF (S%INDEX(KOBS)%LINTERP(KID)) THEN 
  ZNEW=>S%STORAGE(S%INDEX(KOBS)%ISTART(KID):S%INDEX(KOBS)%IEND(KID))
  CALL POINTER_ASSIGN_1D( S%INDEX(KOBS)%INPROFILES, ZNEW, PVAR)
  GOM_ACCESS_1D = .TRUE.
ELSE
  PVAR => NULL()
  GOM_ACCESS_1D = .FALSE.
ENDIF

END FUNCTION GOM_ACCESS_1D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_ACCESS_2D(G, KOBS, KID, PVAR, LDPOST)

TYPE(TYPE_GOM),TARGET,  INTENT( IN)  :: G    ! GOM structure
INTEGER(KIND=JPIM),     INTENT( IN)  :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),     INTENT( IN)  :: KID  ! GOM variable ID
REAL(KIND=JPRB),POINTER              :: PVAR(:,:)
LOGICAL, OPTIONAL,      INTENT( IN)  :: LDPOST ! Accesses POST buffer instead of the default POOL buffer.

TYPE(TYPE_GOM_STORE), POINTER :: S    ! GOM storage area
REAL(KIND=JPRB),POINTER  :: ZNEW (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

IF (GVAR(KID)%NDIMS /= 2) THEN
  CALL ABOR1('GOM_MOD:GOM_ACCESS_2D: '//GVAR(KID)%VAR_NAME//' is not a 2D variable')
ENDIF

S => G%POOL
IF(PRESENT(LDPOST)) THEN
  IF(LDPOST) S => G%POST
ENDIF

IF (S%INDEX(KOBS)%LINTERP(KID)) THEN 
  ZNEW=>S%STORAGE(S%INDEX(KOBS)%ISTART(KID):S%INDEX(KOBS)%IEND(KID))
  CALL POINTER_ASSIGN_2D( G%INLEVELS, S%INDEX(KOBS)%INPROFILES, ZNEW, PVAR)
  GOM_ACCESS_2D = .TRUE.
ELSE
  PVAR => NULL()
  GOM_ACCESS_2D = .FALSE.
ENDIF

END FUNCTION GOM_ACCESS_2D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_ACCESS_3D(G, KOBS, KID, PVAR, LDPOST)

TYPE(TYPE_GOM), TARGET,  INTENT( IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),      INTENT( IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),      INTENT( IN) :: KID  ! GOM variable ID
REAL(KIND=JPRB), POINTER             :: PVAR(:,:,:)
LOGICAL, OPTIONAL,       INTENT( IN) :: LDPOST ! Accesses POST buffer instead of the default POOL buffer.

TYPE(TYPE_GOM_STORE), POINTER :: S    ! GOM storage area
REAL(KIND=JPRB),POINTER  :: ZNEW (:)  ! A temporary pointer which is necessary just make NEC compiler work on the correct way

! Do not add DR HOOK to this routine: it causes poor performance

IF (GVAR(KID)%NDIMS /= 3) THEN
  CALL ABOR1('GOM_MOD:GOM_ACCESS_3D: '//GVAR(KID)%VAR_NAME//' is not a 3D variable')
ENDIF

S => G%POOL
IF(PRESENT(LDPOST)) THEN
  IF(LDPOST) S => G%POST
ENDIF

IF (S%INDEX(KOBS)%LINTERP(KID)) THEN 
  ZNEW=>S%STORAGE(S%INDEX(KOBS)%ISTART(KID):S%INDEX(KOBS)%IEND(KID))
  CALL POINTER_ASSIGN_3D( G%INLEVELS, G%INSUBVAR(KID), S%INDEX(KOBS)%INPROFILES, ZNEW, PVAR)
  GOM_ACCESS_3D = .TRUE.
ELSE
  PVAR => NULL()
  GOM_ACCESS_3D = .FALSE.
ENDIF

END FUNCTION GOM_ACCESS_3D
! ----------------------------------------------------------

! ----------------------------------------------------------
! Functions to get or set GOM variables. A much safer
! (but possibly slower and less flexible) means of access 
! than the pointer method offered by gom_access.
! Returns TRUE if the variable is available, FALSE otherwise
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_GET_1D(G, KOBS, KID, PVAR, PSET_MISSING, LD_NO_MULTIPOINT)

TYPE(TYPE_GOM),       INTENT( IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KID  ! GOM variable ID
REAL(KIND=JPRB),      INTENT(OUT) :: PVAR(:) ! Contents of the GOM variable 
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PSET_MISSING ! Return value if GOM is not available (default HUGE)
LOGICAL, OPTIONAL,    INTENT( IN) :: LD_NO_MULTIPOINT ! Where parts of the code are not "2D" enabled, 
                                                      ! this is a workaround

REAL(KIND=JPRB), POINTER         :: ZACCESS(:)

! Do not add DR HOOK to this routine: it causes poor performance

GOM_GET_1D = .FALSE.
IF( GOM_ACCESS_1D(G, KOBS, KID, ZACCESS) ) THEN
  IF(.NOT. PRESENT(LD_NO_MULTIPOINT)) THEN
    IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS)) ) THEN
      PVAR = ZACCESS 
      GOM_GET_1D = .TRUE.
    ELSE
      CALL ABOR1('GOM_MOD:GOM_GET_1D: Mismatched variable size')
    ENDIF
  ELSE
    ! A simple way of reducing multipoint variables
    ! in contexts where the arrays do not have the extra dimension.
    ! AJGDB ultimately, I would hope to remove this option
    PVAR(1) = ZACCESS(1) 
    GOM_GET_1D = .TRUE.
  ENDIF
ELSE
  IF(PRESENT(PSET_MISSING)) THEN
    PVAR = PSET_MISSING
  ELSE
    PVAR = GOM_MISSING_VALUE
  ENDIF
ENDIF

END FUNCTION GOM_GET_1D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_GET_2D(G, KOBS, KID, PVAR, PSET_MISSING, LD_NO_MULTIPOINT)

TYPE(TYPE_GOM),       INTENT( IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KID  ! GOM variable ID
REAL(KIND=JPRB),      INTENT(OUT) :: PVAR(:,:) ! Contents of the GOM variable 
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PSET_MISSING ! Return value if GOM is not available (default HUGE)
LOGICAL, OPTIONAL,    INTENT( IN) :: LD_NO_MULTIPOINT ! Workaround where parts of the code are not "2D"  

REAL(KIND=JPRB), POINTER         :: ZACCESS(:,:)

! Do not add DR HOOK to this routine: it causes poor performance

GOM_GET_2D = .FALSE.
IF( GOM_ACCESS_2D(G, KOBS, KID, ZACCESS) ) THEN
  IF(.NOT. PRESENT(LD_NO_MULTIPOINT)) THEN
    IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS)) ) THEN
      PVAR = ZACCESS
      GOM_GET_2D = .TRUE.
    ELSE
      CALL ABOR1('GOM_MOD:GOM_GET_2D: Mismatched variable size')
    ENDIF
  ELSE
    ! A simple way of reducing multipoint variables
    PVAR(:,1) = ZACCESS(:,1) 
    GOM_GET_2D = .TRUE.
  ENDIF
ELSE
  IF(PRESENT(PSET_MISSING)) THEN
    PVAR = PSET_MISSING
  ELSE
    PVAR = GOM_MISSING_VALUE
  ENDIF
ENDIF

END FUNCTION GOM_GET_2D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_GET_3D(G, KOBS, KID, K3D, PVAR, PSET_MISSING)

TYPE(TYPE_GOM),       INTENT( IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT( IN) :: KID  ! GOM variable ID
INTEGER(KIND=JPIM),   INTENT( IN) :: K3D  ! GOM sub-variable ID
REAL(KIND=JPRB),      INTENT(OUT) :: PVAR(:,:) ! Contents of the GOM variable 
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PSET_MISSING ! Return value if GOM is not available (default HUGE)

REAL(KIND=JPRB), POINTER :: ZACCESS(:,:,:)

! Do not add DR HOOK to this routine: it causes poor performance

GOM_GET_3D = .FALSE.
IF( GOM_ACCESS_3D(G, KOBS, KID, ZACCESS) ) THEN
  IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS(:,K3D,:))) ) THEN
    PVAR = ZACCESS(:,K3D,:) 
    GOM_GET_3D = .TRUE.
  ELSE
    CALL ABOR1('GOM_MOD:GOM_GET_3D: Mismatched variable size')
  ENDIF
ELSE
  IF(PRESENT(PSET_MISSING)) THEN
    PVAR = PSET_MISSING
  ELSE
    PVAR = GOM_MISSING_VALUE
  ENDIF
ENDIF

END FUNCTION GOM_GET_3D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_SET_1D(G, KOBS, KID, PVAR, LDSUM, LD_NO_MULTIPOINT)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
REAL(KIND=JPRB),      INTENT(IN) :: PVAR(:) ! 
LOGICAL, OPTIONAL,    INTENT(IN) :: LDSUM ! Triggers adjoint sum behaviour rather than overwrite
LOGICAL, OPTIONAL,    INTENT(IN) :: LD_NO_MULTIPOINT ! Workaround where parts of the code are not "2D"  
 
REAL(KIND=JPRB), POINTER         :: ZACCESS(:)
LOGICAL :: LLSUM

! Do not add DR HOOK to this routine: it causes poor performance

LLSUM = .FALSE.
IF(PRESENT(LDSUM)) LLSUM = LDSUM

GOM_SET_1D = .FALSE.
IF( GOM_ACCESS_1D(G, KOBS, KID, ZACCESS) ) THEN
  IF(.NOT. PRESENT(LD_NO_MULTIPOINT)) THEN
    IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS)) ) THEN
      IF(LLSUM) THEN
        ZACCESS(:) = ZACCESS(:) + PVAR(:)
      ELSE
        ZACCESS(:) = PVAR(:)  
      ENDIF
      GOM_SET_1D = .TRUE.
    ELSE
      CALL ABOR1('GOM_MOD:GOM_SET_1D: Mismatched variable size')
    ENDIF
  ELSE
    ! A simple way of reducing multipoint variables
    ! AJGDB essentially a hack to get "2D" working until the 
    ! whole obs op is compatible (in its dimensions) with 2D
    IF(LLSUM) THEN
      ZACCESS(1) = ZACCESS(1) + PVAR(1)
    ELSE
      ZACCESS(1) = PVAR(1)  
    ENDIF
    GOM_SET_1D = .TRUE.
  ENDIF
ENDIF

END FUNCTION GOM_SET_1D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_SET_2D(G, KOBS, KID, PVAR, LDSUM)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
REAL(KIND=JPRB),      INTENT(IN) :: PVAR(:,:)
LOGICAL, OPTIONAL,    INTENT(IN) :: LDSUM ! Triggers adjoint sum behaviour rather than overwrite

REAL(KIND=JPRB), POINTER         :: ZACCESS(:,:)
LOGICAL :: LLSUM

! Do not add DR HOOK to this routine: it causes poor performance

LLSUM = .FALSE.
IF(PRESENT(LDSUM)) LLSUM = LDSUM

GOM_SET_2D = .FALSE.
IF( GOM_ACCESS_2D(G, KOBS, KID, ZACCESS) ) THEN
  IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS)) ) THEN
    IF(LLSUM) THEN
      ZACCESS(:,:) = ZACCESS(:,:) + PVAR(:,:)
    ELSE
      ZACCESS(:,:) = PVAR(:,:)  
    ENDIF
    GOM_SET_2D = .TRUE.
  ELSE
    CALL ABOR1('GOM_MOD:GOM_SET_2D: Mismatched variable size')
  ENDIF
ENDIF

END FUNCTION GOM_SET_2D
! ----------------------------------------------------------
LOGICAL FUNCTION GOM_SET_3D(G, KOBS, KID, K3D, PVAR, LDSUM)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KOBS ! Observation number within the GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
INTEGER(KIND=JPIM),   INTENT(IN) :: K3D  ! GOM sub-variable ID
REAL(KIND=JPRB),      INTENT(IN) :: PVAR(:,:)  
LOGICAL, OPTIONAL,    INTENT(IN) :: LDSUM  ! Triggers adjoint sum behaviour rather than overwrite

REAL(KIND=JPRB), POINTER         :: ZACCESS(:,:,:)
LOGICAL :: LLSUM

! Do not add DR HOOK to this routine: it causes poor performance

LLSUM = .FALSE.
IF(PRESENT(LDSUM)) LLSUM = LDSUM

GOM_SET_3D = .FALSE.
IF( GOM_ACCESS_3D(G, KOBS, KID, ZACCESS) ) THEN
  IF( ALL(SHAPE(PVAR) == SHAPE(ZACCESS(:,K3D,:))) ) THEN
    IF(LLSUM) THEN
      ZACCESS(:,K3D,:) = ZACCESS(:,K3D,:) + PVAR(:,:)
    ELSE
      ZACCESS(:,K3D,:) = PVAR(:,:)  
    ENDIF
    GOM_SET_3D = .TRUE.
  ELSE
    CALL ABOR1('GOM_MOD:GOM_SET_3D: Mismatched variable size')
  ENDIF
ENDIF

END FUNCTION GOM_SET_3D
! ----------------------------------------------------------

! --------------------------------------------------------------
! Checks to see if a GOM variable is supposed to be interpolated, 
! given the variable ID and the obtype
! --------------------------------------------------------------
LOGICAL FUNCTION GOM_IS_INTERPOLATED(G, KID, KOBTYPE)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
INTEGER(KIND=JPIM),   INTENT(IN) :: KOBTYPE ! Observation type

! Do not add DR HOOK to this routine: it causes poor performance

GOM_IS_INTERPOLATED = G%LINTERP(KOBTYPE,KID)

END FUNCTION GOM_IS_INTERPOLATED

! -----------------------------------------------------------
! Sets the interpolation status of a GOM variable 
! AJGDB This is clunky but strict F95 and the NEC compiler
! prevents us allowing direct public access to linterp in
! type_gom, which would be less clunky
! -----------------------------------------------------------
SUBROUTINE GOM_SET_INTERPOLATED(G, KID, KOBTYPE, LDINTERP)

TYPE(TYPE_GOM),               INTENT(INOUT) :: G    ! GOM structure
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: KID     ! GOM variable ID
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: KOBTYPE ! Observation type
LOGICAL,                      INTENT(IN)    :: LDINTERP

! Do not add DR HOOK to this routine: it causes poor performance

IF( PRESENT(KOBTYPE) .AND. PRESENT(KID) ) THEN

  G%LINTERP(KOBTYPE,KID) = LDINTERP 

ELSEIF( PRESENT(KOBTYPE) ) THEN

  G%LINTERP(KOBTYPE,:)   = LDINTERP

ELSEIF( PRESENT(KID) ) THEN

  G%LINTERP(:,KID)       = LDINTERP

ELSE
  G%LINTERP(:,:)         = LDINTERP
ENDIF

END SUBROUTINE GOM_SET_INTERPOLATED

! -----------------------------------------------------------
! Sets the interpolation method for a GOM variable 
! -----------------------------------------------------------
SUBROUTINE GOM_SET_INTERP_TYPE(G, KID, KOBTYPE, KINTERP_TYPE)

TYPE(TYPE_GOM),               INTENT(INOUT) :: G    ! GOM structure
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: KID     ! GOM variable ID
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)    :: KOBTYPE ! Observation type
INTEGER(KIND=JPIM),           INTENT(IN)    :: KINTERP_TYPE

! Do not add DR HOOK to this routine: it causes poor performance

IF( PRESENT(KOBTYPE) .AND. PRESENT(KID) ) THEN

  G%INTERP_TYPE(KOBTYPE,KID) = KINTERP_TYPE 

ELSEIF( PRESENT(KOBTYPE) ) THEN

  G%INTERP_TYPE(KOBTYPE,:)   = KINTERP_TYPE

ELSEIF( PRESENT(KID) ) THEN

  G%INTERP_TYPE(:,KID)       = KINTERP_TYPE

ELSE
  G%INTERP_TYPE(:,:)         = KINTERP_TYPE
ENDIF

END SUBROUTINE GOM_SET_INTERP_TYPE

! --------------------------------------------------------------
! Gets access to the interpolation buffers used by slextpol etc.
! --------------------------------------------------------------
SUBROUTINE GOM_PRE_INTERP_ACCESS(G, PRE)

TYPE(TYPE_GOM),               INTENT(IN)  :: G   ! GOM structure
TYPE(TYPE_PRE_INTERP_ACCESS), INTENT(OUT) :: PRE ! Access type

PRE%STORAGE      => G%PRE%STORAGE
PRE%RPAROB1      => G%PRE%RPAROB1
PRE%ILEN_STORAGE =  G%PRE%ILEN_STORAGE

END SUBROUTINE GOM_PRE_INTERP_ACCESS

! --------------------------------------------------------------
! Checks if a variable is on in the pre-interpolation buffer.
! This is not obtype dependent.
! --------------------------------------------------------------
LOGICAL FUNCTION GOM_PRE_ON(G, KID)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID

! Do not add DR HOOK to this routine: it causes poor performance

GOM_PRE_ON = G%PRE%ON(KID)

END FUNCTION GOM_PRE_ON

! -------------------------------------------------------------
! Set codes corresponding to sub variables that can be read 
! later in the observation world. 
! -------------------------------------------------------------
SUBROUTINE GOM_SUBVAR_CODES_SET(G, KID, KSUBVAR_CODE)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
INTEGER(KIND=JPIM),   INTENT(IN) :: KSUBVAR_CODE(:)  ! GRIB codes

IF( SIZE(G%ISUBVAR_CODE(1:G%INSUBVAR(KID),KID)) == SIZE(KSUBVAR_CODE) ) THEN
  G%ISUBVAR_CODE(1:G%INSUBVAR(KID),KID) = KSUBVAR_CODE
ELSE
  CALL ABOR1('GOM_MOD:GOM_SUBVAR_CODES_SET: Unexpected number of subvar codes')
ENDIF

END SUBROUTINE GOM_SUBVAR_CODES_SET

! -------------------------------------------------------------
! Get subvar codes - used for distinguishing sub-fields (chem, ghg, aero) 
! -------------------------------------------------------------
SUBROUTINE GOM_SUBVAR_CODES_GET(G, KID, KSUBVAR_CODE)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID
INTEGER(KIND=JPIM),   INTENT(OUT) :: KSUBVAR_CODE(:)  ! GRIB codes

IF( SIZE(G%ISUBVAR_CODE(1:G%INSUBVAR(KID),KID)) == SIZE(KSUBVAR_CODE) ) THEN
  KSUBVAR_CODE = G%ISUBVAR_CODE(1:G%INSUBVAR(KID),KID) 
ELSE
  CALL ABOR1('GOM_MOD:GOM_SUBVAR_CODES_GET: Unexpected number of grib codes')
ENDIF

END SUBROUTINE GOM_SUBVAR_CODES_GET

! ------------------------------------
! Find size of the sub-variable dimension
! ------------------------------------
INTEGER(KIND=JPIM) FUNCTION GOM_SUBVAR_NUMBER(G, KID)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KID  ! GOM variable ID

GOM_SUBVAR_NUMBER = G%INSUBVAR(KID) 

END FUNCTION GOM_SUBVAR_NUMBER

! ------------------------------------
! Find number of vertical levels
! ------------------------------------
INTEGER(KIND=JPIM) FUNCTION GOM_NFLEVG(G)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure

GOM_NFLEVG = G%INLEVELS 

END FUNCTION GOM_NFLEVG

! ------------------------------------
! Find number of horizontal points ("2D" GOMS)
! ------------------------------------
INTEGER(KIND=JPIM) FUNCTION GOM_NHORIZ(G, KOBS)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KOBS ! Observation number within the GOM structure

GOM_NHORIZ = G%POOL%INDEX(KOBS)%INPROFILES

END FUNCTION GOM_NHORIZ

! --------------------------------------------------------------
! Number of observations to be sent in a particular timeslot
! --------------------------------------------------------------
INTEGER(KIND=JPIM) FUNCTION GOM_SENDOBS_NUMBER(G,KTS)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KTS  ! Timeslot number

GOM_SENDOBS_NUMBER = G%GLOB%MAPSENDOBS(KTS)

END FUNCTION GOM_SENDOBS_NUMBER

! --------------------------------------------------------------
! Number of observations to be sent in a particular timeslot.
! Adjoint version.
! --------------------------------------------------------------
INTEGER FUNCTION GOM_SENDOBS_NUMBER_AD(G,KTS)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KTS  ! Timeslot number

GOM_SENDOBS_NUMBER_AD = G%GLOB%MAPRECVOBSAD(KTS)

END FUNCTION GOM_SENDOBS_NUMBER_AD

! --------------------------------------------------------------
! Returns information describing the observations to be sent in a 
! particular timeslot
! --------------------------------------------------------------
SUBROUTINE GOM_SENDOBS_DETAILS(G,KTS,PLAT,PLON,KCDTYP,KCDRET,KOBTYP)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KTS  ! Timeslot number
REAL(KIND=JPRB),      INTENT(OUT):: PLAT(:), PLON(:) ! latitude, longitude
INTEGER(KIND=JPIM),   INTENT(OUT):: KCDTYP(:), KCDRET(:), KOBTYP(:) ! Codetype, ?, obstype

INTEGER(KIND=JPIM) :: IOFFTS, IPROMB, JOBS

IOFFTS = G%GLOB%NSTASEND(1,KTS)
IPROMB = G%GLOB%MAPSENDOBS(KTS)

IF ( SIZE(PLAT) /= IPROMB ) CALL ABOR1("GOM_SENDOBS_DETAILS: incorrect array size")

DO JOBS = 1,IPROMB
  PLAT(JOBS) = G%GLOB%RLATSEND(IOFFTS+JOBS)
  PLON(JOBS) = G%GLOB%RLONSEND(IOFFTS+JOBS)
  KCDTYP(JOBS) = G%GLOB%NCHSEND(IOFFTS+JOBS)
  KCDRET(JOBS) = G%GLOB%NRETSEND(IOFFTS+JOBS)
  KOBTYP(JOBS) = MOD(G%GLOB%NTYPSEND(IOFFTS+JOBS),100)
ENDDO

END SUBROUTINE GOM_SENDOBS_DETAILS

! --------------------------------------------------------------
! Returns a checksum across some (non-exhaustive) invariant 
! information held by the GOM. Used by supergom to verify it has 
! a genuine, uncorrupted GOM to work with - before we start 
! overwriting memory!
! --------------------------------------------------------------
FUNCTION GOM_SELF_CHECKSUM(G)

TYPE(TYPE_GOM), INTENT(IN),TARGET :: G    ! GOM structure 
INTEGER(KIND=JPIM)         :: GOM_SELF_CHECKSUM(NHASH)

INTEGER(C_INT8_T)  :: IBLOCK(64)
INTEGER(C_INT64_T) :: ILEN_BLOCK
INTEGER(C_INT64_T) :: INBYTES

IF(.NOT.ASSOCIATED(G%GLOB)) CALL ABOR1('GOM_MOD:GOM_SELF_CHECKSUM: globstab not associated')

! AJGDB : won't work properly with gfortran, which needs to get with F2008 before it can do this...
#if !defined (__GFORTRAN__) && !defined(__PGI)
INBYTES = C_SIZEOF(G%GLOB%NOBSSEND)
CALL SHA256_HASH(C_LOC(G%GLOB%NOBSSEND(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,1)
INBYTES = C_SIZEOF(G%GLOB%NSTASEND)
CALL SHA256_HASH(C_LOC(G%GLOB%NSTASEND(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%GLOB%NOBSRECV)
CALL SHA256_HASH(C_LOC(G%GLOB%NOBSRECV(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%GLOB%NSTARECV)
CALL SHA256_HASH(C_LOC(G%GLOB%NSTARECV(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%PRE%ISTART)
CALL SHA256_HASH(C_LOC(G%PRE%ISTART(1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%PRE%IEND)
CALL SHA256_HASH(C_LOC(G%PRE%IEND(1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%PRE%ISTART)
CALL SHA256_HASH(C_LOC(G%PRE%ISTART(1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%INTERP_TYPE)
CALL SHA256_HASH(C_LOC(G%INTERP_TYPE(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%LINTERP)
CALL SHA256_HASH(C_LOC(G%LINTERP(1,1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,2)
INBYTES = C_SIZEOF(G%IVAR_NLEV)
CALL SHA256_HASH(C_LOC(G%IVAR_NLEV(1)),INBYTES,GOM_SELF_CHECKSUM,IBLOCK,ILEN_BLOCK,3)
#else
! ... inspired by classic bad passwords worldwide:
GOM_SELF_CHECKSUM=(/1,2,3,4,5,6,7,8/)
#endif

END FUNCTION GOM_SELF_CHECKSUM

! --------------------------------------------------------------
! Returns information describing the observations to be sent in a 
! particular timeslot. Adjoint version.
! --------------------------------------------------------------
SUBROUTINE GOM_SENDOBS_DETAILS_AD(G,KTS,PLAT,PLON,KOBTYP)

TYPE(TYPE_GOM),       INTENT(IN) :: G    ! GOM structure
INTEGER(KIND=JPIM),   INTENT(IN) :: KTS  ! Timeslot number
REAL(KIND=JPRB),      INTENT(OUT):: PLAT(:), PLON(:) ! latitude, longitude
INTEGER(KIND=JPIM),   INTENT(OUT):: KOBTYP(:) ! obstype

INTEGER(KIND=JPIM) :: IOFFTS, IPROMB, JOBS, IOBS

IOFFTS = G%GLOB%NSTARECVAD(1,KTS)
IPROMB = G%GLOB%MAPRECVOBSAD(KTS)

IF ( SIZE(PLAT) /= IPROMB ) CALL ABOR1("GOM_SENDOBS_DETAILS_AD: incorrect array size")

DO JOBS=1,IPROMB
  IOBS = G%GLOB%NGLOBKEYAD(IOFFTS+JOBS)
  PLAT(IOBS) = G%GLOB%RLATRECVAD(IOFFTS+JOBS)
  PLON(IOBS) = G%GLOB%RLONRECVAD(IOFFTS+JOBS)
  KOBTYP(IOBS) = MOD(G%GLOB%NTYPRECVAD(IOFFTS+JOBS),100)
ENDDO

END SUBROUTINE GOM_SENDOBS_DETAILS_AD

!**** rotate_uv, formerly:

! !****  PREINTUV/TL/AD - CONVERSION OF U,V FROM MODEL GRID AXES TO GEOGRAPHICAL AXES
! !     A. MARY           2012/07/23       METEO-FRANCE
!      after section 2.2 of OBSHOR, moved here.
!        PREINTUV IS CALLED ONLY IF NSTTYP>1 OR LELAM

! Note: The call to PREINTUV is only necessary when the model winds are not 
! projected upon regular meridian and zonal directions (North,East).
! This happen on stretched grids (NSTTYP>1) or LAM grids (Stereo-Polar, Lambert
! or Rotated-Tilted-Mercator projections).

! AJGDB also, rather than checking NSTTYP and LELAM we should ideally communicate the need
! to rotate winds through the GOMs - ideally if, say, GNORDL and GNORDM were
! only GOM_IS_INTERPOLATED true when they were actually needed. I.e. the check on NSTTYP and LELAM
! were made at the model end, i.e. sugoms.F90 or cobs.F90

!**   MODIFICATIONS
!     -------------
!     V. Guidard  24-Aug-2012  Adaptation to new GOM (after obshor)
!     A. Mary     02-Oct-2012  Phasing cy39
!     A. Geer     02-Jun-2015  Combined TL and direct code as they are near-identical
!     ------------------------------------------------------------------
SUBROUTINE SET_ROTATE_UV(KDLEN,KFLEVG,KHORIZ,KPOSM,G,G5,LD_AD)

INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN) :: KHORIZ
INTEGER(KIND=JPIM),INTENT(IN) :: KPOSM(KDLEN)
TYPE(TYPE_GOM),INTENT(INOUT)  :: G
TYPE(TYPE_GOM),OPTIONAL,INTENT(IN) :: G5
LOGICAL,OPTIONAL,INTENT(IN) :: LD_AD

INTEGER(KIND=JPIM) :: JOBS, JH!CPtorm, JLEV
REAL(KIND=JPRB) :: ZEPS

REAL(KIND=JPRB) :: ZRAY(KHORIZ)!CPtorm, ZDL2(KHORIZ), ZDM2(KHORIZ)
REAL(KIND=JPRB) :: ZGNORDL(KHORIZ), ZGNORDM(KHORIZ)!CPtorm, ZUL(KHORIZ), ZVL(KHORIZ)
!CPtormREAL(KIND=JPRB) :: ZU(KFLEVG,KHORIZ), ZV(KFLEVG,KHORIZ)
LOGICAL         :: LLGOT_DL, LLGOT_DM!CPtorm, LLGOT_U, LLGOT_V
LOGICAL         :: LLTL, LLAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GOM_MOD:SET_ROTATE_UV',0,ZHOOK_HANDLE)

ZEPS=1.E-8_JPRB

LLTL=.FALSE.
LLAD=.FALSE.
IF(PRESENT(G5)) THEN
  LLTL = (.NOT. PRESENT(LD_AD)) ! true or false, ld_ad triggers adjoint mode
  LLAD = .NOT. LLTL
ENDIF

! loop over obs
DO JOBS = 1 , KDLEN

  IF(.NOT.(LLTL .OR. LLAD)) THEN
    LLGOT_DL = GOM_GET(G, KPOSM(JOBS), GID%GNORDL, ZGNORDL)
    LLGOT_DM = GOM_GET(G, KPOSM(JOBS), GID%GNORDM, ZGNORDM)
  ELSE
    LLGOT_DL = GOM_GET(G5, KPOSM(JOBS), GID%GNORDL, ZGNORDL)
    LLGOT_DM = GOM_GET(G5, KPOSM(JOBS), GID%GNORDM, ZGNORDM)
  ENDIF
  IF (LLGOT_DL .AND. LLGOT_DM) THEN

    IF(.NOT.(LLTL .OR. LLAD)) THEN
      ! ensure enough precision on the norm of compas(dl,dm)
      ! and that (dl**2+dm**2)=1
      DO JH = 1, KHORIZ
        ZRAY(JH)=SQRT(ZGNORDL(JH)**2 + ZGNORDM(JH)**2)
        IF (ZRAY(JH) < ZEPS*SQRT(2.0_JPRB)) THEN
          ZGNORDL(JH) = SIGN(ZEPS,ZGNORDL(JH))
          ZGNORDM(JH) = SIGN(ZEPS,ZGNORDM(JH))
        ENDIF
        ZRAY(JH)=MAX(ZRAY(JH),ZEPS*SQRT(2.0_JPRB))
        ZGNORDL(JH) = ZGNORDL(JH) / ZRAY(JH)
        ZGNORDM(JH) = ZGNORDM(JH) / ZRAY(JH)
      ENDDO
      LLGOT_DL = GOM_SET(G, KPOSM(JOBS), GID%GNORDL, ZGNORDL)
      LLGOT_DM = GOM_SET(G, KPOSM(JOBS), GID%GNORDM, ZGNORDM)
    ENDIF

    ! convert (rotate) ucls,vcls (1 level)
    CALL XFACTOR_ROTATE_UV(GID%CL_UCLS,GID%CL_VCLS,1)

    ! convert (rotate) nucls,nvcls (1 level)
    CALL XFACTOR_ROTATE_UV(GID%CL_NUCLS,GID%CL_NVCLS,1)

    ! convert (rotate) ul,vl (1 level)
    CALL XFACTOR_ROTATE_UV(GID%UL,GID%VL,1)

    ! convert (rotate) u,v (kflevg levels>1)
    CALL XFACTOR_ROTATE_UV(GID%U,GID%V,KFLEVG)

!CP xfactor_rotate_uv to be tested (in 45T1/46?) before to remove comments (former code parts)
!    LLGOT_U = GOM_GET(G, KPOSM(JOBS), GID%CL_UCLS, ZUL)
!    LLGOT_V = GOM_GET(G, KPOSM(JOBS), GID%CL_VCLS, ZVL)
!    IF (LLGOT_U .AND. LLGOT_V) THEN
!      IF(.NOT.LLAD) THEN
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) - ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ELSE
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) + ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = - ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ENDIF
!      ZUL(:) = ZDL2(:)
!      ZVL(:) = ZDM2(:)
!      LLGOT_U = GOM_SET(G, KPOSM(JOBS), GID%CL_UCLS, ZUL)
!      LLGOT_V = GOM_SET(G, KPOSM(JOBS), GID%CL_VCLS, ZVL)
!    ENDIF

    ! convert (rotate) nucls,nvcls (1 level)
!    LLGOT_U = GOM_GET(G, KPOSM(JOBS), GID%CL_NUCLS, ZUL)
!    LLGOT_V = GOM_GET(G, KPOSM(JOBS), GID%CL_NVCLS, ZVL)
!    IF (LLGOT_U .AND. LLGOT_V) THEN
!      IF(.NOT.LLAD) THEN
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) - ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ELSE
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) + ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = - ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ENDIF
!      ZUL(:) = ZDL2(:)
!      ZVL(:) = ZDM2(:)
!      LLGOT_U = GOM_SET(G, KPOSM(JOBS), GID%CL_NUCLS, ZUL)
!      LLGOT_V = GOM_SET(G, KPOSM(JOBS), GID%CL_NVCLS, ZVL)
!    ENDIF

    ! convert (rotate) ul,vl (1 level)
!    LLGOT_U = GOM_GET(G, KPOSM(JOBS), GID%UL, ZUL)
!    LLGOT_V = GOM_GET(G, KPOSM(JOBS), GID%VL, ZVL)
!    IF (LLGOT_U .AND. LLGOT_V) THEN
!      IF(.NOT.LLAD) THEN
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) - ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ELSE
!        ZDL2(:) = ZUL(:) * ZGNORDM(:) + ZVL(:) * ZGNORDL(:)
!        ZDM2(:) = - ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
!      ENDIF
!      ZUL(:) = ZDL2(:)
!      ZVL(:) = ZDM2(:)
!      LLGOT_U = GOM_SET(G, KPOSM(JOBS), GID%UL, ZUL)
!      LLGOT_V = GOM_SET(G, KPOSM(JOBS), GID%VL, ZVL)
!    ENDIF

    ! convert (rotate) u,v (kflevg levels)
!    LLGOT_U = GOM_GET(G, KPOSM(JOBS), GID%U, ZU)
!    LLGOT_V = GOM_GET(G, KPOSM(JOBS), GID%V, ZV)
!    IF (LLGOT_U .AND. LLGOT_V) THEN
!      DO JLEV = 1 , KFLEVG
!        IF(.NOT.LLAD) THEN
!          ZDL2(:) = ZU(JLEV,:) * ZGNORDM(:) - ZV(JLEV,:) * ZGNORDL(:)
!          ZDM2(:) = ZU(JLEV,:) * ZGNORDL(:) + ZV(JLEV,:) * ZGNORDM(:)
!        ELSE
!          ZDL2(:) = ZU(JLEV,:) * ZGNORDM(:) + ZV(JLEV,:) * ZGNORDL(:)
!          ZDM2(:) = - ZU(JLEV,:) * ZGNORDL(:) + ZV(JLEV,:) * ZGNORDM(:)
!        ENDIF
!        ZU(JLEV,:)=ZDL2(:)
!        ZV(JLEV,:)=ZDM2(:)
!      ENDDO
!      LLGOT_U = GOM_SET(G, KPOSM(JOBS), GID%U, ZU)
!      LLGOT_V = GOM_SET(G, KPOSM(JOBS), GID%V, ZV)
!    ENDIF
  ELSE
    CALL ABOR1('GOM_MOD:SET_ROTATE_UV: gom compas(gnordl,gnordm) is not accessible !')
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('GOM_MOD:SET_ROTATE_UV',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE XFACTOR_ROTATE_UV(KGIDU,KGIDV,KLEV)

INTEGER(KIND=JPIM),INTENT(IN) :: KGIDU,KGIDV
INTEGER(KIND=JPIM),INTENT(IN) :: KLEV !may be 1 (in the case of an 1D vector field (surface))

INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) ,DIMENSION(KHORIZ) :: ZDL2, ZDM2, ZUL, ZVL
REAL(KIND=JPRB) ,DIMENSION(KLEV,KHORIZ) :: ZU, ZV
LOGICAL         :: LLGOT_U, LLGOT_V

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GOM_MOD:XFACTOR_ROTATE_UV',0,ZHOOK_HANDLE)

IF (KLEV==1) THEN
  LLGOT_U = GOM_GET(G, KPOSM(JOBS), KGIDU, ZUL)
  LLGOT_V = GOM_GET(G, KPOSM(JOBS), KGIDV, ZVL)
  ZU=RESHAPE(ZUL,(/1,KHORIZ/))
  ZV=RESHAPE(ZVL,(/1,KHORIZ/))
ELSE  !klev>1
  LLGOT_U = GOM_GET(G, KPOSM(JOBS), KGIDU, ZU)
  LLGOT_V = GOM_GET(G, KPOSM(JOBS), KGIDV, ZV)
ENDIF

IF (LLGOT_U .AND. LLGOT_V) THEN
  DO JLEV = 1 , KLEV
    IF(.NOT.LLAD) THEN
      ZDL2(:) = ZU(JLEV,:) * ZGNORDM(:) - ZV(JLEV,:) * ZGNORDL(:)
      ZDM2(:) = ZU(JLEV,:) * ZGNORDL(:) + ZV(JLEV,:) * ZGNORDM(:)
    ELSE
      ZDL2(:) = ZU(JLEV,:) * ZGNORDM(:) + ZV(JLEV,:) * ZGNORDL(:)
      ZDM2(:) = - ZU(JLEV,:) * ZGNORDL(:) + ZV(JLEV,:) * ZGNORDM(:)
    ENDIF
    ZU(JLEV,:)=ZDL2(:)
    ZV(JLEV,:)=ZDM2(:)
  ENDDO
ENDIF

IF(KLEV==1) THEN
  ZUL=RESHAPE(ZU,(/KHORIZ/))
  ZVL=RESHAPE(ZV,(/KHORIZ/))
  LLGOT_U = GOM_SET(G, KPOSM(JOBS), KGIDU, ZUL)
  LLGOT_V = GOM_SET(G, KPOSM(JOBS), KGIDV, ZVL)
ELSE !klev>1
  LLGOT_U = GOM_SET(G, KPOSM(JOBS), KGIDU, ZU)
  LLGOT_V = GOM_SET(G, KPOSM(JOBS), KGIDV, ZV)
ENDIF

IF (LHOOK) CALL DR_HOOK('GOM_MOD:XFACTOR_ROTATE_UV',1,ZHOOK_HANDLE)

END SUBROUTINE XFACTOR_ROTATE_UV 

END SUBROUTINE SET_ROTATE_UV

END MODULE GOM_MOD
