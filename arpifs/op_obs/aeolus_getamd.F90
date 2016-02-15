SUBROUTINE AEOLUS_GETAMD(KFLEVG,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                       & YDGP5, &
                       & PRHF5,   PUV10M5,&
                       & KLEN,    KDLEN&
&                       )
!  #[ 

!     Purpose.
!     --------
!       Contains IFS-Aeolus interface routines

!     Author.
!     -------
!        David Tan *ECMWF*

!     Modifications.
!     --------------
!     2007-Mar-23   David Tan         Original
!     2007-Jun-01   David Tan         Coding norm compliance
!     2007-Jul-04   David Tan         Prototype aeolus_getamd
!     2007-Jul-19   David Tan         Aeolus_getamd: tidy variable names
!                                     without skipping L2B obs
!     2007-Sep-25   David Tan         Make zhook_handle local to each routine
!     2007-Nov-04   T.Wilhelmsson
!                   O.Spaniel       removing of severe breaks of coding norms
!     2007-Nov-27   David Tan         Use trigger l1b_bin01
!     2008-Jan-25   David Tan         Use aeolus_auxmet.offset@aeolus_hdr
!     2008-Jan-31   David Tan         Use aeolus_hdr.offset@sat
!     2008-Feb-14   David Tan         Suspend use of aeolus offsets.
!     2008-Mar-01   David Tan         Use JMASTER in aeolus offsets.
!     2008-Sep-22   David Tan         Use ROBSU%DATA(JMASTER,*) in debug print of auxmet offset.
!     2008-Oct-01   David Tan         Recognize predicted orbit locations via aeolus_hdrflag.
!     2011-Mar-16   M Rennie          Change sonde_type@hdr to retrtype@hdr
!     2011-Jul-15   M Rennie          Put geometric heights into AUX_MET data.
!     2012-Jan-10   M Rennie          Tidy up for use with new ODB input
!     2015-Aug-25   P Lean            Extracted from module aeolus_getamd_mod.F90
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     2015-Dec-31   A Geer            Use gom_plus; remove spurious 0: vertical dimensioning
!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI, RDEGREES
USE ODB_INTERFACE, ONLY: AVIEW
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!     -------------------------------------------------------------------------
! Type and variable definitions
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFLEVG
TYPE(AVIEW), INTENT(INOUT)    :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN 

TYPE(TYPE_GOM_PLUS) ,INTENT(IN) :: YDGP5

REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,KFLEVG) :: PRHF5

INTEGER(KIND=JPIM), PARAMETER :: IDBDY2=2
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,IDBDY2) :: PUV10M5

INTEGER(KIND=JPIM),INTENT(IN) :: KLEN

! Local variables
REAL(KIND=JPRB), EXTERNAL :: FCSGLAT      ! fucntion to calculate g varying with latitude
REAL(KIND=JPRB), EXTERNAL :: FCSERADI     ! function to calculate effective radius
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: Z_LAT        ! latitude in degrees
REAL(KIND=JPRB) :: Z_GRAV       ! gravitational acceleration [m/s^2]
REAL(KIND=JPRB) :: Z_RADIUS     ! Effective Earth radius [m]
REAL(KIND=JPRB) :: Z_ZTOP       ! Geometric height at top of level-layer [m] 
REAL(KIND=JPRB) :: Z_ZNOM       ! Geometric height at nominal point of layer [m]

! Other local variables
INTEGER(KIND=JPIM), PARAMETER :: IRETRTYPE_BIN01_L1B=1
INTEGER(KIND=JPIM) :: I_AEOLUS_HDR ! indices for ODB arrays
INTEGER(KIND=JPIM) :: I_SAT        ! indices for ODB arrays

! Loop counters
INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: I_NUM_AUXMET
INTEGER(KIND=JPIM) :: JAUXMET

INTEGER(KIND=JPIM) :: JOBS
INTEGER(KIND=JPIM) :: JMASTER


!  #[
    
! 1.0 Preliminaries

IF (LHOOK) CALL DR_HOOK('AEOLUS_GETAMD',0,ZHOOK_HANDLE)

!  #]

!  #[
    
! 2.0 Write Aux Met Data to ODB tables

WRITE (NULOUT,*) ' aeolus_getamd: not yet implemented'
WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5(:,1)) = ',   SIZE(YDGP5%TF(:,1,IH))
WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5(1,:)) = ',   SIZE(YDGP5%TF(1,:,IH))
WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5     ) = ',   SIZE(YDGP5%TF(:,:,IH))
WRITE (NULOUT,*) ' aeolus_getamd: size(SATHDR%DATA(:,1)) = ', SIZE(SATHDR%DATA(:,1))
WRITE (NULOUT,*) ' aeolus_getamd: size(SATHDR%DATA(1,:)) = ', SIZE(SATHDR%DATA(1,:))
WRITE (NULOUT,*) ' aeolus_getamd: size(SATHDR%DATA     ) = ', SIZE(SATHDR%DATA)
CALL FLUSH(NULOUT)

I_NUM_AUXMET=KFLEVG+1
JMASTER = 0
OBS_LOOP: DO JOBS = 1, KLEN

  ! 2.1 Cycle non-master/non-predicted observations, otherwise set array indices

  IF( ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR) /= IRETRTYPE_BIN01_L1B ) THEN
    WRITE (NULOUT,*) &
    & ' Aeolus_getamd: non-master obs in layer_loop for jobs/retrtype =           :', &
    & JOBS, ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR)
    CALL FLUSH(NULOUT)
    CYCLE OBS_LOOP
  ENDIF

  JMASTER = JMASTER + 1


  ! 2.2 Write Aux Met Data to ODB tables for model levels
  LEVEL_LOOP: DO ILEV = 1, KFLEVG

    IF( ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR) == IRETRTYPE_BIN01_L1B )THEN
      WRITE (NULOUT,*) &
      & ' Aeolus_getamd: filling   layer data for jobs, ilev =     :', &
      & JOBS, ILEV
      CALL FLUSH(NULOUT)
    ENDIF

    JAUXMET = ( JMASTER - 1 ) * I_NUM_AUXMET ! Offset
    JAUXMET =   JAUXMET + ILEV

    !----------------------------------------------------------------
    ! Conversion of the model geopotential values to geometric height
    ! values, which are required for the AUX_MET vertical co-ordinate
    !----------------------------------------------------------------    
    
    !get latitude of profile in degrees
    Z_LAT = ROBHDR%DATA(JOBS,ROBHDR%LAT_AT_HDR)*RDEGREES

    !First calculate gravitational acceleration, has to be done per ob
    Z_GRAV   = FCSGLAT(Z_LAT)  
    !Next calculate effective earth radius value
    Z_RADIUS = FCSERADI(Z_LAT)

    !Convert from geopotential (m^2/s^2) to geometric height (m)
    Z_ZTOP = YDGP5%GEOPH(JOBS,ILEV-1,IH)/(Z_GRAV - YDGP5%GEOPH(JOBS,ILEV-1,IH)/Z_RADIUS)
    Z_ZNOM = YDGP5%GEOPF(JOBS,ILEV,IH)/(Z_GRAV - YDGP5%GEOPF(JOBS,ILEV,IH)/Z_RADIUS)

    SATHDR%DATA(JAUXMET, SATHDR%LEV_AT_AEOLUS_AUXMET )     = ILEV

    SATHDR%DATA(JAUXMET, SATHDR%PTOP_AT_AEOLUS_AUXMET)     = YDGP5%PRESH(JOBS,ILEV-1,IH)
    SATHDR%DATA(JAUXMET, SATHDR%PNOM_AT_AEOLUS_AUXMET)     = YDGP5%PRESF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%ZTOP_AT_AEOLUS_AUXMET)     = Z_ZTOP !PGEOPH5(JOBS,ILEV-1)
    SATHDR%DATA(JAUXMET, SATHDR%ZNOM_AT_AEOLUS_AUXMET)     = Z_ZNOM !PGEOPF5(JOBS,ILEV)
    SATHDR%DATA(JAUXMET, SATHDR%U_AT_AEOLUS_AUXMET)        = YDGP5%UF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%V_AT_AEOLUS_AUXMET)        = YDGP5%VF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%T_AT_AEOLUS_AUXMET)        = YDGP5%TF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%RH_AT_AEOLUS_AUXMET)       = PRHF5( JOBS, ILEV )
    SATHDR%DATA(JAUXMET, SATHDR%Q_AT_AEOLUS_AUXMET)        = YDGP5%QF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%CC_AT_AEOLUS_AUXMET)       = YDGP5%CCF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%CLWC_AT_AEOLUS_AUXMET)     = YDGP5%CLWF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%CIWC_AT_AEOLUS_AUXMET)     = YDGP5%CIWF(JOBS,ILEV,IH)
    SATHDR%DATA(JAUXMET, SATHDR%ERROR_T_AT_AEOLUS_AUXMET)  = 0.8_JPRB
    SATHDR%DATA(JAUXMET, SATHDR%ERROR_RH_AT_AEOLUS_AUXMET) = 0.4_JPRB
    SATHDR%DATA(JAUXMET, SATHDR%ERROR_P_AT_AEOLUS_AUXMET)  = RMDI ! not filled in away from surface
  ENDDO LEVEL_LOOP


  ! 2.2 Write Aux Met Data to ODB tables for model surface
  ILEV = KFLEVG+1

  IF( ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR) /= IRETRTYPE_BIN01_L1B )THEN
    WRITE (NULOUT,*) &
    & ' Aeolus_getamd: non-master obs in sfc_loop for jobs/retrtype =           :', &
    & JOBS, ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR)
    CALL FLUSH(NULOUT)
    CYCLE OBS_LOOP
  ENDIF


  IF( ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR) == IRETRTYPE_BIN01_L1B )THEN
    WRITE (NULOUT,*) &
    & ' Aeolus_getamd: sfc debug jobs, i_sat(unused) =           :', &
    & JOBS, I_SAT
    CALL FLUSH(NULOUT)
  ENDIF


  !JAUXMET      = 0 ! Offset test
  !Debug-20080331 JAUXMET      = ( JOBS - 1 ) * i_num_auxmet ! Offset test
  JAUXMET      = ( JMASTER - 1 ) * I_NUM_AUXMET ! Offset test
  JAUXMET      = JAUXMET + ILEV

  IF( ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR) == IRETRTYPE_BIN01_L1B )THEN
    WRITE (NULOUT,*) &
    & ' Aeolus_getamd: sfc indices jobs, i_sat, i_aeolus_hdr, JAUXMET =           :', &
    & JOBS, I_SAT, I_AEOLUS_HDR, JAUXMET
    CALL FLUSH(NULOUT)
  ENDIF

  !Convert from geopotential (m^2/s^2) to geometric height (m)
  Z_ZTOP = YDGP5%GEOPH(JOBS,KFLEVG,IH)/(Z_GRAV - YDGP5%GEOPH(JOBS,KFLEVG,IH)/Z_RADIUS)
  Z_ZNOM = YDGP5%GEOPH(JOBS,KFLEVG,IH)/(Z_GRAV - YDGP5%GEOPH(JOBS,KFLEVG,IH)/Z_RADIUS)

  SATHDR%DATA(JAUXMET, SATHDR%LEV_AT_AEOLUS_AUXMET )     = 0
  SATHDR%DATA(JAUXMET, SATHDR%PTOP_AT_AEOLUS_AUXMET )    = YDGP5%PRESH(JOBS,KFLEVG,IH)
  SATHDR%DATA(JAUXMET, SATHDR%PNOM_AT_AEOLUS_AUXMET )    = YDGP5%PRESH(JOBS,KFLEVG,IH)
  SATHDR%DATA(JAUXMET, SATHDR%ZTOP_AT_AEOLUS_AUXMET )    = Z_ZTOP !PGEOPH5(JOBS,KFLEVG)
  SATHDR%DATA(JAUXMET, SATHDR%ZNOM_AT_AEOLUS_AUXMET )    = Z_ZNOM !PGEOPH5(JOBS,KFLEVG)
  SATHDR%DATA(JAUXMET, SATHDR%U_AT_AEOLUS_AUXMET )       = PUV10M5(JOBS,1)
  SATHDR%DATA(JAUXMET, SATHDR%V_AT_AEOLUS_AUXMET )       = PUV10M5(JOBS,2)
  SATHDR%DATA(JAUXMET, SATHDR%T_AT_AEOLUS_AUXMET)        = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%RH_AT_AEOLUS_AUXMET)       = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%Q_AT_AEOLUS_AUXMET)        = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%CC_AT_AEOLUS_AUXMET)       = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%CLWC_AT_AEOLUS_AUXMET)     = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%CIWC_AT_AEOLUS_AUXMET)     = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%ERROR_T_AT_AEOLUS_AUXMET)  = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%ERROR_RH_AT_AEOLUS_AUXMET) = RMDI
  SATHDR%DATA(JAUXMET, SATHDR%ERROR_P_AT_AEOLUS_AUXMET)  = 0.5_JPRB ! Only do for surface pressure

ENDDO OBS_LOOP

!  #]

!  #[
      
! 3.0 Closing

IF (LHOOK) CALL DR_HOOK('AEOLUS_GETAMD',1,ZHOOK_HANDLE)

  !  #]

END SUBROUTINE AEOLUS_GETAMD

