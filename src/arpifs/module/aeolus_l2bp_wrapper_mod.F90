MODULE AEOLUS_L2BP_WRAPPER_MOD
CONTAINS
SUBROUTINE AEOLUS_L2BP_WRAPPER(KLEN) ! Placeholder for future development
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
!     2007-May-30   David Tan         Lower rejection flag
!     2007-Jun-01   David Tan         Coding norm compliance
!     2007-Jun-12   David Tan         Set vertco_type@hdr
!     2007-Sep-25   David Tan         Make zhook_handle local to each routine
!     2007-Nov-04   T.Wilhelmsson
!                   O.Spaniel       removing of severe breaks of coding norms
!     2007-Nov-27   David Tan         Fill/use aeolus_2b table
!     2007-Dec-05   David Tan         Aeolus_l2bp_wrapper: new looping/indexing
!     2008-Jan-24   David Tan         New dummy L2B retrievals
!     2008-Jan-25   David Tan         Disable ilen_step_l1b.
!     2008-Jan-31   David Tan         Use aeolus_hdr.offset@sat
!     2008-Feb-14   David Tan         Suspend use of aeolus offsets.
!     2008-Mar-06   David Tan         Transfer from aeolus_2b table to body table
!                                       moved to pp_obs/aeolus_l2b_to_body.F90
!     2008-Apr-01   David Tan         Use JMASTER in aeolus offsets.

!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIS, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMNMCOD , ONLY : NHEIGVC ! For debug prints only
USE YOMLUN   , ONLY : NULOUT
USE YOMDB

!     -------------------------------------------------------------------------
! Type and variable definitions
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 

! local variables           

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: imax_num_l2b_obs_classes ! TODO: make this a parameter?
INTEGER(KIND=JPIM) :: istep_l2b_obs_classes    ! TODO: make this a parameter?
INTEGER(KIND=JPIM) :: inum_l2b_obs_classes ! Might vary for each L1B obs
INTEGER(KIND=JPIM) :: JOBS, i_l2b     ! loops
INTEGER(KIND=JPIM) :: i_l2b_channel    ! loops
INTEGER(KIND=JPIM) :: i_l2b_rangebin   ! loops
INTEGER(KIND=JPIM) :: i_aeolus_2b ! indices for ODB arrays
INTEGER(KIND=JPIM) :: i_aeolus_2b_offset ! indices for ODB arrays
INTEGER(KIND=JPIM) :: i_aeolus_hdr ! indices for ODB arrays
INTEGER(KIND=JPIM) :: i_sat        ! indices for ODB arrays
INTEGER(KIND=JPIM) :: JMASTER

! Other local variables
INTEGER(KIND=JPIM), PARAMETER :: JP_NUM_AEOLUS_RANGEBINS=24
INTEGER(KIND=JPIM), PARAMETER :: JP_SONDE_TYPE_BIN01_L1B=1

! Aeolus variables
!    character(len=maxlen_IntAuc) :: str_value
!    integer(IntAuc)              :: value
!    integer(i_)                  :: error_flag
    character(len=4)   :: cl_str_value
    integer(kind=jpis) :: ivalue
    integer(kind=jpim) :: i_error_flag

! Dummy outputs from Aeolus L2B processor
REAL(KIND=JPRB)    :: zdummy_cog_lat, zdummy_cog_lon, zdummy_zbase, zdummy_ztop, zdummy_hlos
REAL(KIND=JPRB)    :: zdummy_zmid

!#include "fcobs.h"
#include "openmp_obs.h"

  !  #[
       
  ! 1.0 Preliminaries

  IF (LHOOK) CALL DR_HOOK('AEOLUS_L2BP_WRAPPER_MOD:AEOLUS_L2BP_WRAPPER',0,ZHOOK_HANDLE)

  imax_num_l2b_obs_classes = 5
  istep_l2b_obs_classes    = imax_num_l2b_obs_classes + 1 ! allows for L1B rows (hlos_method=0)
  JMASTER = 0

  !  #]

  !  #[
       
  ! 2.0 Interface to Aeolus Level-2B processor

    WRITE (NULOUT,*) ' aeolus_l2bp_wrapper: not yet implemented'

    ! 2.1 Aeolus setup

    ! Small test

    i_error_flag = 0 ! no_error

    cl_str_value='+255'
    !call GetIntAuc(str_value,value,error_flag)
    call aeolus_l2bp_primary_ec(cl_str_value,ivalue,i_error_flag)
    !IF (error_flag /= no_error) return
    !IF (error_flag /= no_error) THEN
    IF (i_error_flag /= 0) THEN
       write (NULOUT,*) 'aeolus_l2bp_wrapper: aeolus_l2bp_primary_ec i_error_flag = ', i_error_flag
    ELSE
       write (NULOUT,*) 'aeolus_l2bp_wrapper: aeolus_l2bp_primary_ec returns = ', ivalue
    ENDIF

    !call aeolus_l2bp_setup()

    ! loop through each observation but only generate Level-2B retrievals when Obs=L1b-Bin01

    OBS_LOOP: DO JOBS = 1, klen

      IF( ROBHDR(JOBS,MDB_SONDE_TYPE_AT_HDR) /= JP_SONDE_TYPE_BIN01_L1B ) CYCLE OBS_LOOP
      JMASTER = JMASTER + 1

      WRITE (NULOUT,*) 'dt-debug: Vertical coord ROBODY(JOBS,MDBVCO), NHEIGVC = ',&
                      & ROBODY(JOBS,MDBVCO), NHEIGVC

      ! Fill ODB aeolus_2b table.
      ! This table is used in lag tasks to create L2B.EE files.
      ! The placeholders used represent output from a dummy L2B processor.
      inum_l2b_obs_classes = imax_num_l2b_obs_classes ! TODO: replace with
                                                    ! actual number for this L1B obs.
      aeolus_2b_channel_loop: DO i_l2b_channel = 0, 1 ! Rayleigh and Mie channels (or vice versa?)
       aeolus_2b_rangebin_loop: DO i_l2b_rangebin = 1, jp_num_aeolus_rangebins
        aeolus_2b_class_loop: DO i_l2b = 1, inum_l2b_obs_classes

         ! TODO: consider the following use of aeolus_hdr.offset@sat

         !i_sat               = ROBHDR(JOBS,  MLNK_HDR2SAT(1))        ! Offset
         !i_sat               = i_sat + 1
         i_sat = JOBS

         i_aeolus_hdr        = ROBDDR(i_sat, MLNK_SAT2AEOLUS_HDR(1)) ! Offset
         i_aeolus_hdr        = i_aeolus_hdr + 1

         !i_aeolus_2b_offset  = ROBSU(i_aeolus_hdr,MLNK_AEOLUS_HDR2AEOLUS_2B(1))
         !i_aeolus_2b_offset  = ( JOBS - 1 ) * ( 2 * jp_num_aeolus_rangebins * istep_l2b_obs_classes )! Offset test
         i_aeolus_2b_offset  = ( JMASTER - 1 ) * ( 2 * jp_num_aeolus_rangebins * istep_l2b_obs_classes )! Offset test

         IF( (i_l2b_channel == 0) .AND. (i_l2b_rangebin == 1) .AND. (i_l2b == 1) )THEN
          IF( ROBHDR(JOBS,MDB_SONDE_TYPE_AT_HDR) == JP_SONDE_TYPE_BIN01_L1B )THEN
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_hdr, i_aeolus_2b_offset = ',&
                            &           i_aeolus_hdr, i_aeolus_2b_offset
            CALL FLUSH(NULOUT)
          ENDIF
         ENDIF

         i_aeolus_2b = i_aeolus_2b_offset &
                     & + ( i_l2b_channel * jp_num_aeolus_rangebins + i_l2b_rangebin -1 ) * &
                     &   istep_l2b_obs_classes &
                     & + 1 &   ! allows for L1B rows (i_l2b/hlos_method=0)
                     & + i_l2b ! Index in aeolus_2b table ! TODO: change when kset issue solved?
         IF ( i_aeolus_2b > size(SATBODY(:,1)) ) THEN
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_2b exceeds size(satbody(:,1)) = ',&
                            & i_aeolus_2b, size(SATBODY(:,1))
            CALL FLUSH(NULOUT)
         ENDIF

         ! Sanity check of current values vs pre-filled values for channel, aeolus_bin2b and hlos_method
          IF( ROBHDR(JOBS,MDB_SONDE_TYPE_AT_HDR) == JP_SONDE_TYPE_BIN01_L1B )THEN
            WRITE (NULOUT,*) 'dt-debug: i_aeolus_2b, i_l2b = ',&
                            & i_aeolus_2b, i_l2b
            CALL FLUSH(NULOUT)
          ENDIF
         if (      ( i_l2b_channel  /= SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B)      ) &
            & .or. ( i_l2b_rangebin /= SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B)        ) &
            & .or. ( i_l2b          /= SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B)  ) ) then
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: WARNING: INDEX CONFLICT, OVERWRITING MAY OCCUR!!'
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_aeolus_2b, i_l2b = ',&
                            & i_aeolus_2b, i_l2b
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: channel     current/pre-filled = ',&
                            & i_l2b_channel, SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B )
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: bin2b       current/pre-filled = ',&
                            & i_l2b_rangebin, SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B )
            WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: hlos_method current/pre-filled = ',&
                            & i_l2b, SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B )
            CALL FLUSH(NULOUT)
         else
          IF( ROBHDR(JOBS,MDB_SONDE_TYPE_AT_HDR) == JP_SONDE_TYPE_BIN01_L1B )THEN
            WRITE(NULOUT,*) 'dt-debug: aeolus_2b table entries match correctly'
            CALL FLUSH(NULOUT)
          ENDIF
         endif

       IF( ROBHDR(JOBS,MDB_SONDE_TYPE_AT_HDR) == JP_SONDE_TYPE_BIN01_L1B )THEN
         ! Set some dummy values for outputs of L2B processor
         zdummy_cog_lat = ROBHDR(JOBS,MDBLAT) + i_l2b * 0.2_JPRB ! Latitude ! TODO: generalize placeholder
         zdummy_cog_lon = ROBHDR(JOBS,MDBLON) - i_l2b * 0.2_JPRB ! Longitude ! TODO: generalize placeholder

         zdummy_zmid    = ROBODY(JOBS,MDBPPP)
         zdummy_zmid    = zdummy_zmid + ( 1 - i_l2b_rangebin ) * 10000._JPRB ! Steps of 10000 m2/s2
         IF( i_l2b_rangebin > 16 )THEN
            zdummy_zmid = zdummy_zmid + ( i_l2b_rangebin - 16 ) * ( 10000._JPRB - 4000._JPRB ) ! Reduce steps to 4000 m2/s2
         ENDIF
         zdummy_zmid    = zdummy_zmid + i_l2b_channel * 100._JPRB - i_l2b * 10._JPRB

         zdummy_zbase   = zdummy_zmid - 5._JPRB ! zbase geopotential height (not pressure) ! TODO: generalize placeholder
         zdummy_ztop    = zdummy_zmid + 5._JPRB ! ztop  geopotential height (not pressure) ! TODO: generalize placeholder
         zdummy_hlos    = ROBODY(JOBS,MDBVAR) - i_l2b_rangebin * 1.0_JPRB &
                                            & + i_l2b          * 0.1_JPRB &
                                            & + i_l2b_channel * 0.01_JPRB ! HLOS ! TODO: generalize placeholder

         SATBODY(i_aeolus_2b, MDB_AZIMUTH_AT_AEOLUS_2B )      = 97. ! TODO: generalize placeholder
         !! SATBODY(i_aeolus_2b, MDB_CHANNEL_AT_AEOLUS_2B )      = i_l2b_channel  ! TODO: overwrite pre-filled value?
         !! SATBODY(i_aeolus_2b, MDB_BIN2B_AT_AEOLUS_2B )        = i_l2b_rangebin ! TODO: overwrite pre-filled value?
         !! SATBODY(i_aeolus_2b, MDB_HLOS_METHOD_AT_AEOLUS_2B )  = i_l2b          ! TODO: overwrite pre-filled value?
         SATBODY(i_aeolus_2b, MDB_COG_LAT_AT_AEOLUS_2B )      = zdummy_cog_lat
         SATBODY(i_aeolus_2b, MDB_COG_LON_AT_AEOLUS_2B )      = zdummy_cog_lon
         SATBODY(i_aeolus_2b, MDB_COG_ZBASE_AT_AEOLUS_2B )    = zdummy_zbase       ! TODO: factor of g
         SATBODY(i_aeolus_2b, MDB_COG_ZTOP_AT_AEOLUS_2B )     = zdummy_ztop        ! TODO: factor of g
         SATBODY(i_aeolus_2b, MDB_HLOS_AT_AEOLUS_2B )         = zdummy_hlos
         SATBODY(i_aeolus_2b, MDB_HLOS_ERR_AT_AEOLUS_2B )     = 15._JPRB ! HLOS_error ! TODO: generalize placeholder
       ENDIF

        ENDDO aeolus_2b_class_loop
       ENDDO aeolus_2b_rangebin_loop
      ENDDO aeolus_2b_channel_loop
    ENDDO OBS_LOOP ! JOBS

  !  #]

  !  #[
       
  ! 3.0 Closing

  IF (LHOOK) CALL DR_HOOK('AEOLUS_L2BP_WRAPPER_MOD:AEOLUS_L2BP_WRAPPER',1,ZHOOK_HANDLE)

  !  #]
END SUBROUTINE AEOLUS_L2BP_WRAPPER
END MODULE AEOLUS_L2BP_WRAPPER_MOD
