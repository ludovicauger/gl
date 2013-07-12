subroutine bufr2odb_aeolus(h,message_number,kmodlev,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!**** *bufr2odb_aeolus*


!     Purpose.
!     --------
!        ADM aeolus windprofiles



!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------
!     M.Rohn             (Jan 2006)   adopt bufr2odb for Aeolus 
!     D.Tan              (Oct 2007)   Naming consistency for aeolus_2b table
!     D.Tan              (Dec 2007)   NSPECTROMETER=20 for L1BP V1.04 onwards
!     D.Tan              (Mar 2008)   Expand aeolus_2b table to include rows for L1B (hlos_method=0).
!     D.Tan              (Sep 2008)   Dimension intermediate arrays with NSPECTROMETER for L1BP V1.04 onwards
!     D.Tan              (Sep 2008)   Fix indexing i -> iaeolus_1b
!     D.Tan              (Sep 2008)   Fix writing of Reference Pulses (bin 0, correct channel)
!     D.Tan              (Sep 2008)   Fix searching for Measurement Bin Geolocation (start+1)
!     D.Tan              (Nov 2008)   Shorten some variable names
!     D.Tan              (Nov 2008)   Dem_Int_Alt@aeolus_hdr and SNR at aeolus_1b meas-bin level
!     D.Tan              (Apr 2010)   Check for Missing before geoid subtraction
!     D.Tan/B.Krzeminski (Jun 2010)   Update offsets and lengths for new elements
!     D.Tan/B.Krzeminski (Aug 2010)   Fix indexing in section 4.1.2 and 4.1.3
!     M. Rennie          (Mar 2011)   Change sonde_type@hdr -> retrtype@hdr, aux@body-> azimuth@sat

!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

implicit none

LOGICAL, parameter        :: LVERBOSE  = .true.

! -- BUFR constants
INTEGER(KIND=JPIM), parameter :: NCHANNEL  =   2
INTEGER(KIND=JPIM), parameter :: NPROFILE  =  24
INTEGER(KIND=JPIM), parameter :: NCLASS_2B =   5

!
! Settings for Bufr encoder from client_mam_CY31R1_Aug31_changes, suitable for DLR-L1BP V1.3
!INTEGER(KIND=JPIM), parameter :: NSPECTROMETER_20060901 =  18
!INTEGER(KIND=JPIM), parameter :: NSPECTROMETER          =  NSPECTROMETER_20060901
!
! Settings for Bufr encoder from client_dat_CY31R1_Nov25_bufr, suitable for MDA-L1BP V1.04 onwards
INTEGER(KIND=JPIM), parameter :: NSPECTROMETER_20061125 =  20
INTEGER(KIND=JPIM), parameter :: NSPECTROMETER          =  NSPECTROMETER_20061125
!
INTEGER(KIND=JPIM), parameter :: NTRIPOD_CORR     =  16
INTEGER(KIND=JPIM) :: NFREQUENCY_STEP  =  60 ! Not a constant; can be changed via ODB_getval()

INTEGER(KIND=JPIM), parameter :: NVARIABLE =   1

INTEGER(KIND=JPIM)                       :: B_DESC_DATA = 017002
INTEGER(KIND=JPIM), dimension( 8)        :: B_CODE_DATA = (/   0, & ! header
                                                               1, & ! geolocation
                                                               2, & ! product confidence
                                                               3, & ! ground wind detection
                                                               4, & ! measurement data
                                                               5, & ! useful signal
                                                               6, & ! wind velocity
                                                               7  & ! calibration and characterization
                                                           /)

INTEGER(KIND=JPIM)                       :: B_DESC_CHAN = 017001
INTEGER(KIND=JPIM), dimension( 4)        :: B_CODE_CHAN = (/   0, & ! mie
                                                               1, & ! rayleigh
                                                               2, & ! rayleigh_A
                                                               3  & ! rayleigh_B
                                                           /)

! indices: L1B head section
INTEGER(KIND=JPIM)                       :: B_L1B_HDR_START      =   1
INTEGER(KIND=JPIM)                       :: B_L1B_HDR_LENGTH     =  17


! NCHANNEL+1 = 3: (start of entire data section / start for channel 1:Mie / start for channel 2:Rayleigh )

! indices: obs scale geolocation section, Mie part, Rayleigh part
INTEGER(KIND=JPIM), dimension(3):: B_OBS_GEO_START    = (/   18,   20,  221 /)
INTEGER(KIND=JPIM)              :: B_OBS_GEO_LENGTH   =   8

! indices: obs scale product confidence section, Mie part, Rayleigh part not yet included
INTEGER(KIND=JPIM), dimension(3):: B_OBS_PCD_START    = (/  422,  498,  574 /)
INTEGER(KIND=JPIM)              :: B_OBS_PCD_LENGTH   =   3

! indices: obs scale ground wind detection section, Mie part, Rayleigh part
INTEGER(KIND=JPIM), dimension(3):: B_OBS_GWD_START    = (/  674,  675,  681 /)
INTEGER(KIND=JPIM)              :: B_OBS_GWD_LENGTH   =   2

! indices: obs scale wind velocity section, Mie part, Rayleigh part
INTEGER(KIND=JPIM), dimension(3):: B_OBS_WV_START     = (/  791,  792,  865 /)
INTEGER(KIND=JPIM)              :: B_OBS_WV_LENGTH    =   3

! indices: obs scale calibration/characterization section, Mie part, Rayleigh part
INTEGER(KIND=JPIM), dimension(3):: B_OBS_CC_START     = (/  938,  965, 1335 /)
INTEGER(KIND=JPIM)              :: B_OBS_CC_LENGTH    =   6 ! repeated for frequency steps



! dimensions: measurement scale / only relative indices in replication block
INTEGER(KIND=JPIM) :: B_MEAS_MAXNUMBER      =   67
INTEGER(KIND=JPIM) :: B_MEAS_START          = 1705
!
! Settings for Bufr encoder from client_mam_CY31R1_Aug31_changes, suitable for DLR-L1BP V1.3
!INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH_20060901 = 1296
!INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH          = B_MEAS_LENGTH_20060901
!
! Settings for Bufr encoder from client_dat_CY31R1_Nov25_bufr, suitable for MDA-L1BP V1.04 onwards
!INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH_20061125 = 1348 ! Bufr encoder from client_dat_CY31R1_Nov25_bufr
!INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH          = B_MEAS_LENGTH_20061125 ! Suitable for MDA-L1BP V1.04 onwards
!
! Settings for Bufr encoder from client_dat_CY36R3_May26_expected, suitable for L1BP-V5.05/L2BP-V1.50 onwards
INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH_20100526 = 1356 ! Bufr encoder from client_dat_CY36R3_May26_expected
INTEGER(KIND=JPIM), PARAMETER :: B_MEAS_LENGTH          = B_MEAS_LENGTH_20100526 ! Suitable for MDA-L1BP V5.05 onwards

! indices: meas scale geolocation section, Mie part, Rayleigh part
INTEGER(KIND=JPIM), dimension(3):: B_MEAS_GEO_START   = (/    2,    8,  109 /)
INTEGER(KIND=JPIM)              :: B_MEAS_GEO_LENGTH  =   4

! indices: meas scale product confidence section, Mie part, Rayleigh_A, Rayleigh_B part, first Scattering_Ratio_Mie
INTEGER(KIND=JPIM), dimension(5):: B_MEAS_PCD_START             = (/  210,  277,  328,  379, 228 /)
INTEGER(KIND=JPIM)              :: B_MEAS_PCD_LENGTH            =  2

! indices: meas scale measurement data section, Mie part, Rayleigh_A, Rayleigh_B part, Mie-data
!
! Settings for Bufr encoder from client_mam_CY31R1_Aug31_changes, suitable for DLR-L1BP V1.3
!INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START_20060901   = (/  422,  423,  442,  444, 446 /)
!INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START            = B_MEAS_MDS_START_20060925
!INTEGER(KIND=JPIM)              :: B_MEAS_MDS_LENGTH  =   19 ! repeated for Mie meas data
!
! Settings for Bufr encoder from client_dat_CY31R1_Nov25_bufr, suitable for MDA-L1BP V1.04 onwards
!INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START_20061125   = (/  422,  423,  444,  446, 448 /)
!INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START            = B_MEAS_MDS_START_20061125
!
! Settings for Bufr encoder from client_dat_CY36R3_May26_expected, suitable for L1BP V5.05 onwards
INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START_20100526   = (/  430,  431,  452,  454, 456 /)
INTEGER(KIND=JPIM), PARAMETER, dimension(5):: B_MEAS_MDS_START            = B_MEAS_MDS_START_20100526
!
INTEGER(KIND=JPIM)              :: B_MEAS_MDS_LENGTH  =   NSPECTROMETER + 1 ! repeated for Mie meas data

! indices: meas scale useful signal section, Mie part, Rayleigh
!
! Settings for Bufr encoder from client_mam_CY31R1_Aug31_changes, suitable for DLR-L1BP V1.3
!INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START_20060901   = (/  922,  923,  999 /)
!INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START            = B_MEAS_US_START_20060901
!
! Settings for Bufr encoder from client_dat_CY31R1_Nov25_bufr, suitable for MDA-L1BP V1.04 onwards
!INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START_20061125   = (/  974,  975,  1051 /)
!INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START            = B_MEAS_US_START_20061125
!
! Settings for Bufr encoder from client_dat_CY36R3_May25_expected, suitable for L1BP V5.05 onwards
INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START_20100526   = (/  982,  983,  1059 /)
INTEGER(KIND=JPIM), PARAMETER, dimension(3):: B_MEAS_US_START            = B_MEAS_US_START_20100526
!
INTEGER(KIND=JPIM)              :: B_MEAS_US_LENGTH_MIE  =    3
INTEGER(KIND=JPIM)              :: B_MEAS_US_LENGTH_RAY  =    6


! -- BUFR indices for each L1B data section
! obs scale elements: @hdr
INTEGER(KIND=JPIM), dimension(12)  :: B_hdr_idx
INTEGER(KIND=JPIM), dimension(12)  :: B_hdr=(/ &
   001007, 002019, 004001, 004002, 004003, &
   004004, 004005, 004007, 005001, 006001, &
   017010, &
   017100 &
   /)

! obs scale geolocation @1b / only relative indices
INTEGER(KIND=JPIM), dimension( 4)  :: B_obs_geo_idx
INTEGER(KIND=JPIM), dimension( 4)  :: B_obs_geo=(/ &
   017006, 017003, 017010, 005021 &
   /)

! obs scale product confidence @aeolus_hdr / only relative indices
INTEGER(KIND=JPIM), dimension( 1)  :: B_obs_pcd_idx
INTEGER(KIND=JPIM), dimension( 1)  :: B_obs_pcd=(/ &
   017062 &
   /)

! obs scale ground wind @aeolus_hdr / only relative indices
INTEGER(KIND=JPIM), dimension( 2)  :: B_obs_gwd_idx
INTEGER(KIND=JPIM), dimension( 2)  :: B_obs_gwd=(/ &
   017030, 017031 &
   /)

! obs scale wind velocity @body / only relative indices
INTEGER(KIND=JPIM), dimension( 1)  :: B_obs_wv_idx
INTEGER(KIND=JPIM), dimension( 1)  :: B_obs_wv=(/ &
   017062 &
   /)

! obs scale calibration/characterization @aeolus_hdr / only relative indices
INTEGER(KIND=JPIM), dimension(13)  :: B_obs_cc_idx
INTEGER(KIND=JPIM), dimension(13)  :: B_obs_cc=(/ &
   017200, 017201, 017202, &
   017203, &
   017205, 017206, 017207, 017208, 017209, &
   017218, 017219, 017220, 017221 &
   /)


! meas scale geolocation @1b / only relative indices
INTEGER(KIND=JPIM), dimension( 6)  :: B_meas_geo_idx
INTEGER(KIND=JPIM), dimension( 6)  :: B_meas_geo=(/ &
   017004, 017062, &
   017003, 005001, 006001, 017010 &
   /)

! meas scale product confidence @1b / only relative indices
INTEGER(KIND=JPIM), dimension( 4)  :: B_meas_pcd_idx
INTEGER(KIND=JPIM), dimension( 4)  :: B_meas_pcd=(/ &
   017020, &
   017021, 017021, 017021 &
   /)

! meas scale measurement data @1b / only relative indices
INTEGER(KIND=JPIM), dimension( 2)  :: B_meas_mds_idx
INTEGER(KIND=JPIM), dimension( 2)  :: B_meas_mds=(/ &
   017226, 017227 &
   /)

! meas scale useful signal @1b / only relative indices
INTEGER(KIND=JPIM), dimension( 1)  :: B_meas_us_idx
INTEGER(KIND=JPIM), dimension( 1)  :: B_meas_us=(/ &
   017051 &
   /)


! first entry in kbox is not necessarily first element in template! 
INTEGER(KIND=JPIM)                 :: i_templ_offset



!-- ODB variable

INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8

REAL(KIND=JPRB)  , parameter :: eps=1.0E-6_JPRB

REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: bufr(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)

REAL(KIND=JPRB), allocatable :: aeolus_hdr(:,:)
REAL(KIND=JPRB), allocatable :: aeolus_hdr_cal(:,:)
REAL(KIND=JPRB), allocatable :: aeolus_1b(:,:)
REAL(KIND=JPRB), allocatable :: aeolus_auxmet(:,:)
REAL(KIND=JPRB), allocatable :: aeolus_2b(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat

INTEGER(KIND=JPIM) :: nrows_aeolus_hdr, ncols_aeolus_hdr
INTEGER(KIND=JPIM) :: nrows_aeolus_hdr_cal, ncols_aeolus_hdr_cal
INTEGER(KIND=JPIM) :: nrows_aeolus_1b, ncols_aeolus_1b
INTEGER(KIND=JPIM) :: nrows_aeolus_auxmet, ncols_aeolus_auxmet
INTEGER(KIND=JPIM) :: nrows_aeolus_2b, ncols_aeolus_2b

INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable

INTEGER(KIND=JPIM)                 :: i,ix,iii,iy,icalib
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw

INTEGER(KIND=JPIM)                 :: ival,skip,width,irval
INTEGER(KIND=JPIM)                 :: body_offset, bufr_offset, length, errstat_offset
INTEGER(KIND=JPIM)                 :: sat_offset
INTEGER(KIND=JPIM)                 :: aeolus_hdr_offset, aeolus_1b_offset, aeolus_2b_offset, aeolus_auxmet_offset
INTEGER(KIND=JPIM)                 :: aeolus_hdr_cal_offset
INTEGER(KIND=JPIM)                 :: iobs, iaeolus_1b, iaeolus_2b, iaeolus_auxmet, ibufr

INTEGER(KIND=JPIM)                 :: number_of_subsets
INTEGER(KIND=JPIM)                 :: number_of_measurements
INTEGER(KIND=JPIM)                 :: number_of_model_level
INTEGER(KIND=JPIM)                 :: sequence_number, retrieval_type,entry_number
INTEGER(KIND=JPIM)                 :: total_bufr_size
INTEGER(KIND=JPIM)                 :: start, delta, finish

! indices to scroll the data 
INTEGER(KIND=JPIM)                 :: iclass
INTEGER(KIND=JPIM)                 :: imeas
INTEGER(KIND=JPIM)                 :: ichan
INTEGER(KIND=JPIM)                 :: iprof
INTEGER(KIND=JPIM)                 :: iarray

! variables to hold data values
INTEGER(KIND=JPIM)                 :: isatid, isatinst
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime
INTEGER(KIND=JPIM)                 :: isensor_value, imeas_value, ibin_value

INTEGER(KIND=JPIM), dimension( 2)  :: icalibration_valid


REAL(KIND=JPRB)                    :: rlat_dem, rlon_dem, ralt_dem
REAL(KIND=JPRB)                    :: rlos, rlos_error, rheight, razimuth
REAL(KIND=JPRB)                    :: rgeoid_seprtn
REAL(KIND=JPRB)                    :: rheight_above_geoid
REAL(KIND=JPRB)                    :: rlaser_wavlen

REAL(KIND=JPRB)                    :: rray_a_ref_pulse, rray_b_ref_pulse
REAL(KIND=JPRB)                    :: rray_a_ref_pulse_to_write, rray_b_ref_pulse_to_write

REAL(KIND=JPRB)                    :: rmie_useful_signal, rray_a_useful_signal, rray_b_useful_signal
REAL(KIND=JPRB)                    :: rmie_snr, rraya_snr, rrayb_snr


REAL(KIND=JPRB), dimension( 2)     :: rground_wind, rground_wind_weight
REAL(KIND=JPRB), dimension( 3)     :: rmie_error_quantifier
REAL(KIND=JPRB), dimension( 4)     :: rray_error_quantifier
REAL(KIND=JPRB), dimension(16)     :: rtripod_correction

REAL(KIND=JPRB), dimension( 2,60)  :: rfrequency_offset
REAL(KIND=JPRB), dimension( 2,60)  :: rmeas_response
REAL(KIND=JPRB), dimension( 2,60)  :: rmeas_response_err
REAL(KIND=JPRB), dimension( 2,60)  :: rref_pulse_response
REAL(KIND=JPRB), dimension( 2,60)  :: rref_pulse_response_err

REAL(KIND=JPRB), dimension( 2)     :: rmeas_mean_sensitivity
REAL(KIND=JPRB), dimension( 2)     :: rmeas_zero_frequency
REAL(KIND=JPRB), dimension( 2)     :: rmeas_response_err_stdev
REAL(KIND=JPRB), dimension( 2)     :: rref_pulse_mean_sensitivity

REAL(KIND=JPRB), dimension( NSPECTROMETER)    :: rmie_ref_pulse
REAL(KIND=JPRB), dimension( NSPECTROMETER)    :: rmie_ref_pulse_to_write
REAL(KIND=JPRB), dimension( NSPECTROMETER)    :: rmie_data


INTEGER(KIND=JPIM)                 :: kout, igroupid, &
                                   & ibufrtype,isubtype,iobstype,icodetype,&
                                   & isensor,ireportype

character(len=256), dimension(:), allocatable :: csgn
character(len= 64)                 :: productname

logical, save :: LLfirst_time = .TRUE.


! subroutine arguments

INTEGER(KIND=JPIM), intent(inout)    :: h
INTEGER(KIND=JPIM), intent(inout)    :: message_number
INTEGER(KIND=JPIM), intent(inout)    :: kerr
INTEGER(KIND=JPIM), intent(in)       :: kmodlev

REAL(KIND=JPRB)                      :: ZHOOK_HANDLE

LOGICAL                              :: Lwrong_report

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_AEOLUS',0,ZHOOK_HANDLE)

if (LLfirst_time) then
  NFREQUENCY_STEP = ODB_getval(h, '$numaeoluscalibsteps')
  LLfirst_time = .FALSE.
endif

! ----------------------------
!           0. init
! ----------------------------

! dimension for aeolus_auxmet
number_of_model_level = kmodlev+1


nbytpw=jbpw/8

! ----------------------------
!           1. open bufr
! ----------------------------

iobs           = 0
ibufr          = 0
iaeolus_1b     = 0
iaeolus_auxmet = 0
iaeolus_2b     = 0

Lwrong_report = .false.   ! We assume all reports are correct

ierr=0
ksec1(7)=0
iword=kbufl/nbytpw+1

call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
if(ierr /= 0) then
  print*,'bus012 : error=',ierr
  call bexit(2)
ENDIF


kel=kelem
if(ksup(6) > 1) then
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
ENDIF

ierr=0

call bufrex(iword,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
 & ksec4,kel,cnames,cunits,kvals,values,cvals,ierr) 

if(ierr /= 0)  then
  print*,'bufrex : error=',ierr
  call bexit(2)
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)


! ----------------------------
!           1.1 test prints
! ----------------------------
if ( LVERBOSE ) then
!   Print section zero of bufr message.
!    -----------------------------------

  call buprs0(ksec0)

!   Print section one of bufr message.
!   -----------------------------------

  call buprs1(ksec1)


!   Print section two of bufr message.
!   -----------------------------------

!   ecmwf section 2 contains rdb key.
!              so unpack key

  call buukey(ksec1,ksec2,key,ksup,ierr)

!  print key

!  call buprs2(ksup ,key)

!  call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


  ist=1
  iend=B_MEAS_START + B_MEAS_LENGTH + 2

  print*,' EXPANDED DESCRIPTORS from BUFREX - includes 1st measurement '
  do ik=ist,iend

    if ( cunits(ik)(1:8) == 'CCITTIA5' ) then
      ival = ( values(ik) )/1000
      print*, ik, cnames(ik), cunits(ik), cvals(ival)
    else
      if (values(ik) >= rvind-eps .and. values(ik) <= rvind+eps) then
      print*, ik, cnames(ik), cunits(ik), " MISSING " 
      else
      print*, ik, cnames(ik), cunits(ik), values(ik)
      end if
    endif

  end do

!   do  ik=ist,iend
!
!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)
!
!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)
!
!   end do


  print*,' ODB column indices --- '
  print*, ' idx_aeolus_hdr    :', idx_aeolus_hdr
  print*, ' idx_aeolus_hdr_cal :', idx_aeolus_hdr_cal
  print*, ' idx_aeolus_1b     :', idx_aeolus_1b
  print*, ' idx_aeolus_2b     :', idx_aeolus_2b
  print*, ' idx_aeolus_auxmet :', idx_aeolus_auxmet


endif ! LVERBOSE

! ----------------------------
!           2. allocate odb
! ----------------------------

!-- Get no. of columns in hdr and body table
!   Note: @LINK contains actually two columns: offset & length

rc = ODB_getsize(h, '@hdr', nrows_hdr, ncols_hdr,poolno=pool_number)
!   write(0,*) 'No. of columns in "hdr"-table : ',ncols_hdr
!   write(0,*) 'No. of rows    in "hdr"-table : ',nrows_hdr

rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat

rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

rc = ODB_getsize(h, '@bufr', nrows_bufr, ncols_bufr,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr"-table: ',ncols_bufr
!   write(0,*) 'No. of rows    in "bufr"-table: ',nrows_bufr

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

rc = ODB_getsize(h, '@aeolus_hdr', nrows_aeolus_hdr, ncols_aeolus_hdr,poolno=pool_number)
!   write(0,*) 'No. of columns in "aeolus_hdr"-table: ',ncols_aeolus_hdr
!   write(0,*) 'No. of rows    in "aeolus_hdr"-table: ',nrows_aeolus_hdr

rc = ODB_getsize(h, '@aeolus_hdr_cal', nrows_aeolus_hdr_cal, ncols_aeolus_hdr_cal,poolno=pool_number)
!   write(0,*) 'No. of columns in "aeolus_hdr_cal"-table: ',ncols_aeolus_hdr_cal
!   write(0,*) 'No. of rows    in "aeolus_hdr_cal"-table: ',nrows_aeolus_hdr_cal

rc = ODB_getsize(h, '@aeolus_1b', nrows_aeolus_1b, ncols_aeolus_1b,poolno=pool_number)
!   write(0,*) 'No. of columns in "aeolus_1b"-table: ',ncols_aeolus_1b
!   write(0,*) 'No. of rows    in "aeolus_1b"-table: ',nrows_aeolus_1b

rc = ODB_getsize(h, '@aeolus_auxmet', nrows_aeolus_auxmet, ncols_aeolus_auxmet,poolno=pool_number)
!   write(0,*) 'No. of columns in "aeolus_auxmet"-table: ',ncols_aeolus_auxmet
!   write(0,*) 'No. of rows    in "aeolus_auxmet"-table: ',nrows_aeolus_auxmet

rc = ODB_getsize(h, '@aeolus_2b', nrows_aeolus_2b, ncols_aeolus_2b,poolno=pool_number)
!   write(0,*) 'No. of columns in "aeolus_2b"-table: ',ncols_aeolus_2b
!   write(0,*) 'No. of rows    in "aeolus_2b"-table: ',nrows_aeolus_2b


body_offset=nrows_body
bufr_offset=nrows_bufr
sat_offset=nrows_sat

sequence_number=nrows_hdr
errstat_offset=nrows_errstat

aeolus_hdr_offset=nrows_aeolus_hdr
aeolus_hdr_cal_offset=nrows_aeolus_hdr_cal
aeolus_1b_offset=nrows_aeolus_1b
aeolus_auxmet_offset=nrows_aeolus_auxmet
aeolus_2b_offset=nrows_aeolus_2b


!-- Create poolno=pool_number


!-- hdr

number_of_subsets=ksec3(3)

! dimension: number of subsets * ( NCHANNEL * (NCLASS_2B+1) * NPROFILE )
!            - original L1B + 5x L2B classification
nrows_hdr =number_of_subsets * ( NCHANNEL * (NCLASS_2B+1) * NPROFILE )
if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0

! dimension: N variable for each HDR
nrows_body=NVARIABLE*nrows_hdr
if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

! dimension: N variable for each HDR
nrows_errstat=NVARIABLE*nrows_hdr
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=-nvind

! dimension: 1 for each BUFR message word
nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0

! dimension: 1 for each header --> ONELOOPER
nrows_sat=nrows_hdr
if(.not. allocated(sat)) allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

! dimension: 1 for each BRC obs
nrows_aeolus_hdr = number_of_subsets
if(.not. allocated(aeolus_hdr)) allocate(aeolus_hdr(nrows_aeolus_hdr, 0:ncols_aeolus_hdr))
aeolus_hdr=0

nrows_aeolus_hdr_cal = number_of_subsets * NFREQUENCY_STEP
if(.not. allocated(aeolus_hdr_cal)) allocate(aeolus_hdr_cal(nrows_aeolus_hdr_cal, 0:ncols_aeolus_hdr_cal))
aeolus_hdr_cal=0

! dimension: number of subsets * ( NCHANNEL * B_MEAS_MAXNUMBER * (NPROFILE+1) )
!            - (NPROFILE+1) --> to keep upper boundary
!            - we don't know delayed replication yet, so allow maximum 
!            - ODB_put only actual data --> number of subsets * ( NCHANNEL * number_of_measurements * (NPROFILE+1) )
nrows_aeolus_1b = number_of_subsets * ( NCHANNEL * B_MEAS_MAXNUMBER * (NPROFILE+1) )
if(.not. allocated(aeolus_1b)) allocate(aeolus_1b(nrows_aeolus_1b, 0:ncols_aeolus_1b))
aeolus_1b=0

! dimension: number of subsets * number_of_model_levels
nrows_aeolus_auxmet = number_of_subsets * number_of_model_level
if(.not. allocated(aeolus_auxmet)) allocate(aeolus_auxmet(nrows_aeolus_auxmet, 0:ncols_aeolus_auxmet))
aeolus_auxmet=0

! dimension: number of subsets * ( NCHANNEL * (NCLASS_2B+1) * NPROFILE )
!            - original L1B + 5x L2B classification
nrows_aeolus_2b =number_of_subsets * ( NCHANNEL * (NCLASS_2B+1) * NPROFILE )
if(.not. allocated(aeolus_2b)) allocate(aeolus_2b(nrows_aeolus_2b, 0:ncols_aeolus_2b))
aeolus_2b=0


!   Allocate memory for identifiers
if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


! ----------------------------
!           3. Resolve bit map
! ----------------------------

! Loop number of subsets
!     ------------------------
icalib = 1
do i=1,ksec3(3)

  number_of_measurements = 0

  ierr=0
  call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
  if(ierr /= 0) then
    print*,'bubox : error=', ierr
    call bexit(2)
  ENDIF


! ----------------------------
! 3.1 calculate indices 

! 3.1.1 elements appearing once per obs scale only
  if( i == 1 ) then

    B_hdr_idx(:) = 0

    do ix=1,size(B_hdr_idx)
      do iy=B_L1B_HDR_START, B_L1B_HDR_START + B_L1B_HDR_LENGTH-1 + 10
        if(B_hdr(ix) == kboxr(iy)) then
          B_hdr_idx(ix)=iy
          exit
        endif
      enddo
      if ( B_hdr_idx(ix) == 0 ) then
        print*,'bufr2odb_aeolus: header element :', B_hdr(ix) , '  not found'
        call bexit(2)
      endif
    enddo

!   bubox adds entries in the beginning
    i_templ_offset = B_hdr_idx(1)-1

! endif 1st subset
  endif

! 3.1.2 replication factor for all measurements within subset
  start=B_MEAS_START + i_templ_offset

  if( kboxr(start) == 031001) then
    number_of_measurements = vals(start)
  else
    print*,'bufr2odb_aeolus: L1B DELAYED REPLICATION not found'
    call bexit(2)
  endif

  if ( number_of_measurements <= 0 .or. number_of_measurements > B_MEAS_MAXNUMBER ) then
    print*,'bufr2odb_aeolus: unexpected number of measurements :', number_of_measurements , &
           ' / in subset=', i
    call bexit(2)
  endif


! ----------------------------
! 3.2 fetch header elements

! sat id
  if(B_hdr_idx(1) /= 0) then
    isatid = my_nint(vals(B_hdr_idx(1))) ! satellite identifier
    write(csgn(i),'(i3.3)') isatid
  else
    print*,'bufr2odb_aeolus: Satellite identifier not found'
    call bexit(2)
  ENDIF

! sat instrument
  if(B_hdr_idx(2)  /= 0) then
    isatinst = my_nint(vals(B_hdr_idx(2))) ! satellite instrument
  else
    print*,'bufr2odb_aeolus: Satellite instrument not found'
    call bexit(2)
  ENDIF

! YYYYMMDD
  if(B_hdr_idx(3) /= 0 .and. B_hdr_idx(4) /= 0 .and. B_hdr_idx(5) /= 0) then
    idate=my_nint(vals(B_hdr_idx(3)))*10000+my_nint(vals(B_hdr_idx(4)))*100+my_nint(vals(B_hdr_idx(5)))
  else
    print*,'bufr2odb_aeolus: Date not complete.'
    call bexit(2)
  ENDIF

! HHMMSS
  if(B_hdr_idx(6) /= 0 .and. B_hdr_idx(7) /= 0) then
    itime=my_nint(vals(B_hdr_idx(6)))*10000+my_nint(vals(B_hdr_idx(7)))*100
    if(B_hdr_idx(8) /= 0 ) then
      itime=itime+int(vals(B_hdr_idx(8)))
    ENDIF
  else
    print*,'bufr2odb_aeolus: Time not complete'
    call bexit(2)
  ENDIF

! qc latitude
  if(B_hdr_idx( 9) /= 0 ) then
    rlat_dem=vals( B_hdr_idx( 9) )
  else
    print*,'bufr2odb_aeolus: DEM Latitude is missing'
    call bexit(2)
  ENDIF

! qc longitude
  if(B_hdr_idx(10) /= 0 ) then
    rlon_dem=vals( B_hdr_idx(10) )
  else
    print*,'bufr2odb_aeolus: DEM Longitude is missing'
    call bexit(2)
  ENDIF

! DEM altitude
  if(B_hdr_idx(11) /= 0 ) then
    ralt_dem=vals( B_hdr_idx(11) )
  else
    print*,'bufr2odb_aeolus: DEM Altitude is missing'
    call bexit(2)
  ENDIF

! productname
  if(B_hdr_idx(12) /= 0 ) then

    ist = ( vals( B_hdr_idx(12) ) )/1000
    productname( 1:64)=cvals( ist )

  else
    print*,'bufr2odb_aeolus: productname is missing'
    call bexit(2)
  ENDIF

! ----------------------------
! 3.3 set rdb flags
  ival=0

! lat
  irval=0
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)
! lon
  ival=0
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)
! stalt
  ival=0
  skip=3
  width=2
  call sbyte(irval,ival,skip,width)


! ----------------------------
!           4. process observation scale
! ----------------------------

! ----------------------------
! 4.0 process values appearing once

! fetch geoid separation /  
  start=B_OBS_GEO_START(1) + 1 + i_templ_offset

  if( kboxr(start) == B_obs_geo(1) ) then
    B_obs_geo_idx(1)=start
  else
    print*,'bufr2odb_aeolus: obs scale geolocation geoid separation not found '
    call bexit(2)
  endif
  rgeoid_seprtn = vals( B_obs_geo_idx(1) )

! fetch some calibration elements
  start=B_OBS_CC_START(1) + i_templ_offset

  if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(8) ) then 
    print*,'bufr2odb_aeolus: obs scale calibration/characterization section not found '
    call bexit(2)
  endif

! calculate indices
  start=B_OBS_CC_START(1) + i_templ_offset + 1
  finish=start + B_OBS_CC_START(2) - B_OBS_CC_START(1)

  B_obs_cc_idx(1:3) = 0

  do ix=1,3
    do iy=start,finish
      if( B_obs_cc(ix) == kboxr(iy) ) then
        B_obs_cc_idx(ix)=iy
        exit
      endif
    enddo
    if ( B_obs_cc_idx(ix) == 0 ) then
      print*,'bufr2odb_aeolus: obs calibration/characterization element :', B_obs_cc(ix) , ' not found '
      call bexit(2)
    endif
  enddo

  rlaser_wavlen            = vals( B_obs_cc_idx(1) )

  rmie_error_quantifier( 1) = vals( B_obs_cc_idx(2)   ) ! triple for Mie 
  rmie_error_quantifier( 2) = vals( B_obs_cc_idx(2)+1 )
  rmie_error_quantifier( 3) = vals( B_obs_cc_idx(2)+2 )

  rray_error_quantifier( 1) = vals( B_obs_cc_idx(2)+4 ) ! quadruple for Rayleigh 
  rray_error_quantifier( 2) = vals( B_obs_cc_idx(2)+5 )
  rray_error_quantifier( 3) = vals( B_obs_cc_idx(2)+6 )
  rray_error_quantifier( 4) = vals( B_obs_cc_idx(2)+7 )

  do iarray=1,NTRIPOD_CORR 
    rtripod_correction( iarray)    = vals( B_obs_cc_idx(3)+(iarray-1) )
  enddo



! Loop receiver channels (Mie, Rayleigh)
! ------------------------
  do ichan=1,NCHANNEL



! 4.0.1 ground wind detection
    start=B_OBS_GWD_START(1) + i_templ_offset

    if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(4) ) then 
      print*,'bufr2odb_aeolus: obs scale ground wind section not found / ichan=', ichan
      call bexit(2)
    endif

! calculate indices
    start=B_OBS_GWD_START(ichan+1) + i_templ_offset + 1
    finish=start + B_OBS_GWD_LENGTH - 1

    B_obs_gwd_idx = 0

    do ix=1,size(B_obs_gwd)
      do iy=start,finish
        if( B_obs_gwd(ix) == kboxr(iy) ) then
          B_obs_gwd_idx(ix)=iy
          exit
        endif
      enddo
      if ( B_obs_gwd_idx(ix) == 0 ) then
        print*,'bufr2odb_aeolus: obs ground wind element :', B_obs_gwd(ix) , &
               '  not found / ichan=', ichan
        call bexit(2)
      endif
    enddo

!   fetch values
    rground_wind(ichan)        = vals( B_obs_gwd_idx(1) )
    rground_wind_weight(ichan) = vals( B_obs_gwd_idx(2) )


! 4.0.2 calibration/characterization

! calculate indices
    start=B_OBS_CC_START(ichan+1) + i_templ_offset
    finish=start + B_OBS_CC_START(3) - B_OBS_CC_START(2) - 1

    B_obs_cc_idx( 4: 13) = 0

    do ix=4,13
      do iy=start,finish
        if( B_obs_cc(ix) == kboxr(iy) ) then
          B_obs_cc_idx(ix)=iy
          exit
        endif
      enddo
      if ( B_obs_cc_idx(ix) == 0 ) then
        print*,'bufr2odb_aeolus: obs calibration/characterizaton element :', B_obs_cc(ix) , &
               '  not found / ichan=', ichan
        call bexit(2)
      endif
    enddo

!   fetch values
    icalibration_valid(ichan)        = vals( B_obs_cc_idx(4) )

    do iarray=1,NFREQUENCY_STEP 
      rfrequency_offset(       ichan, iarray) = vals( B_obs_cc_idx(5) +(iarray-1)*B_OBS_CC_LENGTH )
      rmeas_response(          ichan, iarray) = vals( B_obs_cc_idx(6) +(iarray-1)*B_OBS_CC_LENGTH )
      rmeas_response_err(      ichan, iarray) = vals( B_obs_cc_idx(7) +(iarray-1)*B_OBS_CC_LENGTH )
      rref_pulse_response(     ichan, iarray) = vals( B_obs_cc_idx(8) +(iarray-1)*B_OBS_CC_LENGTH )
      rref_pulse_response_err( ichan, iarray) = vals( B_obs_cc_idx(9) +(iarray-1)*B_OBS_CC_LENGTH )
    enddo

    rmeas_mean_sensitivity(ichan)      = vals( B_obs_cc_idx(10) )
    rmeas_zero_frequency(ichan)        = vals( B_obs_cc_idx(11) )
    rmeas_response_err_stdev(ichan)    = vals( B_obs_cc_idx(12) )
    rref_pulse_mean_sensitivity(ichan) = vals( B_obs_cc_idx(13) )



!   Loop through all levels + upper boundary
!   ------------------------
    do iprof=1,NPROFILE+1


! ----------------------------
! 4.1 calculate indices / obs scale

! 4.1.1 geolocation 

! find section
      start=B_OBS_GEO_START(1) + i_templ_offset

      if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(2) ) then 
        print*,'bufr2odb_aeolus: obs scale geolocation section not found / ichan=', ichan, ' iprof=', iprof
        call bexit(2)
      endif

! fetch channel --> sensor
      start=B_OBS_GEO_START(ichan+1) + i_templ_offset

      if( kboxr(start) /= B_DESC_CHAN ) then 
        print*,'bufr2odb_aeolus: obs scale geolocation channel not found / ichan=', ichan,' iprof=', iprof
        call bexit(2)
      endif
      isensor_value = vals( start )

! calculate indices
      start=B_OBS_GEO_START(ichan+1) + (iprof-1) * B_OBS_GEO_LENGTH + i_templ_offset + 1
      finish=start + B_OBS_GEO_LENGTH - 1

      B_obs_geo_idx(2:size(B_obs_geo)) = 0

      do ix=2,size(B_obs_geo)
        do iy=start,finish
          if( B_obs_geo(ix) == kboxr(iy) ) then
            B_obs_geo_idx(ix)=iy
            exit
          endif
        enddo
        if ( B_obs_geo_idx(ix) == 0 ) then
          print*,'bufr2odb_aeolus: obs geolocation element :', B_obs_geo(ix) , ' not found / ichan=', ichan, ' iprof=', iprof
          call bexit(2)
        endif
      enddo

! fetch data
      ibin_value = vals( B_obs_geo_idx(2) )
      if ( ibin_value /= (iprof - 1) ) then
        print*,'bufr2odb_aeolus: unexpected bin value', ibin_value, ' for ichan=', ichan, ' iprof=', iprof
        call bexit(2)
      endif

      rheight    = vals( B_obs_geo_idx(3) )
      razimuth   = vals( B_obs_geo_idx(4) )



! -----------------------------------------
! exclude top boundary for obs scale tables
      if ( ibin_value >= 1 .and. ibin_value <= NPROFILE ) then


! 4.1.2 wind velocity error estimate

! find section
        start=B_OBS_PCD_START(1) + i_templ_offset

        if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(3) ) then 
          print*,'bufr2odb_aeolus: obs scale product confidence section not found / ichan=', ichan, ' iprof=', iprof
          call bexit(2)
        endif

! calculate indices
        start=B_OBS_PCD_START(ichan+1) + (ibin_value-1) * B_OBS_PCD_LENGTH + i_templ_offset + 1
        finish=start + B_OBS_PCD_LENGTH - 1

        B_obs_pcd_idx = 0

        do ix=1,size(B_obs_pcd)
          do iy=start,finish
            if( B_obs_pcd(ix) == kboxr(iy) ) then
              B_obs_pcd_idx(ix)=iy
              exit
            endif
          enddo
          if ( B_obs_pcd_idx(ix) == 0 ) then
            print*,'bufr2odb_aeolus: obs product confidence element :', B_obs_pcd(ix) , &
                   '  not found / ichan=', ichan, ' iprof=', iprof
            call bexit(2)
          endif
        enddo

! fetch los velocity error
        rlos_error = vals( B_obs_pcd_idx(1) )


! 4.1.3 wind velocity

! find section
        start=B_OBS_WV_START(1) + i_templ_offset

        if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(7) ) then 
          print*,'bufr2odb_aeolus: obs scale wind velocity section not found / ichan=', ichan, ' iprof=', iprof
          call bexit(2)
        endif

! calculate indices
        start=B_OBS_WV_START(ichan+1) + (ibin_value-1) * B_OBS_WV_LENGTH + i_templ_offset + 1
        finish=start + B_OBS_WV_LENGTH - 1

        B_obs_wv_idx = 0

        do ix=1,size(B_obs_wv)
          do iy=start,finish
            if( B_obs_wv(ix) == kboxr(iy) ) then
              B_obs_wv_idx(ix)=iy
              exit
            endif
          enddo
          if ( B_obs_wv_idx(ix) == 0 ) then
            print*,'bufr2odb_aeolus: obs wind velocity element :', B_obs_wv(ix) , &
                   '  not found / ichan=', ichan, ' iprof=', iprof
            call bexit(2)
          endif
        enddo

! fetch los velocity
        rlos   = vals( B_obs_wv_idx(1) )



! ----------------------------
!           5. fill obs scale tables
! ----------------------------

! Loop classification:  L1B los ==> iclass = 0
!     empty entries     L2B los ==> iclass > 0
!     ------------------------
        do iclass=0,NCLASS_2B

! init
          iobs=iobs+1
          sequence_number=sequence_number+1
          entry_number=0


          if ( iclass > 0 ) then
            rlos       = -nvind
            rlos_error = -nvind
            rheight    = -nvind
          endif

! ----------------------------
! 5.1 Create hdr

          hdr(iobs,i_subtype) = ksec1(7)        ! subtype
          hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
          hdr(iobs,i_date)    = idate           ! date
          hdr(iobs,i_time)    = itime           ! time
          hdr(iobs,i_rdbflag) = irval           ! reports flags
          hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
          hdr(iobs,i_sensor)  = isensor_value

          hdr(iobs,i_lat)     = rlat_dem        ! latitude intersection with DEM
          hdr(iobs,i_lon)     = rlon_dem        ! longitude intersection with DEM

          hdr(iobs,i_stalt)          = -nvind    ! station height
          hdr(iobs,i_numlev)         = 1         ! Number of distinct pressure levels

! build primary key
          hdr(iobs,i_seqno )         = sequence_number

! >>>> TODO:
  if ( iclass == 0 .and. iprof == 1 .and. ichan == 1 ) then
    print*,' WARNING - TODO: adopt retrieval_type to generate unique seqno for benchmarking ! '
  endif
! "seqno" primary key which is re-calculated under certain conditions (bench marking)
! we have redundant entries for L2B classificaton, channel, and profile
! therefore we need an index to keep it unique
          retrieval_type   =   iclass        * 10000 &
                             + isensor_value *   100 &
                             + ibin_value    *     1
! keep for now
          hdr(iobs,i_retrtype) = retrieval_type
! Sami will introduce in the future:
!
! --> retrieval_type
!          hdr(iobs,i_subseqno )  = retrieval_type
! <<<< END TODO:

          if(ksec3(3) > 1 ) then
            hdr(iobs,i_subsetno)= i
          else
            hdr(iobs,i_subsetno)= 0
          endif
      
          !hdr(iobs,i_retrtype) = iclass ! L2B classification, do not overwrite new retrtype MPR


! ----------------------------
! 5.2 Create body

          entry_number=entry_number+1

          body(iobs,j_varno)       = g_los
          body(iobs,j_vertco_type) = g_height

          ival=0
          irval=0

          skip=27
          width=2
          call sbyte(irval,ival,skip,width)
          body(iobs,j_rdbflag)     = irval

          body(iobs,j_entryno)     = entry_number

          rheight_above_geoid      = -nvind
          if ( (rheight /= -nvind) .AND. (rgeoid_seprtn /= -nvind) ) then
             rheight_above_geoid   = rheight - rgeoid_seprtn
          endif
          ! Comment (DT): Init for iclass>0 in Sec 5 uses -nvind, not rvind

          body(iobs,j_press)       = rheight_above_geoid
          body(iobs,j_press_rl)    =-nvind

          body(iobs,j_obsvalue)    = rlos

! ----------------------------
! 5.3 Create sat
          sat(iobs,k_satid        ) = isatid
          sat(iobs,k_satinst      )  = isatinst
          
          if ( iclass == 0 ) then  
            sat(iobs,k_azimuth      )  = razimuth   !fill for L1B
          else
            sat(iobs,k_azimuth      )  = 0.0_JPRB   !fill L2B with zero for now
          endif

! ----------------------------
! 5.4. calculate links
! ----------------------------
!    body_count == hdr_count == sat_count == aeolus_hdr_count:
!         total = number_of_subsets * ( NCLASS_2B+1 ) * NCHAN * NPROF
 
          length=NVARIABLE

! hdr --> body
          hdr(iobs,i_body  )=body_offset + (iobs-1)
          hdr(iobs,i_body+1)=length

! hdr --> errstat
          hdr(iobs,i_errstat  )=errstat_offset + (iobs-1)
          hdr(iobs,i_errstat+1)=length

! hdr --> bufr
          hdr(iobs,i_bufr  )=bufr_offset
          hdr(iobs,i_bufr+1)=iword
         
! hdr --> sat
          hdr(iobs,i_sat   )=sat_offset + (iobs-1)
          hdr(iobs,i_sat+1 )=1

! sat --> aeolus_hdr (1 per BRC)
          sat(iobs,k_aeolus_hdr   ) = aeolus_hdr_offset + (i-1)
          sat(iobs,k_aeolus_hdr+1 ) = 1

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
     isensor = hdr(iobs, i_sensor)
     isatid = sat(iobs, k_satid)
!*AF set other MARS keys
   ireportype = -nvind
   igroupid = -nvind
     call map_reportype(igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst)
     hdr(iobs,i_obstype) = iobstype
     hdr(iobs,i_codetype) = icodetype
     hdr(iobs,i_reportype) = ireportype
     hdr(iobs,i_groupid) = igroupid
!*AF     sat(iobs, k_satinst) = isatinst ! WMO satellite instrument
!*AF END 

!       end: loop of classifications
        enddo

!     end: exclude top boundary
      endif

!   end: loop of levels
    enddo

! end: loop of channels
  enddo



! ----------------------------
! 5.5 Create aeolus_hdr
  aeolus_hdr(i,idx_aeolus_hdr%l_hdrflag) = 0

  do iarray=0,7
    aeolus_hdr(i,idx_aeolus_hdr%l_productname_1+iarray ) = transfer(productname( iarray*8+1 : (iarray+1)*8), str_real8)
  enddo

  aeolus_hdr(i,idx_aeolus_hdr%l_geoid_seprtn) = rgeoid_seprtn

  aeolus_hdr(i,idx_aeolus_hdr%l_mie_gwdhls)   = rground_wind(1)
  aeolus_hdr(i,idx_aeolus_hdr%l_mie_gwdhlswt) = rground_wind_weight(1)
  aeolus_hdr(i,idx_aeolus_hdr%l_ray_gwdhls)   = rground_wind(2)
  aeolus_hdr(i,idx_aeolus_hdr%l_ray_gwdhlswt) = rground_wind_weight(2)

  aeolus_hdr(i,idx_aeolus_hdr%l_laser_wavlen)    = rlaser_wavlen


  do iarray=0,2
    aeolus_hdr(i,idx_aeolus_hdr%l_mie_ErrQuant_1+iarray) = rmie_error_quantifier( 1+iarray)
  enddo

  do iarray=0,3
    aeolus_hdr(i,idx_aeolus_hdr%l_ray_ErrQuant_1+iarray) = rray_error_quantifier( 1+iarray)
  enddo

  do iarray=0,NTRIPOD_CORR-1
    aeolus_hdr(i,idx_aeolus_hdr%l_tripod_corrn_1+iarray) = rtripod_correction( 1+iarray)
  enddo

  aeolus_hdr(i,idx_aeolus_hdr%l_mie_calib_valid)    = icalibration_valid(1)

  !-- Note: The following goes into @aeolus_hdr_cal -table, not @aeolus_hdr !!
  do iarray=0,NFREQUENCY_STEP-1
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_calib_stepno) = iarray + 1
  enddo

  !-- Note: The following goes into @aeolus_hdr_cal -table, not @aeolus_hdr !!
  do iarray=0,NFREQUENCY_STEP-1
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_mie_frequency_offset)       = rfrequency_offset(       1, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_mie_meas_response)          = rmeas_response(          1, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_mie_meas_response_err)      = rmeas_response_err(      1, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_mie_ref_pulse_response)     = rref_pulse_response(     1, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_mie_ref_pulse_response_err) = rref_pulse_response_err( 1, 1+iarray)
  enddo

  aeolus_hdr(i,idx_aeolus_hdr%l_mie_msmnsens) = rmeas_mean_sensitivity(1)
  aeolus_hdr(i,idx_aeolus_hdr%l_mie_mszrfreq) = rmeas_zero_frequency(1)
  aeolus_hdr(i,idx_aeolus_hdr%l_mie_msrspesd) = rmeas_response_err_stdev(1)
  aeolus_hdr(i,idx_aeolus_hdr%l_mie_rpmnsens) = rref_pulse_mean_sensitivity(1)

  aeolus_hdr(i,idx_aeolus_hdr%l_ray_calib_valid)    = icalibration_valid(2)

  !-- Note: The following goes into @aeolus_hdr_cal -table, not @aeolus_hdr !!
  do iarray=0,NFREQUENCY_STEP-1
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_ray_frequency_offset)       = rfrequency_offset(       2, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_ray_meas_response)          = rmeas_response(          2, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_ray_meas_response_err)      = rmeas_response_err(      2, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_ray_ref_pulse_response)     = rref_pulse_response(     2, 1+iarray)
    aeolus_hdr_cal(icalib+iarray,idx_aeolus_hdr_cal%l_ray_ref_pulse_response_err) = rref_pulse_response_err( 2, 1+iarray)
  enddo

  aeolus_hdr(i,idx_aeolus_hdr%l_ray_msmnsens) = rmeas_mean_sensitivity(2)
  aeolus_hdr(i,idx_aeolus_hdr%l_ray_mszrfreq) = rmeas_zero_frequency(2)
  aeolus_hdr(i,idx_aeolus_hdr%l_ray_msrspesd) = rmeas_response_err_stdev(2)
  aeolus_hdr(i,idx_aeolus_hdr%l_ray_rpmnsens) = rref_pulse_mean_sensitivity(2)

  !aeolus_hdr(i,idx_aeolus_hdr%l_dem_int_lat) = rlat_dem ! Value already stored as lat@hdr
  !aeolus_hdr(i,idx_aeolus_hdr%l_dem_int_lon) = rlon_dem ! Value already stored as lon@hdr
  aeolus_hdr(i,idx_aeolus_hdr%l_dem_int_alt) = ralt_dem

! --> aeolus_hdr_cal
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_hdr_cal)   = aeolus_hdr_cal_offset + (i-1) * NFREQUENCY_STEP
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_hdr_cal+1) = NFREQUENCY_STEP

! --> aeolus_1b
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_1b)   = aeolus_1b_offset
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_1b+1) = NCHANNEL * (NPROFILE+1) * number_of_measurements

! --> aeolus_auxmet
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_auxmet)   = aeolus_auxmet_offset + (i-1) * number_of_model_level
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_auxmet+1) = number_of_model_level

! --> aeolus_2b
  length = NCHANNEL * ( NCLASS_2B+1 ) * NPROFILE

  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_2b)   = aeolus_2b_offset + (i-1) * length
  aeolus_hdr(i,idx_aeolus_hdr%l_aeolus_2b+1) = length



! ----------------------------
! 5.6 update offset aeolus_1b
!     different subsets might contain different number_of_measurements
!     - the converter for ESA does not allow it
!     - however latest version of BUFR software allows different replication factors
!       for subsets within one BUFR message, so let's be careful
  aeolus_1b_offset = aeolus_1b_offset + NCHANNEL * (NPROFILE+1) * number_of_measurements





! ----------------------------
!           6. process measurement scale
! ----------------------------

! Loop measurements 
! ------------------------
  do imeas=1,number_of_measurements


! 6.0.1 geolocation
    start=B_MEAS_START + B_MEAS_GEO_START(1) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

    if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(2) ) then
      print*,'bufr2odb_aeolus: meas scale geolocation section not found ', &
             ' / imeas = ', imeas, ' ichan=', ichan, ' iprof=', iprof
      print*,'bufr2odb_aeolus: start, kboxr(start), B_DESC_DATA, vals( start ), B_CODE_DATA(2) =', &
                               start, kboxr(start), B_DESC_DATA, vals( start ), B_CODE_DATA(2)
      call bexit(2)
    endif

! fetch values
    B_meas_geo_idx(1) =  start-1
    B_meas_geo_idx(2) =  start+2

    do ix=1,2
      if( kboxr( B_meas_geo_idx(ix) ) /= B_meas_geo(ix)  ) then
        print*,'bufr2odb_aeolus: meas geolocation element not found :', B_meas_geo(ix) , &
               ' / imeas = ', imeas
        call bexit(2)
      endif
    enddo
    imeas_value        = vals( B_meas_geo_idx(1) )

! 6.0.2 product confidence
    start=B_MEAS_START + B_MEAS_PCD_START(1) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

    if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(3) ) then
      print*,'bufr2odb_aeolus: meas scale product confidence section not found ', &
             ' / imeas = ', imeas
      call bexit(2)
    endif


! 6.0.3 measurement data
    start=B_MEAS_START + B_MEAS_MDS_START(1) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

    if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(5) ) then
      print*,'bufr2odb_aeolus: meas scale measurement data section not found ', &
             ' / imeas = ', imeas
      call bexit(2)
    endif

! fetch values
! Mie reference pulse spectrometer data
    start=B_MEAS_START + B_MEAS_MDS_START(2) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

    do iarray=1,NSPECTROMETER 
      iy = start + (iarray)

      if( kboxr( iy ) /= B_meas_mds(1)  ) then
        print*,'bufr2odb_aeolus: meas Mie measurement data element not found :', B_meas_mds(1) , &
               ' / imeas = ', imeas
        call bexit(2)
      endif

      rmie_ref_pulse(iarray) = vals( iy ) 
    enddo

! Ray A
    start=B_MEAS_START + B_MEAS_MDS_START(3) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset
    iy = start + 1 

    if( kboxr( iy ) /= B_meas_mds(1)  ) then
      print*,'bufr2odb_aeolus: meas Ray A measurement data element not found :', B_meas_mds(1) , &
             ' / imeas = ', imeas
      call bexit(2)
    endif
    rray_a_ref_pulse = vals( iy ) 

! Ray B
    start=B_MEAS_START + B_MEAS_MDS_START(4) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset
    iy = start + 1 

    if( kboxr( iy ) /= B_meas_mds(1)  ) then
      print*,'bufr2odb_aeolus: meas Ray B measurement data element not found :', B_meas_mds(1) , &
             ' / imeas = ', imeas
      call bexit(2)
    endif
    rray_b_ref_pulse = vals( iy ) 

! Mie atmospheric-measurement spectrometer data is done as "6.1.3 measurement data" because
! it loops over vertical levels (range bins, index iprof)

! 6.0.4 useful data
    start=B_MEAS_START + B_MEAS_US_START(1) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

    if( kboxr(start) /= B_DESC_DATA .or. vals( start ) /= B_CODE_DATA(6) ) then
      print*,'bufr2odb_aeolus: meas scale useful signal section not found ', &
             ' / imeas = ', imeas
      print*,'bufr2odb_aeolus: start, kboxr(start), B_DESC_DATA, vals( start ), B_CODE_DATA(6) =', &
                               start, kboxr(start), B_DESC_DATA, vals( start ), B_CODE_DATA(6)
      call bexit(2)
    endif



!   Loop receiver channels (Mie, Rayleigh)
!   ------------------------
    do ichan=1,NCHANNEL


!     Loop through all levels + upper boundary
!     ------------------------
      do iprof=1,NPROFILE+1


! ----------------------------
! 6.1 calculate indices / meas scale

! 6.1.1 geolocation
! fetch channel --> sensor
        start=B_MEAS_START + B_MEAS_GEO_START(ichan+1) + (imeas-1) * B_MEAS_LENGTH + i_templ_offset

        if( kboxr(start) /= B_DESC_CHAN .or. vals( start ) /= B_CODE_CHAN(ichan) ) then 
          print*,'bufr2odb_aeolus: meas scale geolocation channel not found ', &
                 ' / imeas = ', imeas, ' ichan=', ichan, ' iprof=', iprof
          call bexit(2)
        endif
        isensor_value = vals( start )

! calculate indices
        start=B_MEAS_START + B_MEAS_GEO_START(ichan+1) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_GEO_LENGTH + i_templ_offset + 1
        finish=start + B_MEAS_GEO_LENGTH - 1

        B_meas_geo_idx( 3:size(B_meas_geo) ) = 0

        do ix=3,size(B_meas_geo)
          do iy=start,finish
            if( B_meas_geo(ix) == kboxr(iy) ) then
              B_meas_geo_idx(ix)=iy
              exit
            endif
          enddo
          if ( B_meas_geo_idx(ix) == 0 ) then
            print*,'bufr2odb_aeolus: meas geolocation element not found :', B_meas_geo(ix) , &
                   ' / imeas = ', imeas, ' ichan=', ichan, ' iprof=', iprof
            call bexit(2)
          endif
        enddo

! 6.1.2 product confidence
        if ( ichan == 1 ) then ! channel independant 

!   fetch scattering_ratio 
          start=B_MEAS_START + B_MEAS_PCD_START(5) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_PCD_LENGTH + i_templ_offset

          B_meas_pcd_idx(1) =  start

          do ix=1,1
            if( kboxr( B_meas_pcd_idx(ix) ) /= B_meas_pcd(ix)  ) then
              print*,'bufr2odb_aeolus: meas product confidence element Scattering_Ratio_Mie not found :', B_meas_pcd(ix) , &
                     ' / imeas = ', imeas, ' iprof=', iprof
              call bexit(2)
            endif
          enddo
    
        endif

!   fetch SNR (Mie or RayA+RayB)
        rmie_snr  = -nvind
        rraya_snr = -nvind
        rrayb_snr = -nvind

        if ( ichan == 1 ) then ! Mie

          ! Mie SNR

          start=B_MEAS_START + B_MEAS_PCD_START(2) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_PCD_LENGTH + i_templ_offset

          iy = start + 2

          if( kboxr( iy ) /= B_meas_pcd(2)  ) then
            print*,'bufr2odb_aeolus: meas Mie SNR element not found :', B_meas_pcd(2) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rmie_snr = vals( iy ) ! TODO: undo dB at some stage

        elseif  ( ichan == 2 ) then ! Rayleigh

          ! rayleigh a SNR

          start=B_MEAS_START + B_MEAS_PCD_START(3) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_PCD_LENGTH + i_templ_offset

          iy = start + 2

          if( kboxr( iy ) /= B_meas_pcd(3)  ) then
            print*,'bufr2odb_aeolus: meas Ray A SNR element not found :', B_meas_pcd(3) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rraya_snr = vals( iy )  ! TODO: undo dB at some stage

          ! rayleigh b SNR

          start=B_MEAS_START + B_MEAS_PCD_START(4) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_PCD_LENGTH + i_templ_offset

          iy = start + 2

          if( kboxr( iy ) /= B_meas_pcd(4)  ) then
            print*,'bufr2odb_aeolus: meas Ray B SNR not found :', B_meas_pcd(4) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rrayb_snr = vals( iy )  ! TODO: undo dB at some stage

        endif

! 6.1.3 measurement data
        rmie_data(:) = -nvind

        if ( ichan == 1 ) then ! Mie only

!   fetch measurement data
          start=B_MEAS_START + B_MEAS_MDS_START(5) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_MDS_LENGTH + i_templ_offset + 2

          do iarray=1,NSPECTROMETER 
            iy = start + (iarray-1)

            if( kboxr( iy ) /= B_meas_mds(2)  ) then
              print*,'bufr2odb_aeolus: meas Mie measurement data element not found :', B_meas_mds(2) , &
                     ' / imeas = ', imeas, ' iprof=', iprof
              call bexit(2)
            endif

            rmie_data(iarray) = vals( iy ) 
          enddo

        endif

! 6.1.4  useful signal
        rmie_useful_signal   = -nvind
        rray_a_useful_signal = -nvind
        rray_b_useful_signal = -nvind

        if ( ichan == 1 ) then ! Mie

          start=B_MEAS_START + B_MEAS_US_START(2) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_US_LENGTH_MIE + i_templ_offset

          iy = start + 3

          if( kboxr( iy ) /= B_meas_us(1)  ) then
            print*,'bufr2odb_aeolus: meas Mie useful signal element not found :', B_meas_us(1) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rmie_useful_signal = vals( iy ) 

        elseif  ( ichan == 2 ) then ! Rayleigh

          start=B_MEAS_START + B_MEAS_US_START(3) + (imeas-1) * B_MEAS_LENGTH + (iprof-1) * B_MEAS_US_LENGTH_RAY + i_templ_offset

! rayleigh a
          iy = start + 4

          if( kboxr( iy ) /= B_meas_us(1)  ) then
            print*,'bufr2odb_aeolus: meas Ray A useful signal element not found :', B_meas_us(1) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rray_a_useful_signal = vals( iy ) 

! rayleigh b
          iy = start + 6

          if( kboxr( iy ) /= B_meas_us(1)  ) then
            print*,'bufr2odb_aeolus: meas Ray B useful signal element not found :', B_meas_us(1) , &
                   ' / imeas = ', imeas, ' iprof=', iprof
            call bexit(2)
          endif
          rray_b_useful_signal = vals( iy ) 

        endif

! 6.1.5 to 6.1.8  Not used

! 6.1.9  Select which reference pulse values to write
        rmie_ref_pulse_to_write(:)  = -nvind
        rray_a_ref_pulse_to_write   = -nvind
        rray_b_ref_pulse_to_write   = -nvind

        if ( vals( B_meas_geo_idx(3) ) == 0 ) then
          ! aeolus_bin1b is zero so write reference pulse data

          if ( ichan == 1 ) then ! Mie
            !do iarray=0,NSPECTROMETER-1
            !  rmie_ref_pulse_to_write(1+iarray) = rmie_ref_pulse(1+iarray)
            !enddo
            rmie_ref_pulse_to_write(:)  = rmie_ref_pulse(:)
          elseif  ( ichan == 2 ) then ! Rayleigh
            rray_a_ref_pulse_to_write   = rray_a_ref_pulse
            rray_b_ref_pulse_to_write   = rray_b_ref_pulse
          endif

        endif



! ----------------------------
! 6.2 Fill aeolus_1b

        iaeolus_1b = iaeolus_1b+1

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_azimuth)      = razimuth   ! keep from obs geolocation

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_channel)      = isensor_value

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_aeolus_meas)  = imeas_value

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_aeolus_bin1b) = vals( B_meas_geo_idx(3) )
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_lat)          = vals( B_meas_geo_idx(4) )
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_lon)          = vals( B_meas_geo_idx(5) )
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_altitude)     = vals( B_meas_geo_idx(6) )

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_aocs_los_velocity)  = vals( B_meas_geo_idx(2) )

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_scattering_ratio)   = vals( B_meas_pcd_idx(1) )

        do iarray=0,NSPECTROMETER-1
          aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_mie_ref_pulse_1+iarray) = rmie_ref_pulse_to_write(1+iarray)
        enddo

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_ray_a_ref_pulse)          = rray_a_ref_pulse_to_write
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_ray_b_ref_pulse)          = rray_b_ref_pulse_to_write

        do iarray=0,NSPECTROMETER-1
          aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_mie_meas_data_1+iarray) = rmie_data(1+iarray)
        enddo

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_mie_useful_signal)        = rmie_useful_signal
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_ray_a_useful_signal)      = rray_a_useful_signal
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_ray_b_useful_signal)      = rray_b_useful_signal

        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_mie_snr)                  = rmie_snr
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_raya_snr)                 = rraya_snr
        aeolus_1b(iaeolus_1b,idx_aeolus_1b%m_rayb_snr)                 = rrayb_snr

!     end: loop of levels
      enddo

!   end: loop of channels
    enddo

! end: loop of measurements
  enddo



! ----------------------------
!           7.   create dummy entries
! ----------------------------

! ----------------------------
! 7.1 orbit prediction

! Loop through model levels including surface (=0)
! ------------------------
  do iprof=0,number_of_model_level-1

        iaeolus_auxmet = iaeolus_auxmet+1

        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_lat)  = rlat_dem
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_lon)  = rlon_dem
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_lev)  = iprof

        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_ptop)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_pnom)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_ztop)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_znom)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_u)       = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_v)       = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_t)       = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_rh)      = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_q)       = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_cc)      = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_clwc)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_ciwc)    = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_error_t) = -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_error_rh)= -nvind
        aeolus_auxmet(iaeolus_auxmet,idx_aeolus_auxmet%m_error_p) = -nvind

! end: loop of levels
  enddo


! ----------------------------
! 7.2 L2B processor results

! Loop receiver channels (Mie, Rayleigh)
! ------------------------
  do ichan=1,NCHANNEL

!   Loop through all levels including top boundary
!   ------------------------
    do iprof=1,NPROFILE

! Loop classification:  L1B los ==> iclass = 0
!     empty entries     L2B los ==> iclass > 0
!     ------------------------
        do iclass=0,NCLASS_2B

          iaeolus_2b = iaeolus_2b+1

          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_channel)            = B_CODE_CHAN(ichan)
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_bin2b)              = iprof 
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_hlos_method)        = iclass

          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_azimuth)            = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_cog_lat)            = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_cog_lon)            = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_cog_zbase)          = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_cog_ztop)           = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_hlos)               = -nvind
          aeolus_2b(iaeolus_2b,idx_aeolus_2b%m_hlos_err)           = -nvind

!       end: loop of classifications
        enddo

!   end: loop of levels
    enddo

! end: loop of channels
  enddo

  icalib = icalib + NFREQUENCY_STEP

! ----------------------------
! end: loop of subsets
enddo



! ----------------------------
!           8.   Fill in bufr message
! ----------------------------
do iii=1,iword
  ibufr=ibufr+1
  bufr(ibufr,1)=kbuff(iii)
enddo



! ----------------------------
!           9.  Write data into ODB
! ----------------------------

! hdr
where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
  hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
ENDWHERE

do i=1, nrows_hdr
  if (hdr(i, i_lat) < -90.0 .or. hdr(i, i_lat) > 90.0) then
    Lwrong_report=.true.
    write(0,*) 'WARNING ***: some latitudes are incorrect - iobs = ', i
  endif
  if (hdr(i, i_lon) < -180.0 .or. hdr(i, i_lon) > 180.0) then
    Lwrong_report=.true.
    write(0,*) 'WARNING ***: some longitudes are incorrect - iobs = ', i
  endif
enddo

if (Lwrong_report) then
  write(0,*) ' WARNING ********** Wrong report found in BUFR file: data will not be written to ODB!!! '
  deallocate(hdr)
  deallocate(errstat)
  deallocate(body)
  deallocate(bufr)
  deallocate(sat)
  deallocate(aeolus_hdr)
  deallocate(aeolus_hdr_cal)
  deallocate(aeolus_1b)
  deallocate(aeolus_auxmet)
  deallocate(aeolus_2b)
else
  rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
  deallocate(hdr)

! body
  where (body(1:nrows_body,1:ncols_body) == rvind)
    body(1:nrows_body,1:ncols_body)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
  deallocate(body)

  where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
    errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
  deallocate(errstat)

! bufr
  rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
  deallocate(bufr)

! sat
  where( sat(1:nrows_sat,1:ncols_sat) == rvind)
    sat(1:nrows_sat,1:ncols_sat)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
  deallocate(sat)

! aeolus_hdr
  where( aeolus_hdr(1:nrows_aeolus_hdr,1:ncols_aeolus_hdr) == rvind)
    aeolus_hdr(1:nrows_aeolus_hdr,1:ncols_aeolus_hdr)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@aeolus_hdr', aeolus_hdr, nrows_aeolus_hdr, poolno=pool_number)
  deallocate(aeolus_hdr)

! aeolus_hdr_cal
  where( aeolus_hdr_cal(1:nrows_aeolus_hdr_cal,1:ncols_aeolus_hdr_cal) == rvind)
    aeolus_hdr_cal(1:nrows_aeolus_hdr_cal,1:ncols_aeolus_hdr_cal)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@aeolus_hdr_cal', aeolus_hdr_cal, nrows_aeolus_hdr_cal, poolno=pool_number)
  deallocate(aeolus_hdr_cal)

! aeolus_1b
!            - we allowed maximum before, now keep only actual data
  nrows_aeolus_1b = iaeolus_1b
  where( aeolus_1b(1:nrows_aeolus_1b,1:ncols_aeolus_1b) == rvind)
    aeolus_1b(1:nrows_aeolus_1b,1:ncols_aeolus_1b)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@aeolus_1b', aeolus_1b, nrows_aeolus_1b, poolno=pool_number)
  deallocate(aeolus_1b)

! aeolus_auxmet
  nrows_aeolus_auxmet = iaeolus_auxmet
  where( aeolus_auxmet(1:nrows_aeolus_auxmet,1:ncols_aeolus_auxmet) == rvind)
    aeolus_auxmet(1:nrows_aeolus_auxmet,1:ncols_aeolus_auxmet)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@aeolus_auxmet', aeolus_auxmet, nrows_aeolus_auxmet, poolno=pool_number)
  deallocate(aeolus_auxmet)

! aeolus_2b
  nrows_aeolus_2b = iaeolus_2b
  where( aeolus_2b(1:nrows_aeolus_2b,1:ncols_aeolus_2b) == rvind)
    aeolus_2b(1:nrows_aeolus_2b,1:ncols_aeolus_2b)=-nvind
  ENDWHERE
  rc = ODB_put(h, '@aeolus_2b', aeolus_2b, nrows_aeolus_2b, poolno=pool_number)
  deallocate(aeolus_2b)
endif

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_AEOLUS',1,ZHOOK_HANDLE)



end subroutine bufr2odb_aeolus
