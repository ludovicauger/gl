MODULE AeolusConstants
  !  #[ Documentation
  !---------------------------------------------------
  ! This module introduces some constants used by the AEOLUS L2B processor
  !
  ! Written by: Paul Poli, METEO FRANCE,  10-Jun-2005
  !
  ! Modifications:
  ! 01-Sep-2005 J. de Kloe  Added software_version
  ! 12-Sep-2005 D. Tan      Software_version reduced to 0.1
  ! 28-Feb-2006 D. Tan      Software_version 0.2
  ! 03-Apr-2006 J. de Kloe  added software_ProcName 
  ! 27-Apr-2006 J. de Kloe  added software_ExecutableName 
  ! 04-May-2006 D. Tan      Software_version 01.00
  ! 12-May-2006 D. Tan      Null use of ParKind1 module
  ! 22-May-2006 D. Tan      Software_version 01.10
  ! 07-Dec-2006 D. Tan      Software_version 01.20
  ! 28-Mar-2007 D. Tan      Software_version 01.30
  ! 05-Jun-2007 D. Tan      Software_version 01.31
  ! 15-Jun-2007 J. de Kloe  disabled some unused items, and added some
  !                         integer items defining the Aeolus (max) values
  !                         for Num_Meas/Num_Obs/Num_RangeBins
  ! 05-Nov-2007 J. de Kloe  added IODD version string parameters
  ! 13-Dec-2007 D. Tan      Software_version 01.32
  ! 21-Jan-2008 J. de Kloe  incremented L1B IODD version
  ! 21-Feb-2008 J. de Kloe  again incremented L1B IODD version
  !                         and made old version number available as well
  ! 22-Feb-2008 D. Tan      RBC IODD version 01.20 (not 01.02),
  !                         Ref_Doc strings.
  ! 26-Feb-2008 D. Tan      Software_version 01.33
  ! 25-Sep-2008 J. de Kloe  adapted to L1B v1.11
  ! 29-Sep-2008 J. de Kloe  moved RBC table settings to a new module in
  !                         RayleighBrillouinProcessing/
  !                         rbc_table_dimensions.F90
  ! 07-Nov-2008 J. de Kloe  updated to Dorits L1B product version 5.00
  ! 17-Nov-2008 J. de Kloe  adapted to L1B v1.12
  ! 16-Dec-2008 D. Tan      Software_version 01.40, IODD 01.40
  ! 26-Jan-2008 J. de Kloe  updated to Dorits L1B product versions 5.01/2
  ! 30-Apr-2009 D. Tan      Software_version 01.41, IODD remains 01.40
  ! 13-Jul-2009 J. de Kloe  updated to Dorits L1B product versions 5.03/4
  ! 25-Jan-2010 D. Tan      L2B/C IODD 01.50, Software_version remains 01.41
  ! 23-Mar-2010 J. de Kloe  added signal_unused_file string parameter
  ! 12-Apr-2010 D. Tan      Software_version 01.50
  ! 08-Jul-2010 J. de Kloe  changed value of signal_unused_file
  ! 16-Nov-2010 J. de Kloe  updated to Dorits L1B product versions 5.05/6
  ! 04-Jan-2011 J. de Kloe  updated to Dorits L1B product version 5.07
  ! 06-Apr-2011 J. de Kloe  added Ref_Doc_L1B definition
  ! 22-Jun-2011 J. de Kloe  rename software_taskname to 
  !                         software_TaskName_L2BP and add a new constant
  !                         named software_TaskName_SBRC
  ! 06-Jul-2011 J. de Kloe  remove outdated file/IODD versions
  ! 07-Jul-2011 J. de Kloe  add some constants for the AuxCal file
  ! 31-Aug-2011 J. de Kloe  move software to version 2.00
  ! 02-Nov-2011 J. de Kloe  add 2 channel parameters
  ! 03-Nov-2011 J. de Kloe  new L1B IODD version for L1B v6.00
  ! 25-Nov-2011 J. de Kloe  added Undefined_Channel parameter 
  !                         and disable N_Meas_Max_L1B
  ! 20-Mar-2012 J. de Kloe  phase out N_Obs_Max_Mie/N_Obs_Max_Rayleigh
  !                         and add ENDGRP parameters and ENDGRP_to_text()
  ! 19-Apr-2012 J. de Kloe  fix a small typo
  !
  !---------------------------------------------------
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: r8_, i2_
  !  #]
  !  #[ global constants
  IMPLICIT NONE

! TODO:
! remove the real physical constants like c and kb from this file
! and move them to a module named PhysicsConstants.F90.  JK. 27-04-2006

! REMARK: I remember having read a requirement that says that we
!         should read all these constants from an inputfile
!         but I don't remember exactly where this is stated.
! TODO: check if this is true. JK. 27-04-2006

  ! Software version for the L2BP.
  ! This version is used to fill the version field in the Fixed Header
  ! when writing ee_cfi formatted output files, like the L2B 
  ! or the Aux. Met. Data output files
  character(len=*), parameter :: software_version  = "02.00"
  ! the next name is used/reported by the Logging module
  character(len=*), parameter :: software_ProcName = "L2BP"
  ! the name that will be used to refer to the main executable program 
  ! of the L2BP by the ThinLayer 
  character(len=*), parameter :: software_TaskName_L2BP = "IPF2B_L1B_L2B"
  character(len=*), parameter :: software_TaskName_SBRC = "IPF2B_L1BSL1B"

  ! define IODD version numbers used by the current software version;
  ! these are used to identify the fileformat of input files (L1B especially)
  ! and are used to construct the namespace strings, which we
  ! have to use in the root-tag of our xml output files         ! issue date
  character(len=*), parameter :: iodd_version_L1B_N   = "04.00" ! 20111028
  character(len=*), parameter :: iodd_version_L2B_N   = "01.50" ! TODO 2010mmdd
  character(len=*), parameter :: iodd_version_L2C_N   = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_L2S_N   = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_AuxMet  = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_AuxRBC  = "01.20" ! 20070615
  character(len=*), parameter :: iodd_version_AuxClim = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_L2A_N   = "02.05" ! ??
  ! note that the newest L2A IODD that I have seen is v2.4 dd.31-1-2009
  character(len=*), parameter :: iodd_version_AuxCal  = iodd_version_L2A_N
  character(len=*), parameter :: iodd_version_AuxPar  = iodd_version_L2B_N

  ! Strings for the Ref_Doc tag
  character(len=*), parameter :: Ref_Doc_Root_L1B  = "L1B IODD Iss. "
  character(len=*), parameter :: Ref_Doc_Root_L2BC = "L2B/L2C IODD Iss. "
  character(len=*), parameter :: Ref_Doc_Root_L2A  = "L2A IODD Iss. "
  character(len=*), parameter :: Ref_Doc_Root_RBC  = "RBC IODD Iss. "

  character(len=*), parameter :: Ref_Doc_L1B    = Ref_Doc_Root_L1B//iodd_version_L1B_N
  character(len=*), parameter :: Ref_Doc_L2BC   = Ref_Doc_Root_L2BC//iodd_version_L2B_N
  character(len=*), parameter :: Ref_Doc_AuxMet = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxCLM = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxCal = Ref_Doc_Root_L2A//iodd_version_L2A_N
  character(len=*), parameter :: Ref_Doc_AuxPar = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxRBC = Ref_Doc_Root_RBC//iodd_version_AuxRBC

  ! a string to be copied into the filename field of the reference 
  ! DataSetDescriptors, in case the referred file was not actually
  ! used by any of the L2BP processing algorithms
  ! As agreed with C. Caspar, see his email of 27-May-2010
  ! titled: "AI18.1 from L2B PM #18"
  character(len=*), parameter :: signal_unused_file = "NOT USED"

  ! define constants to enable choosing between the 2 channels
  integer, parameter :: Undefined_Channel = 0 ! for initialisation purposes
  integer, parameter :: Mie_Channel       = 1
  integer, parameter :: Rayleigh_Channel  = 2
  ! TODO: this replaces the now obsolete definitions in
  !       L1B_SuperBRC_creation/BrcGrouping.F90
  !       BUFR_file_handling/bufr_l2b_geoloc.F90
  !       so replaces the definitions in these 2 modules
  !       with imports of the 2 parameters defined here.

  ! values used to indicate why a group was ended
  ! these have been moved here to allow usage from both the working_data and
  ! the brcgrouping module, without introducing circular dependencies
  integer, parameter :: ENDGRP_no_end_reached_yet  = 0 
  integer, parameter :: ENDGRP_Rangebin_Misaligned = 1
  integer, parameter :: ENDGRP_datagap_too_large   = 2
  integer, parameter :: ENDGRP_BRC_end_reached     = 3 ! only for classic mode
  integer, parameter :: ENDGRP_LATLON_missing      = 4
  integer, parameter :: ENDGRP_hor_acc_length      = 5
  integer, parameter :: ENDGRP_end_of_L1B_file     = 6
  integer, parameter :: ENDGRP_undefined           = 99 ! for init only

  ! define maximum values for number of range gates, measurements
  ! and observations to be used to setup the L2B datastructures
  integer(i2_), parameter :: N_range_gates      = 24 ! current used nr of gates

  ! never used
  !integer(i2_), parameter :: N_Meas_Max_L1B     = 30 ! max. nr. of meas.
  ! N_Meas_Max is no longer applicable to L2B, 
  ! thanks to the new grouping scheme, and all arrays and strings previously
  ! dimensioned with N_Meas_Max should now be allocated on the fly using 
  ! the value N_Meas_Actual. Therefore it has been renamed to make
  ! explicit that this limitation is only for L1B from now on.

  ! these 2 have been phased out now:
  !integer(i2_), parameter :: N_Obs_Max_Mie      = 2  ! max. nr. of obs. Mie
  !integer(i2_), parameter :: N_Obs_Max_Rayleigh = 2  ! max. nr. of obs. Rayl
  ! NOTE: the i2_ integer type corresponds to the IntAuc type used in the 
  ! rest of the software. We should not use IntAuc here since this is defined
  ! in ee_cfi_datatypes in directory and that would give a circular dependency
  ! between the support and DataStructures directories, which cannot
  ! easily be compiled.

  ! NOTE2: besides the cloud/no_cloud classification
  ! the measurements may also be split in 2 sets if there
  ! is for example a strong wind shear (or other phenomenon that 
  ! would justify it). So multiple observations with the same
  ! observation type are possible. Therefore nr_of_obs_types
  ! is not identical to the max nr. of allowed observations!

  real(r8_), parameter :: pi=3.14159265358979323846264338328_r8_
  real(r8_), parameter :: lambda=355e-9_r8_      ! Laser wavelength [m]
  real(r8_)            :: kwvn=2._r8_*pi/lambda  ! Laser wavenumber [m^-1]
  real(r8_), parameter :: kb=1.3806503e-23_r8_   ! Boltzmann constant [J/K]
  real(r8_), parameter :: M=28.86e-3_r8_/6.022e23_r8_ 
                          ! Mass of an air molecule [kg]
  real(r8_), parameter :: c=299792458._r8_ ! speed of light
  !  #]
contains
  !---------------------------------------------------
  function ENDGRP_to_text(endgrp) result(text)
    !  #[ convert the ENDGRP code to human readable text
    integer, intent(in) :: endgrp ! input
    character(len=256)  :: text   ! output

    text(:) = ' '
    select case(endgrp)
    case(ENDGRP_no_end_reached_yet)
       text = "ENDGRP_no_end_reached_yet"
    case(ENDGRP_Rangebin_Misaligned)
       text = "ENDGRP_Rangebin_Misaligned"
    case(ENDGRP_datagap_too_large)
       text = "ENDGRP_datagap_too_large"
    case(ENDGRP_BRC_end_reached)
       text = "ENDGRP_BRC_end_reached"
    case(ENDGRP_LATLON_missing)
       text = "ENDGRP_LATLON_missing"
    case(ENDGRP_hor_acc_length)
       text = "ENDGRP_hor_acc_length"
    case(ENDGRP_end_of_L1B_file)
       text = "ENDGRP_end_of_L1B_file"
    case(ENDGRP_undefined)
       text = "ENDGRP_undefined"
    case default
       text = "[unknown code!]"
    end select

  end function ENDGRP_to_text
    !  #]
  !---------------------------------------------------
END Module AeolusConstants
