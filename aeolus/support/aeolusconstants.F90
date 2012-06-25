MODULE AeolusConstants
  !  #[ Documentation
  !---------------------------------------------------
  !    This module introduces some constants used by the AEOLUS L2B processor
  !
  !    Written by: Paul Poli, METEO FRANCE,  10-Jun-2005
  !
  !    Modifications:
  !    01-Sep-2005 J. de Kloe  Added software_version
  !    12-Sep-2005 D. Tan      Software_version reduced to 0.1
  !    28-Feb-2006 D. Tan      Software_version 0.2
  !    03-Apr-2006 J. de Kloe  added software_ProcName 
  !    27-Apr-2006 J. de Kloe  added software_ExecutableName 
  !    04-May-2006 D. Tan      Software_version 01.00
  !    12-May-2006 D. Tan      Null use of ParKind1 module
  !    22-May-2006 D. Tan      Software_version 01.10
  !    07-Dec-2006 D. Tan      Software_version 01.20
  !    28-Mar-2007 D. Tan      Software_version 01.30
  !    05-Jun-2007 D. Tan      Software_version 01.31
  !    15-Jun-2007 J. de Kloe  disabled some unused items, and added some
  !                            integer items defining the Aeolus (max) values
  !                            for Num_Meas/Num_Obs/Num_RangeBins
  !    05-Nov-2007 J. de Kloe  added IODD version string parameters
  !    13-Dec-2007 D. Tan      Software_version 01.32
  !    21-Jan-2008 J. de Kloe  incremented L1B IODD version
  !    21-Feb-2008 J. de Kloe  again incremented L1B IODD version
  !                            and made old version number available as well
  !    22-Feb-2008 D. Tan      RBC IODD version 01.20 (not 01.02), Ref_Doc strings.
  !    26-Feb-2008 D. Tan      Software_version 01.33
  !    25-Sep-2008 J. de Kloe  adapted to L1B v1.11
  !    29-Sep-2008 J. de Kloe  moved RBC table settings to a new module in
  !                            RayleighBrillouinProcessing/rbc_table_dimensions.F90
  !    07-Nov-2008 J. de Kloe  updated to Dorits L1B product version 5.00
  !    17-Nov-2008 J. de Kloe  adapted to L1B v1.12
  !    16-Dec-2008 D. Tan      Software_version 01.40, IODD 01.40
  !    26-Jan-2008 J. de Kloe  updated to Dorits L1B product versions 5.01/2
  !    30-Apr-2009 D. Tan      Software_version 01.41, IODD remains 01.40
  !    13-Jul-2009 J. de Kloe  updated to Dorits L1B product versions 5.03/4
  !    25-Jan-2010 D. Tan      L2B/C IODD 01.50, Software_version remains 01.41
  !    23-Mar-2010 J. de Kloe  added signal_unused_file string parameter
  !    12-Apr-2010 D. Tan      Software_version 01.50
  !    08-Jul-2010 J. de Kloe  changed value of signal_unused_file
  !    16-Nov-2010 J. de Kloe  updated to Dorits L1B product versions 5.05/6
  !    04-Jan-2011 J. de Kloe  updated to Dorits L1B product version 5.07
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
  character(len=*), parameter :: software_version  = "01.50"
  ! the next name is used/reported by the Logging module
  character(len=*), parameter :: software_ProcName = "L2BP"
  ! the name that will be used to refer to the main executable program 
  ! of the L2BP by the ThinLayer 
  character(len=*), parameter :: software_TaskName = "IPF2B_L1B_L2B"

  ! allow old L1B iodd versions for compatibility reasons          ! issue date
  ! versions before 1.08 did not use any namespace
  !                                        softw_version .. IODD_version
  character(len=*), parameter :: iodd_version_L1B_N_1_08 = "03.04" ! 20070412
  character(len=*), parameter :: iodd_version_L1B_N_1_09 = "03.05" ! 2007....
  character(len=*), parameter :: iodd_version_L1B_N_1_10 = "03.05" ! 20080218
  character(len=*), parameter :: iodd_version_L1B_N_1_11 = "03.06" ! 20080825
  character(len=*), parameter :: iodd_version_L1B_N_1_12 = "03.06" ! 20081104

  ! Dorits modified file formats
  !                                        softw_version .. IODD_version
  character(len=*), parameter :: iodd_version_L1B_N_5_00 = "03.06" ! 20081031
  character(len=*), parameter :: iodd_version_L1B_N_5_01 = "05.01" ! 20081202
  character(len=*), parameter :: iodd_version_L1B_N_5_02 = "03.07" ! 20090120
  character(len=*), parameter :: iodd_version_L1B_N_5_03 = "03.07" ! 20090120
  character(len=*), parameter :: iodd_version_L1B_N_5_04 = "03.09" ! 20090619
  character(len=*), parameter :: iodd_version_L1B_N_5_05 = "03.09" ! 20090619
  character(len=*), parameter :: iodd_version_L1B_N_5_06 = "03.11" ! 20101015
  character(len=*), parameter :: iodd_version_L1B_N_5_07 = "03.12" ! 20101220

  ! define IODD version numbers used by the current software version;
  ! these are used to identify the fileformat of input files (L1B especially)
  ! and are used to construct the namespace strings, which we
  ! have to use in the root-tag of our xml output files         ! issue date
  character(len=*), parameter :: iodd_version_L1B_N   = iodd_version_L1B_N_5_07
  character(len=*), parameter :: iodd_version_L2B_N   = "01.50" ! TODO 2010mmdd
  character(len=*), parameter :: iodd_version_L2C_N   = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_AuxMet  = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_AuxRBC  = "01.20" ! 20070615
  character(len=*), parameter :: iodd_version_AuxClim = iodd_version_L2B_N
  character(len=*), parameter :: iodd_version_L2A_N   = "01.03" ! 20070117
  character(len=*), parameter :: iodd_version_AuxCal  = iodd_version_L2A_N
  character(len=*), parameter :: iodd_version_AuxPar  = iodd_version_L2B_N

  ! Strings for the Ref_Doc tag
  character(len=*), parameter :: Ref_Doc_Root_L2BC = "L2B/L2C IODD Iss. "
  character(len=*), parameter :: Ref_Doc_Root_RBC  = "RBC IODD Iss. "

  character(len=*), parameter :: Ref_Doc_L2BC   = Ref_Doc_Root_L2BC//iodd_version_L2B_N
  character(len=*), parameter :: Ref_Doc_AuxMet = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxCLM = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxPar = Ref_Doc_L2BC
  character(len=*), parameter :: Ref_Doc_AuxRBC = Ref_Doc_Root_RBC//iodd_version_AuxRBC

  ! a string to be copied into the filename field of the reference 
  ! DataSetDescriptors, in case the referred file was not actually
  ! used by any of the L2BP processing algorithms
  ! As agreed with C. Caspar, see his email of 27-May-2010
  ! titled: "AI18.1 from L2B PM #18"
  character(len=*), parameter :: signal_unused_file = "NOT USED"

  ! define maximum values for number of range gates, measurements
  ! and observations to be used to setup the L2B datastructures
  integer(i2_), parameter :: N_range_gates      = 24 ! current used nr of gates
  integer(i2_), parameter :: N_Meas_Max         = 67 ! max. nr. of meas.
  integer(i2_), parameter :: N_Obs_Max_Mie      = 2  ! max. nr. of obs. Mie
  integer(i2_), parameter :: N_Obs_Max_Rayleigh = 2  ! max. nr. of obs. Rayl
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
  !---------------------------------------------------
END Module AeolusConstants
