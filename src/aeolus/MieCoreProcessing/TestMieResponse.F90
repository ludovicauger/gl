program TestMieResponse

  !  #[ Description
  !---------------------------------------------------
  ! purpose: a test program for the MieResponse module
  !          
  !    Written by:  Jos de Kloe.
  !    created:     April-2006
  !---------------------------------------------------
  !  #]
  !  #[ Modifications:
  !       23-May-2006  D. Tan       Null use of ParKind1 module
  !       24-May-2006  D. Tan       Upgrade datatypes for full Mie core algorithm
  !       25-May-2006  D. Tan       Simple input params, tobs and accd values
  !       14-Feb-2007  P. Poli      Remove tobs input
  !  #]
  !
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE MieResponse, only: ComputeMieResponse, numACCDCols, numUsefulACCDCols
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  USE ErrorHandler, only: no_error, error_programming
  USE EE_CFI_Datatypes, only: IntAs, IntAuc, FAdoxy

  implicit none 

  ! interface
  integer        :: ChoosenVerbosity                      ! input
  real(FAdoxy)   :: StartFWHM,ResErrThresh,FWHMUpThresh   ! input
  real(FAdoxy)   :: FWHMLoThresh, PeakHeightUpThresh      ! input
  real(FAdoxy)   :: PeakHeightLoThresh,PeakLocThresh      ! input
  real(FAdoxy)   :: NonLinOptThresh                       ! input
  integer(IntAs) :: MaxItLorFit                           ! input
  integer(IntAs) :: MaxItNonLinOpt,NumSpecSubSamp         ! input
  real(FAdoxy), dimension(1:numACCDCols) :: accd          ! input
  logical        :: isMeas                                ! input
  real(FAdoxy)   :: PeakLoc,FWHM,Offset,OffsetSub, &
                    PeakHeight,ResErr ! output
  logical        :: ValFlag                               ! output
  integer(IntAs) :: NumIt                                 ! output
  integer(IntAs) :: error_flag                            ! output

  print *,"Testing subroutine: ComputeMieResponse()"

  ChoosenVerbosity   = VerbosityReport
  StartFWHM          = 5.1
  ResErrThresh       = 0.001
  MaxItLorFit        = 30
  FWHMUpThresh       = 2.0
  FWHMLoThresh       = 1.7
  PeakHeightUpThresh = 1.6
  PeakHeightLoThresh = 0.9
  PeakLocThresh      = 1.0
  NonLinOptThresh    = 0.01
  MaxItNonLinOpt     = 20
  NumSpecSubSamp     = 5
  accd(:)            = 0.0
  accd(4)            =  6000.0
  accd(5)            = 10000.0
  accd(6)            =  6000.0
  isMeas             = .false.
  
  call ComputeMieResponse(ChoosenVerbosity,StartFWHM, &
                          ResErrThresh,MaxItLorFit, FWHMUpThresh, &
                          FWHMLoThresh, PeakHeightUpThresh, &
                          PeakHeightLoThresh, PeakLocThresh, &
                          NonLinOptThresh, MaxItNonLinOpt, &
                          NumSpecSubSamp, accd, PeakLoc, FWHM, &
                          Offset, OffsetSub, PeakHeight, ValFlag, ResErr, &
                          isMeas, NumIt, error_flag)

  print *,"results:"
  print *,"REALACC(12)"
  print *,"PeakLoc    = ",PeakLoc
  print *,"FWHM       = ",FWHM
  print *,"Offset     = ",Offset
  print *,"OffsetSub  = ",OffsetSub
  print *,"PeakHeight = ",PeakHeight
  print *,"ResErr     = ",ResErr
  print *,"ENDREALACC"
  print *,"ValFlag    = ",ValFlag
  print *,"NumIt      = ",NumIt
  print *,"error_flag = ",error_flag 

  print *,"test done"

end program TestMieResponse
