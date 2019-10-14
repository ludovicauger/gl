program TestVerbosityControl

  ! Modifications:
  !

  USE VerbosityControl

  implicit none 

  print *,"Test: VerbosityError  = ",VerbosityError
  print *,"Test: VerbosityWarn   = ",VerbosityWarn
  print *,"Test: VerbosityReport = ",VerbosityReport

  call print_verbosity_setting(VerbosityError, "dummy name 1")
  call print_verbosity_setting(VerbosityWarn,  "dummy name 2")
  call print_verbosity_setting(VerbosityReport,"dummy name 3")
  call print_verbosity_setting(999,            "generate an error")

end program TestVerbosityControl
