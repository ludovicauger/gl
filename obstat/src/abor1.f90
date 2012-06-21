subroutine abor1(cdmess)
  implicit none
  ! abort execution
  character(len=*) :: cdmess
  print*,cdmess
  call abort
end
