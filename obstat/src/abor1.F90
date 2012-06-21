subroutine abor1(cdmess)
  implicit none
  ! abort execution
  character(len=*), intent(in) :: cdmess
  print*,cdmess
  call abort
end
