SUBROUTINE ABOR1(msg)
implicit none
character(len=*),intent(in) :: msg
write(0,*) 'Calling dummy ABOR1 under ODB ...'
write(0,*) msg
call abort()
END SUBROUTINE ABOR1
