subroutine buprintbox(zval,icode,ilen,iapp,ibox)

   ! print the contents of the BUFR box to a file

implicit none
integer, intent(in) :: ilen,iapp,ibox    ! dimensions (ibox=useful 1st dim)
integer, intent(in) :: icode(ilen,iapp)   ! bufr box codes
real,    intent(in) :: zval(ilen,iapp)    ! bufr box values

integer jj,jk,jl

print*,'buxtract trace: printing box contents to file prtbox.out'
open(67,file='prtbox.out')
write(67,*) 'ilen,iapp,ibox=',ilen,iapp,ibox
do jk=1,iapp,5
  write(67,*) ' '
  write(67,'(''index      '',5(3x,i7,7x))') (jl,jl=jk,min(iapp,jk+4))
  do jj=1,ibox
    write(67,'('' box: '',i5,5(i7,f10.2))') jj, &
      (icode(jj,jl),zval(jj,jl),jl=jk,min(iapp,jk+4))
  enddo
enddo
close(67)

return
end
