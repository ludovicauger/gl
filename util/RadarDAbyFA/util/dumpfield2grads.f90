      subroutine dumpfield2grads(lun,nnr,nx,ny,fd)

      use mod_kons, only : jpim, jprm, missing 
      use mod_luio, only : nout
      use mod_mpi, only : myproc
      use mod_radar, only : rdnam

      implicit none

      integer(kind=jpim), intent(in) :: lun,nnr,nx,ny
      real(kind=jprm), intent(in) :: fd(nx,ny)

      real(kind=jprm), allocatable :: var(:)
      integer :: i,j,ii

      integer :: iolength, length, stat, rec
      logical :: lex, lop
      character (len=80) :: acc, seq, frm, cfile

      length=ny*nx
      allocate (var(1:length), stat=stat)
      if ( stat > 0 ) then
      write(*,*) 'dumpfield2grads: error in allocation of var'
      call abort
      endif

      var=real(missing,kind=jprm)

      do j=1,ny
      do i=1,nx
      ii=i+(j-1)*nx
      var(ii)=fd(i,j)
      enddo
      enddo

      cfile=trim(adjustl(rdnam))//'.binary'

      inquire (iolength=iolength) var(1:length)

      open(lun,file=trim(adjustl(cfile)),FORM='UNFORMATTED',ACCESS='DIRECT',RECL=iolength,err=10)

      inquire(lun,exist=lex,opened=lop,access=acc,sequential=seq, &
      form=frm, recl=rec)

      if ( lex .and. rec /= iolength ) then
      write(*,*) 'dumpfield2grads:lun ',lun,' lex .and. rec /= iolength '
      call abort 
      endif

      write(lun,REC=nnr) var(1:length)

      close(lun)
  
      deallocate(var)

      return

10    write(nout(myproc),*) 'dumpfield2grads:lun ',lun,' open error '
      call abort 
      end subroutine dumpfield2grads
