       PROGRAM Split_bufr_data
#include "tsmbkind.h"
!
!
!**** *Split_bufr_data*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

 USE bufr_module

      implicit none

character(len=256)                :: inputfile
character(len=256)                :: outputfile
character(len=256), dimension(10) :: carg
character(len=12)                 :: cdigit

INTEGER_M                           :: n
INTEGER_M                           :: narg,iargc
INTEGER_M                           :: iunit,iunitout
INTEGER_M                           :: j
INTEGER_M                           :: iret


INTEGER_M                           :: pool_number
INTEGER_M                           :: pool_size
INTEGER_M                           :: pool_numprod
INTEGER_M                           :: number_of_pools
INTEGER_M                           :: file_size
INTEGER_M                           :: numprod

REAL_B                              :: frac_size, frac_numprod

!---------------------------------------------------------------------------


    inputfile=' '
    outputfile=' '
    iret=0

    narg=iargc()

    if(narg < 2) then
       print*,'Usage -- split_bufr_data -i inputfile -p number_of_pools -s file_size -n numprod'
       print*,'      inputfile       -- input file name'
       print*,'      number_of_pools -- number of files to be created'
       print*,'      file_size       -- size of the file in bytes'
       print*,'      numprod         -- number of BUFR-products in input file'
       call estop('Invalid input args')
    end if

    do  j=1,narg
    call getarg(j,carg(j))
    end do

    number_of_pools = 1
    file_size = -1
    numprod = -1

    do j=1,narg
    if(carg(j) == '-i') then
       inputfile=carg(j+1)
    elseif(carg(j) == '-p') then
       read(carg(j+1),*) number_of_pools
    elseif(carg(j) == '-s') then
       read(carg(j+1),*) file_size
    elseif(carg(j) == '-n') then
       read(carg(j+1),*) numprod
    else
       cycle
    end if
    end do

!   Open input file

    iret=0
    call pbopen(iunit,trim(inputfile),'r',iret)
    if(iret == -1) call estop('Open failed')
    if(iret == -2) call estop('Invalid input file name')
    if(iret == -3) call estop('Invalid open mode specified')

    if (file_size == 0 .and. numprod == 0) then
      file_size = -1
      numprod = -1
    endif
    if (file_size < 0) CALL util_stat(iunit, file_size)
    if (numprod   < 0) CALL util_numprod(iunit, "BUFR", numprod)

    frac_size    = dble(file_size)/dble(number_of_pools)
    frac_numprod =   dble(numprod)/dble(number_of_pools)

    n=0
    iret=0
    pool_number=1
    pool_size=0
    pool_numprod=0

    write(cdigit,'(i12)') pool_number
    write(outputfile,'(a,".",a)') trim(inputfile),trim(adjustl(cdigit))

    call pbopen(iunitout,trim(outputfile),'w',iret)
    if(iret == -1) call estop('Open failed')
    if(iret == -2) call estop('Invalid input file name')
    if(iret == -3) call estop('Invalid open mode specified')


    do while(iret == 0)


      call pbbufr(iunit,kbuff,jbyte,kbufl,iret)
      if(iret == -1) exit
      if(iret == -2) call estop('File handling problem')
      if(iret == -3) call estop('The size of kbuff is not sufficient for a product')

      n=n+1

      pool_size=pool_size+kbufl
      pool_numprod = pool_numprod + 1
!     print*,'pool_size=',pool_size,file_size/number_of_pools

      iret=0
      if( (file_size > 0 .and. pool_size > frac_size) .or. &
          (numprod   > 0 .and. pool_numprod > frac_numprod)) then
         call pbwrite(iunitout,kbuff,kbufl,iret)
         if(iret >= 0) then
            iret=0
         else
            print*,'pbwrite error :',iret
            call exit(2)
         end if

         pool_size=0
         pool_numprod=0

         if(pool_number < number_of_pools ) then

            call pbclose(iunitout,iret)
            pool_number=pool_number+1
       

            write(cdigit,'(i12)') pool_number
            write(outputfile,'(a,".",a)') trim(inputfile),trim(adjustl(cdigit))

            call pbopen(iunitout,trim(outputfile),'w',iret)
            if(iret == -1) call estop('Open failed')
            if(iret == -2) call estop('Invalid input file name')
            if(iret == -3) call estop('Invalid open mode specified')

         end if

         iret=0

      else

         call pbwrite(iunitout,kbuff,kbufl,iret) 
         if(iret >= 0) then
            iret=0
         else
            print*,'Error during write'
            call exit(2)
         end if

      end if
    end do


      if(pool_number < number_of_pools ) then

         do j=pool_number+1,number_of_pools

         write(cdigit,'(i12)') j
         write(outputfile,'(a,".",a)') trim(inputfile),trim(adjustl(cdigit))

         call pbopen(iunitout,trim(outputfile),'w',iret)
         if(iret == -1) call estop('Open failed')
         if(iret == -2) call estop('Invalid input file name')
         if(iret == -3) call estop('Invalid open mode specified')

         call pbclose(iunitout,iret)
         end do

      else
          call pbclose(iunitout,iret)
      end if

      call pbclose(iunit,iret)

contains

subroutine estop(cmsg, rc)
#include "tsmbkind.h"
implicit none
character(len=*), intent(in) :: cmsg
INTEGER_M, intent(in), optional :: rc
INTEGER_M iretcode
write(0,*) '***Error: '//cmsg
iretcode = 1
if (present(rc)) iretcode = rc
call exit(iretcode)
end subroutine estop

END PROGRAM Split_bufr_data
