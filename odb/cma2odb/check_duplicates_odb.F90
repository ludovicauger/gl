SUBROUTINE check_duplicates_odb(log_io,&
     &name, key,&
     &obs, number_of_obs,&
     &duplicates_exist)


#include "tsmbkind.h"

USE YOMPARALLEL, ONLY : MYPROC

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
character(len=*), intent(in) :: name
INTEGER_M, intent(in) :: key
INTEGER_M, intent(in) :: number_of_obs
INTEGER_M, intent(in) :: obs(:,0:)
logical , intent(out) :: duplicates_exist
! === END OF INTERFACE BLOCK ===
INTEGER_M :: n_duplicates, k

duplicates_exist = .FALSE.

if (number_of_obs <= 1) return

if (MYPROC == 1) then
  write(log_io,*) &
   'CHECK_DUPLICATES_ODB: Name="'//trim(adjustl(name))//'", key=',key
endif

n_duplicates = 0

if (number_of_obs > 1) then
  do k=2,number_of_obs
    if (obs(k,key) == obs(k-1,key)) n_duplicates = n_duplicates + 1
  enddo
  if (n_duplicates > 0) then
    do k=2,number_of_obs
      if (obs(k,key) == obs(k-1,key)) then
        write(log_io,*)myproc,': Duplicate entry @',k,', value=',&
                       obs(k,key)
      endif
    enddo
  endif
endif

duplicates_exist = (n_duplicates > 0)
if (duplicates_exist) then
  write(log_io,*)myproc,': CHECK_DUPLICATES_ODB: There were ',&
   &n_duplicates,' duplicates with key=',key
endif

END subroutine check_duplicates_odb





