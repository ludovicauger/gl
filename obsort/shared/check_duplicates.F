      SUBROUTINE check_duplicates(log_io,
     $     name, key,
     $     obs, dim1_obs, max_number_of_obs,
     $     duplicates_exist)

      implicit none
      integer, intent(in) :: log_io
      character*(*), intent(in) :: name
      integer, intent(in) :: key
      integer, intent(in) :: dim1_obs, max_number_of_obs
      integer, intent(in) :: obs(dim1_obs, max_number_of_obs)
      logical, intent(out):: duplicates_exist
! === END OF INTERFACE BLOCK ===
      integer previous_entry, n_duplicates, k

      INTERFACE
#include "endrun.h"
      END INTERFACE

      duplicates_exist = .FALSE.

      if (key < 1 .or. key > dim1_obs) then
         write(log_io,*)
     $   "*** Error in CHECK_DUPLICATES: '//
     $        'KEY must be within 1 and ", dim1_obs  
         CALL endrun
      endif

      if (max_number_of_obs <= 1) return

      write(log_io,*)'CHECK_DUPLICATES: Name="'//
     $     trim(adjustl(name))//'", key=',key

      n_duplicates = 0

      if (max_number_of_obs > 1) then
         previous_entry = obs(key, 1)
         do k=2,max_number_of_obs
            if (obs(key,k) == previous_entry) then
               write(log_io,*)
     $              'Duplicate entry @',k,
     $              ', value=',previous_entry
               n_duplicates = n_duplicates + 1
            endif
            previous_entry = obs(key,k)
         enddo
      endif

      duplicates_exist = (n_duplicates > 0)
      if (duplicates_exist) then
         write(log_io,*)'CHECK_DUPLICATES: There were ',
     $        n_duplicates,' duplicates with key=',key
      endif

      END subroutine check_duplicates




