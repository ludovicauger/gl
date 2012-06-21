      SUBROUTINE bufr_ptrlen_update(
     $     log_io,
     $     bufrnobs,
     $     BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     obs, dim1_obs, global_nobs)

      USE YOMKEYS , ONLY : 
     &     jp_key_ptr, jp_key_len, jp_key_j, 
     &     jp_key_owner_proc
      USE yomparallel, only : myproc
      USE ecsort   , ONLY : keysort
      implicit none

      integer, intent(in)  :: log_io, dim1_obs, global_nobs
      integer, intent(in)  :: bufrnobs
      integer, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
      integer, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
      INTEGER, intent(inout) :: obs(dim1_obs, global_nobs)
! === END OF INTERFACE BLOCK ===

      INTERFACE COLLECT
#include "int_collect.h"
      END INTERFACE

      integer owner_proc
      integer j, jc, k, k_obs
      integer table(3,global_nobs)
      integer root, number_of_obs, error_code

c-----------------------------------------------------------------------

      table(:,:) = 0

      jc = 0
      do k=1,global_nobs
         owner_proc = obs(jp_key_owner_proc,k)
         if (owner_proc == myproc) then
            j = obs(jp_key_j,k)
            jc = jc + 1
            table(1,jc) = k
            table(2,jc) = BUFR_INPUT_PTR(j)
            table(3,jc) = BUFR_INPUT_LEN(j)
         endif
      enddo

      if (jc /= bufrnobs) then
         write(log_io,*)
     $   '*** Error in BUFR_PTRLEN_UPDATE[1]: jc /= bufrnobs'
         write(log_io,*) '  jc=',jc,', bufrnobs=',bufrnobs
         call endrun
      endif

c-----------------------------------------------------------------------
c
c*    The message passing phase: Combine the local TABLEs
c     After this the TABLE will be exactly in the same order in each PE
c

      k_obs = 0
      number_of_obs = bufrnobs
      root = -1
      
      write(log_io,*)
     $     'BUFR_PTRLEN_UPDATE:  number_of_obs[in]=',number_of_obs
      
      CALL collect(log_io, 
     $     table, size(table,dim=1), size(table,dim=2),
     $     k_obs, number_of_obs,
     $     root)

      write(log_io,*)
     $     'BUFR_PTRLEN_UPDATE: number_of_obs[out]=',number_of_obs

      if (number_of_obs /= global_nobs) then
         write(log_io,*)
     $        "*** Error in BUFR_PTRLEN_UPDATE: # of obs. & max."//
     $        " # of obs. don't agree"
         write(log_io,*)"     # of obs. =",number_of_obs
         write(log_io,*)"max. # of obs. =",global_nobs
         call endrun
      endif

c-----------------------------------------------------------------------
c**   Sort TABLE with respect to 1st column and update directly

c-----------------------------------------------------------------------

      CALL keysort(error_code, table, global_nobs,
     $             key=1, transposed=.TRUE.)

      do k=1,global_nobs
c--   After the keysort the following condition is true automatically: 
c          table(1,k) == k 
c     i.e. we can proceed with direct substitutions !!
         obs(jp_key_ptr,k) = table(2,k)
         obs(jp_key_len,k) = table(3,k)
      enddo

      END SUBROUTINE bufr_ptrlen_update
