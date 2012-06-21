      SUBROUTINE setup_comm_data(log_io, myproc, nproc, opponent)

      USE PARCONST , ONLY : JP_BIGNUM

      implicit none
c***  Date: 11/7/95; Revised: 17/7/95 and 17/3/98
      integer, intent(in) :: log_io, myproc, nproc
      integer, intent(out):: opponent(:)
! === END OF INTERFACE BLOCK ===

      integer, allocatable :: circular_table(:)
      integer n, k, i, mypos, tmp

      n = ((nproc+1)/2) * 2
      allocate(circular_table(n))

      do i=1,n
         circular_table(i) = i
      enddo
      opponent(:) = jp_bignum

      mypos=myproc
      do k=1,n-1
         opponent(k) = circular_table(n-mypos+1)

c--   cshift is slower on Silicon Graphics at least
c         circular_table(1:n-1) = 
c     $        cshift(circular_table(1:n-1), shift=-1)

         tmp = circular_table(n-1)
         do i=n-2,1,-1
            circular_table(i+1) = circular_table(i)
         enddo

         circular_table(1) = tmp
         if (myproc < n) mypos = mod(mypos, n-1) + 1
      enddo

      deallocate(circular_table)

      if (mod(nproc,2) == 0) then
         opponent(nproc) = myproc
         n = nproc
      else
         opponent(size(opponent)) = myproc
         n = size(opponent)
      endif

      if (log_io >= 0) then
         write(log_io,'(1x,a,8(1x,i5),:,/,(31x,(8(1x,i5))))')
     $        'SETUP_COMM_DATA: Opponent PEs=',opponent(1:n)
      endif

      END SUBROUTINE setup_comm_data


