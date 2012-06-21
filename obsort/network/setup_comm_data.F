      SUBROUTINE setup_comm_data(log_io, n, myproc, nproc, opponent)

      USE PARCONST , ONLY : JP_BIGNUM

      implicit none
c***  Date: 11/7/95; Revised: 17/7/95
      integer, intent(in) :: log_io, n, myproc, nproc
      integer, intent(out):: opponent(nproc)
! === END OF INTERFACE BLOCK ===


      integer circular_table(n)
      integer k, i, mypos, tmp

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

      write(log_io,'(1x,a,/,(12i5))')
     $     'SETUP_COMM_DATA: Opponents=',opponent(1:n-1)

      END SUBROUTINE setup_comm_data


