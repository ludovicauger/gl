      SUBROUTINE print_obs(log_io,
     I     nfirst_to_print,
     I     message,
     I     obs, dim1_obs, number_of_obs,
     I     title, is_hollerith)
      implicit none
      
      integer, intent(in) :: log_io
      integer, intent(in) :: nfirst_to_print
      character,intent(in):: message*(*)
      integer, intent(in) :: dim1_obs, number_of_obs
      integer, intent(in) :: obs(dim1_obs, number_of_obs)
      character*(*), intent(in), optional :: title(:)
      logical, intent(in), optional :: is_hollerith(:)
! === END OF INTERFACE BLOCK ===
      integer n, k, i, j, dim1
      character*80 fmt
      character*4  c

#ifdef FUJITSU
      return
#endif

      if (nfirst_to_print == 0) return

      write(log_io,9000) message,number_of_obs

      if (nfirst_to_print < 0) then
         n = number_of_obs
      else
         n = min(nfirst_to_print,number_of_obs)
      endif

      if (present(title)) then
         dim1 = max(0,min(size(title),dim1_obs))
         write(fmt,'("(1x,",i3,"(4x,5H(Key=,i2,1H)))")') dim1
         write(log_io,fmt=fmt) (j,j=1,dim1)
         write(fmt,'("(1x,",i3,"a12)")') dim1
         write(log_io,fmt=fmt) title(:dim1)
      endif

      if (n <= 0) return

      if (n > 0 .and. dim1_obs > 0) then

         if (.not.present(is_hollerith)) then
            write(fmt,'("(1x,",i3,"i12)")') dim1_obs

            do j=1,n
               write(log_io,fmt=fmt) obs(:,j)
            enddo

         else
#ifdef SGI

c..   SGI's crappy f90-compiler cannot deal with A8 outputs when
c     variable in concern has non-character type

            dim1 = max(0,min(size(is_hollerith),dim1_obs))

            do j=1,n
               write(log_io,'(1x)',advance='no')
               do i=1,dim1
                  if (is_hollerith(i)) then
                     c = transfer(obs(i,j),c)
                     write(log_io,'(8x,a4)',advance='no') c
                  else
                     write(log_io,'(i12)',advance='no') obs(i,j)
                  endif
               enddo
               write(log_io,'(1x)',advance='yes')
            enddo
#else
            dim1 = max(0,min(size(is_hollerith),dim1_obs))
            fmt = "(1x"
            do j=1,dim1
               k = len_trim(fmt)
               if (is_hollerith(j)) then
                  write(fmt(k+1:),'(",4x,a8")')
               else
                  write(fmt(k+1:),'(",i12")')
               endif
            enddo
            fmt = trim(adjustl(fmt))//")"

            do j=1,n
               write(log_io,fmt=fmt) obs(:,j)
            enddo
#endif
         endif
      endif   

      write(log_io,*)

 9000 format(1x,'PRINT_OBS: ',a,' # of obs.=',i7)
 9001 format((1x,7i11))

      END SUBROUTINE print_obs










