      SUBROUTINE print_split(log_io,
     I     message, timeslot,
     I     obs, dim1_obs, number_of_obs,
     I     split_box, number_of_obs_per_box,
     I     box_weight)





      USE PARCONST , ONLY : MAXFILENAME_LEN,TEN_THOUSAND,ONE_MILLION
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC
      USE YOMSTDIN , ONLY : WRITE_MAP,MAP_FILE ,PS_MACROS
      USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_OBSTYPE
      USE strhandler, only : expand_string
      USE yomvirt, only : VNPROCA, VNPROCB



      implicit none


      character,intent(in):: message*(*)
      integer, intent(in) :: log_io,timeslot
      integer, intent(in) :: dim1_obs, number_of_obs
      integer, intent(in) :: obs(dim1_obs, number_of_obs)
      integer, intent(in) :: split_box(4, vnprocA, vnprocB)
      integer, intent(in) :: number_of_obs_per_box(vnprocA, vnprocB)
      real, intent(in)    :: box_weight(vnprocA, vnprocB)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "include_file.h"
      END INTERFACE

      integer i, j, k

      character(len=MAXFILENAME_LEN) filename(1)
      integer ps_iounit, dest_proc
      character ch_vnprocA*4, ch_vnprocB*4, ch_nobs*8
      character ch_i*4, ch_j*4, ch_w*11
      character ch_box_nobs*7, ch_timeslot*11
      integer page, page_offset, last_page
      character*80 headers(2 + vnprocA*vnprocB)
      real latswap, arg
      latswap(arg) = 180.*one_million - arg

      write(log_io,9009) message, timeslot,
     $     'N/W-lat','N/W-lon',
     $     'S/E-lat','S/E-lon',
     $     'Weight','# of obs.'
 9009 format(1x,a16,' (T=',i3,')',1x,4a9,2x,a15,a12)

      do j=1,vnprocB
         do i=1,vnprocA
            dest_proc = (j-1)*vnprocA + i
            write(log_io,9010) 
     $           dest_proc,i,j,
     $           90.*one_million - dble(split_box(1,i,j)), ! LatStart
     $           dble(split_box(2,i,j)),                   ! LonStart
     $           90.*one_million - dble(split_box(3,i,j)), ! LatEnd
     $           dble(split_box(4,i,j)),                   ! LonEnd
     $           box_weight(i,j), number_of_obs_per_box(i,j)
 9010       format(' Proc#',i4,
     $           '=(',i4,',',i4,') :  ',-6p,4f9.3,'  ',0p,f15.2,i12)
         enddo
      enddo
      write(log_io,9011) 
     $     sum(box_weight),sum(number_of_obs_per_box)
 9011 format(' Total',10x,' ',4x,'  :  ',    4(9x),'  ',f15.2,i12)

c--   It is sufficient that only processor#1 writes the PS-file

      if (myproc /= 1) return

      if (.not.WRITE_MAP) return

      ps_iounit = 92

      filename(1) = trim(adjustl(map_file))
      CALL expand_string(
     $     myproc, nproc, 
     $     timeslot, timeslot,
     $     filename)  
      write(log_io,*)
     $     'Opening PS-file "'//trim(adjustl(filename(1)))//'" ...'

      open(ps_iounit,file=filename(1),
     $     status='unknown',
     $     position='rewind')

c--      CALL include_file(ps_iounit, 'ps_header')
      CALL include_file(log_io, ps_iounit, PS_MACROS(1))
      write(ps_iounit,'(a)') '% '//trim(adjustl(PS_MACROS(1)))
      write(ps_iounit,'(a/a/a)') '/MAP {','red','gs'
c--      CALL include_file(ps_iounit, 'ps_coast')
      CALL include_file(log_io, ps_iounit, PS_MACROS(2))
      write(ps_iounit,'(a/a/a)') 'gr','black','} bd'

      write(ch_vnprocA,'(i4)') vnprocA
      write(ch_vnprocB,'(i4)') vnprocB
      write(ch_nobs,'(i8)') number_of_obs
      write(ch_timeslot,'(i11)') timeslot

      last_page = 2+vnprocA*vnprocB

      headers(1) = adjustl(message)
      headers(last_page) = adjustl('Box weight distribution')
      do j=1,vnprocB
         write(ch_j,'(i4)') j
         do i=1,vnprocA
            dest_proc = (j-1)*vnprocA + i
            write(ch_i,'(i4)') i
            write(headers(1+dest_proc),'(a,a,a,a,a)') 
     $           'Proc=(',
     $           trim(adjustl(ch_i)),',',
     $           trim(adjustl(ch_j)),')'
         enddo
      enddo

      write(log_io,'(a)',advance='no') '%%Page: '

      page_offset = 0
      do page=1,2+vnprocA*vnprocB

         if (page == 2)         page_offset = -1
         if (page == last_page) page_offset = -(last_page-1)

         write(ps_iounit,'(/a,i4/)') '%%Page: ',
     $        page+page_offset
         write(log_io,'(i5)',advance='no') page+page_offset
         if (mod(page,10)==0 .or. page == last_page) 
     $        write(log_io,*)' '

         write(ps_iounit,9000)
     $        trim(headers(page))//
     $        ': #OBS='//trim(adjustl(ch_nobs))//
     $        '; AxB=('//
     $        trim(adjustl(ch_vnprocA))//'x'//
     $        trim(adjustl(ch_vnprocB))//')'//
     $        '; T='//trim(adjustl(ch_timeslot))

 9000    format('(',a,') HEADER MAP')
 9001    format(-6p,4f8.3,' BOX')
 9002    format(-6p,2f6.1,' (',a,') M')
 9003    format(-6p,2f8.3,' (w(',a,',',a,')=(',a,'#',a,')) T')
 9004    format(-6p,2f8.3,' ((',a,';',a,')) T')

         if (page == 1) then

c--      write(ps_iounit,9001) 0.0,0.0,180*1000000.0D0,360*1000000.0D0

            do j=1,vnprocB
               do i=1,vnprocA
                  write(ps_iounit,9001)
     $                 latswap(dble(split_box(1,i,j))),
     $                 dble(split_box(2,i,j)),
     $                 latswap(dble(split_box(3,i,j))),
     $                 dble(split_box(4,i,j))
               enddo
            enddo

         else if (page == last_page) then

            do j=1,vnprocB
               do i=1,vnprocA
                  write(ps_iounit,9001)
     $                 latswap(dble(split_box(1,i,j))),
     $                 dble(split_box(2,i,j)),
     $                 latswap(dble(split_box(3,i,j))),
     $                 dble(split_box(4,i,j))
               enddo
            enddo

            do j=1,number_of_obs
               write(ch_w,'(i11)') 
     $              obs(jp_key_obstype,j)/ten_thousand ! Obstype
               write(ps_iounit,9002,advance='no') 
     $              latswap(dble(obs(jp_key_lat,j))), 
     $              dble(obs(jp_key_lon,j)),
     $              trim(adjustl(ch_w))
               if (mod(j,4) == 0 .or. j == number_of_obs) 
     $              write(ps_iounit,*) 
            enddo

         else
            
            dest_proc = page - 1
            i = mod(dest_proc-1,vnprocA) + 1
            j = (dest_proc-1)/vnprocA + 1
c           when: dest_proc = (j-1)*vnprocA + i

            write(ps_iounit,*) '9 F'
            write(ch_i,'(i4)') i
            write(ch_j,'(i4)') j
            write(ps_iounit,9001)
     $           latswap(dble(split_box(1,i,j))),
     $           dble(split_box(2,i,j)),
     $           latswap(dble(split_box(3,i,j))),
     $           dble(split_box(4,i,j))
            write(ch_w,'(i11)') int(box_weight(i,j))
            write(ch_box_nobs,'(i7)') number_of_obs_per_box(i,j)
            write(ps_iounit,9003)
     $           200.*one_million, 160.*one_million,
     $           trim(adjustl(ch_i)), trim(adjustl(ch_j)),
     $           trim(adjustl(ch_w)), trim(adjustl(ch_box_nobs))
            
         endif

         write(ps_iounit,*) 'showpage'

      enddo

      close(ps_iounit)

      END SUBROUTINE print_split


