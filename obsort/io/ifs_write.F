      SUBROUTINE ifs_write(
     $     log_io,
     $     min_obstype_used, max_obstype_used,
     $     obs, dim1_obs, max_number_of_obs,
     $     split_box, number_of_obs_per_box,
     $     box_weight)
      USE PARCONST , ONLY : MAXFILENAME_LEN,TEN_THOUSAND,ONE_MILLION
      USE YOMPARALLEL, ONLY : MYPROC, NPROC
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS,WRITE_IFS,
     &            TSCALE   ,IFS_FILE
      USE YOMKEYS  , ONLY : JP_KEY_LEN,JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC,JP_KEY_OBS_SUBTYPE
      USE YOMPER   , ONLY : PER_TSLOT_OBSTYPE
      USE yomvirt, only : vnprocA, vnprocB, vnproc

      implicit none


      integer, intent(in) :: log_io
      integer, intent(in) :: min_obstype_used
      integer, intent(in) :: max_obstype_used
      integer, intent(in) :: dim1_obs, max_number_of_obs
      integer, intent(in) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in) :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer, intent(in) :: 
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real, intent(in)    ::
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
! === END OF INTERFACE BLOCK ===


      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer ifs_iounit
      integer i,j,k,t
      integer number_of_obs, report_len
      integer owner_proc, dest_proc, obs_type
      character(len=MAXFILENAME_LEN) filename(1)
      integer msg(vnproc * NUM_TIME_SLOTS)
      integer datalen(vnproc,NUM_TIME_SLOTS)
      integer dataaddr(vnproc,NUM_TIME_SLOTS)
      integer 
     $obstypes(min_obstype_used:max_obstype_used,vnproc,NUM_TIME_SLOTS)

#include "physproc.h"

      if (.not. WRITE_IFS) return

      if (myproc == 1) write(NULOUT,*)'=== IFS_WRITE ==='

      datalen(:,:) = 0

      do k=1,max_number_of_obs
         owner_proc = obs(jp_key_owner_proc,k)
         if (physproc(owner_proc) == myproc) then
            dest_proc = obs(jp_key_dest_proc,k)
            t = mod(obs(jp_key_time,k),TSCALE)
            report_len = obs(jp_key_len,k)
            datalen(dest_proc,t) = datalen(dest_proc,t) + report_len
         endif
      enddo

      msg = reshape(datalen, shape(msg))
      CALL global('SUM',log_io, msg, size(msg), -1)
      datalen = reshape(msg, shape(datalen(:,:)))

      if (myproc /= 1) return

      dataaddr(:,1) = 0
      do t=2,NUM_TIME_SLOTS
         do dest_proc=1,vnproc
            dataaddr(dest_proc,t) = dataaddr(dest_proc,t-1) + 
     $                               datalen(dest_proc,t-1)
         enddo
      enddo

      obstypes(:,:,:) = 0

      do k=1,max_number_of_obs
         dest_proc = obs(jp_key_dest_proc,k)
         t         = mod(obs(jp_key_time,k),TSCALE)
         obs_type  = obs(jp_key_obs_subtype,k)/ten_thousand
         obstypes(obs_type, dest_proc, t) = 
     $   obstypes(obs_type, dest_proc, t) + 1
      enddo

      ifs_iounit = 93

      filename(1) = IFS_FILE
      write(log_io,*)
     $     'Opening IFS communication file="'//
     $     trim(adjustl(filename(1)))//'" ...'
      
      open(ifs_iounit,file=filename(1),
     $     status='unknown',
     $     position='rewind')

      write(ifs_iounit,'(2i10,i16,a)') 
     $     NUM_TIME_SLOTS, max_number_of_obs,
     $     sum(datalen(:,:)),
     $     ' ! Total # of timeslots, total # of obs., total length'

      write(ifs_iounit,'(3i10,6x,a)') 
     $     vnproc, vnprocA, vnprocB,
     $     ' ! # of procs; vnprocA & vnprocB'

      write(ifs_iounit,'(2i10,16x,a)') 
     $     min_obstype_used, max_obstype_used, 
     $     ' ! Obstype range'

      write(ifs_iounit,'(3a10,a13,a13,a15)')
     $     '!   Proc#','A-proc#','B-proc#','# of obs.',
     $     '    Length','Box weight'
      
      write(ifs_iounit,'(a,i3,a)')
     $     ' !   and # of obs. per obstype (the following ',
     $     max_obstype_used - min_obstype_used + 1,
     $     ' entries)'

      do j=1,vnprocB
         do i=1,vnprocA
            number_of_obs = sum(number_of_obs_per_box(i,j,:))
            dest_proc = (j-1)*vnprocA + i
            write(ifs_iounit,'(4i10,i16,f15.0)')
     $           dest_proc,i,j,number_of_obs,
     $           sum(datalen(dest_proc,:)),
     $           sum(box_weight(i,j,:))

            write(ifs_iounit,'((10i10))')
     $           (sum(obstypes(k,dest_proc,:)),
     $                k=min_obstype_used,max_obstype_used)
         enddo
      enddo

      
      do t=1,NUM_TIME_SLOTS
         number_of_obs = sum(number_of_obs_per_box(:,:,t))

         write(ifs_iounit,'(/,2i10,i16,a,i3,a)') 
     $        t, number_of_obs,
     $        sum(datalen(:,t)),
     $        ' ! Timeslot#, # of obs., length'//
     $        ' & # of obs. per obstype'//
     $        ' (the next ',
     $        max_obstype_used - min_obstype_used + 1,
     $        ' entries):'
         write(ifs_iounit,'((10i10))') 
     $   PER_TSLOT_OBSTYPE(min_obstype_used:max_obstype_used,t)

         write(ifs_iounit,'(a10,a13,a13,a16,4a9,a15)')
     $        '!   Proc#','# of obs.','    Length','    Address',
     $        'N/W-lat','N/W-lon','S/E-lat','S/E-lon','Box weight'

         write(ifs_iounit,'(a,i3,a)')
     $        ' !   and  # of obs. per obstype (the following ',
     $        max_obstype_used - min_obstype_used + 1,
     $        ' entries)'

         do j=1,vnprocB
            do i=1,vnprocA
               dest_proc = (j-1)*vnprocA + i
               write(ifs_iounit,'(2i10,2i16,-6p,4f9.3,0p,f15.0)')
     $              dest_proc,number_of_obs_per_box(i,j,t),
     $              datalen(dest_proc,t), dataaddr(dest_proc,t),
     $              90.*one_million - dble(split_box(1,i,j,t)), ! N/W-lat
     $                                dble(split_box(2,i,j,t)), ! N/W-lon
     $              90.*one_million - dble(split_box(3,i,j,t)), ! S/E-lat
     $                                dble(split_box(4,i,j,t)), ! S/E-lon
     $              box_weight(i,j,t)
               write(ifs_iounit,'((10i10))')
     $         obstypes(min_obstype_used:max_obstype_used,dest_proc,t)
            enddo
         enddo
      enddo

      close(ifs_iounit)

      END SUBROUTINE ifs_write


