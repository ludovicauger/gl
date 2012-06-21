      SUBROUTINE read_obsmap(
     $     log_io, retcode,
     $     obs)

      USE yomvirt, only : vnproc, vnprocA, vnprocB
      USE yomparallel, only : myproc, nproc
      USE yomstdin, only : obsmap_read,
     &                     OBSMAP_INPUT, NULOUT
      USE yomobsmap
      USE yomkeys, only : jp_key_seqno, jp_key_dest_proc,
     &                    jp_key_ptr  , jp_key_len,
     &                    jp_key_obstype

      implicit none
      integer, intent(in)              :: log_io
      integer, intent(out)             :: retcode
      integer, intent(inout), optional :: obs(:,:)
! === END OF INTERFACE BLOCK ===

      character(len=len(magic_omap)) magic_word
      integer io, rc
      integer NANDAT, NANTIM
      integer i_vnproc, i_vnprocA, i_vnprocB
      integer Creation_Time, Creation_Date
      integer max_number_of_obs
      logical omap_file_ok
      integer, allocatable :: tmp(:)
      integer icols

      retcode = 0
      max_number_of_obs = 0
      
      if (.not. obsmap_read) return

      if (myproc == 1) write(NULOUT,*)'=== READ_OBSMAP ==='

c--   1. Open files and get & check dimensions
c     Use pseudo-CMA, but read data as raw integers

 1    continue

      if (present(obs)) goto 3

      if (myproc == 1) then
         write(log_io,*)
     $        'READ_OBSMAP: Input file="'//trim(OBSMAP_INPUT)//'"'
         
         CALL cma_stat(log_io, 1, rc)
         CALL cma_open(io,trim(OBSMAP_INPUT),'r',rc)
         
         if (rc < 1) then
            write(log_io,*)
     $      '*** Error in READ_OBSMAP: Unable to open file : rc=',rc
            call endrun
         endif
      endif

c--   2. Fetch header information

 2    continue

      if (myproc == 1) then
         CALL cma_readi(io, header, size(header), rc)
      else
         rc = size(header)
      endif

      CALL distr(header)

c--   3. Substitute header() to the local variables

 3    continue

      magic_word = transfer(header(1), magic_word)
      Creation_Date     = header( 2)
      Creation_Time     = header( 3)
      NANDAT            = header( 4)
      NANTIM            = header( 5)
      i_vnproc          = header( 6)
      i_vnprocA         = header( 7) 
      i_vnprocB         = header( 8)
      max_number_of_obs = header( 9)
      icols             = header(10)

c--   4. Check for file validity. If OBS-table not present, then return

 4    continue

      if (.not. present(obs)) then
         write(log_io,'(1x,a,i8.8,2x,i6.6)')
     $        '                   File creation time & date : ',
     $        Creation_Date, Creation_Time
         write(log_io,'(1x,a,i8.8,2x,i6.6)')
     $        '             Analysis time & date in concern : ',
     $        NANDAT, NANTIM
         write(log_io,*)
     $        '             (VNPROCA x VNPROCB) = VNPROC : '
         write(log_io,*)
     $        '               Found : ',
     $        i_vnprocA,' x ',i_vnprocB, ' = ', i_vnproc
         
         omap_file_ok =  (
     $        rc == size(header) .and.
     $        magic_word == magic_omap .and.
     $        ( bypass_vproc_checking .or. ( 
     $          i_vnproc   == vnproc .and.
     $          i_vnprocA  == vnprocA .and.
     $          i_vnprocB  == vnprocB ) ) )
         
         if (.not. omap_file_ok) then
            write(log_io,*)
     $           '             Must be : ',
     $           vnprocA,' x ',vnprocB  , ' = ',   vnproc
            write(log_io,*)
     $           '*** Error in READ_OBSMAP: Unrecognized format'
            CALL endrun
         endif

         if (myproc == 1) call cma_detach(io,rc)
         goto 9999
      endif

c--   5. Check for certain parameter inconsistencies

 5    continue

      if (max_number_of_obs > size(obs,dim=2)) then
         write(log_io,*)
     $        '*** Error in READ_OBSMAP: OBS-table size too small'
         write(log_io,*)
     $        '  Expected size: max_number_of_obs =',
     $        max_number_of_obs
         write(log_io,*)
     $        '  Declared size:   size(obs,dim=2) =',
     $        size(obs,dim=2)
         CALL endrun
      endif

c--   6. Finally, read and distribute the OBS-table and close the file

 6    continue

      if (myproc == 1) then
         allocate(tmp(max_number_of_obs))

         call cma_attach(io,trim(OBSMAP_INPUT),'r',rc)

c**   #1: SEQNO
         CALL cma_readi(io, tmp, size(tmp), rc)
         obs(jp_key_seqno,:) = tmp(:)
         
c**   #2: CMA-report pointer
         CALL cma_readi(io, tmp, size(tmp), rc)
         obs(jp_key_ptr,:) = tmp(:)

c**   #3: CMA-report length
         CALL cma_readi(io, tmp, size(tmp), rc)
         obs(jp_key_len,:) = tmp(:)

c**   #4: DESTINATION PE
         CALL cma_readi(io, tmp, size(tmp), rc)
         obs(jp_key_dest_proc,:) = tmp(:)

c---  Optional block for tracing the OBSMAP
         if (icols > 4 .and. size(obs, dim=1) >= icols) then
c**   #5: OBSTYPE/CODETYPE combination (10000 * obstype + codetype)
            CALL cma_readi(io, tmp, size(tmp), rc)
            obs(jp_key_obstype,:) = tmp(:)
         endif

         deallocate(tmp)

         CALL cma_close(io, rc)
      endif
      
      CALL distr_obs

c--   Finish off

 9999 continue
      retcode = max_number_of_obs

      CONTAINS

      SUBROUTINE distr(table)
      implicit none
      integer, intent(inout) :: table(:)
      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE
      integer n
      if (nproc == 1) return
      n = size(table)
      if (myproc > 1) table(:) = 0
      CALL global('SUM', log_io, table, size(table), -1)
      END SUBROUTINE distr

      SUBROUTINE distr_obs
      implicit none
      INTERFACE COLLECT
#include "int_collect.h"
      END INTERFACE
      integer n, dim1_obs
      if (nproc == 1) return
      n = 0
      if (myproc == 1) n = max_number_of_obs
      dim1_obs = size(obs,dim=1)
      CALL collect(log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     0, n,
     $     -1)
      END SUBROUTINE distr_obs

      END SUBROUTINE read_obsmap
