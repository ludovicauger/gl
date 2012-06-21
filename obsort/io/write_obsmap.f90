      SUBROUTINE write_obsmap(
     $     log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     ddr)

      USE yomvirt, only : vnproc, vnprocA, vnprocB
      USE yomparallel, only : myproc
      USE yomstdin, only : obsmap_write,
     &                     TSCALE,
     &                     OBSMAP_OUTPUT, NULOUT
      USE YOMCMDDR, ONLY  : NCD1OD, NCD1OT
      USE yomobsmap
      USE yomkeys, only : jp_key_seqno, jp_key_owner_proc,
     &                    jp_key_ptr  , jp_key_len,
     &                    jp_key_obstype

      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)
      real, intent(in)     :: ddr(:)
! === END OF INTERFACE BLOCK ===
      integer io, rc, lenddr
      integer NANDAT, NANTIM
      integer Creation_Time, Creation_Date
      integer itime(8)
      integer tmp(max_number_of_obs)
      integer icols
      
      if (.not. obsmap_write .or. myproc /= 1) return

      if (myproc == 1) write(NULOUT,*)'=== WRITE_OBSMAP ==='

      write(log_io,*)
     $     'WRITE_OBSMAP: OBS-tablesize : ',
     $     dim1_obs,' x ',max_number_of_obs
      write(log_io,*)
     $     '              (VNPROCA x VNPROCB) =',
     $     vnprocA,' x ',vnprocB
      write(log_io,*)
     $     '              Output file="'//trim(OBSMAP_OUTPUT)//'"'

c--   Use pseudo-CMA: Pass data as raw integers

      CALL cma_stat(log_io, 1, rc)
      CALL cma_open(io,trim(OBSMAP_OUTPUT),'w',rc)

c--   Get OBSMAP creation date & time
      CALL DATE_AND_TIME (values=ITIME)
      Creation_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
      Creation_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)

c--   Analysis date and time in concern

      lenddr = size(ddr)
      NANDAT = ddr(NCD1OD)
      NANTIM = ddr(NCD1OT)

c--   Header information

      header( 1) = transfer(magic_omap, header(1))
      header( 2) = Creation_Date
      header( 3) = Creation_Time
      header( 4) = NANDAT
      header( 5) = NANTIM
      header( 6) = vnproc
      header( 7) = vnprocA
      header( 8) = vnprocB
      header( 9) = max_number_of_obs
      icols = 5
      header(10) = icols

      CALL cma_writei(io, header, size(header), rc)

c--   Finally, write the OBS-table, but only certain columns

c**   #1: SEQNO
      tmp(:) = obs(jp_key_seqno,:)/TSCALE
      CALL cma_writei(io, tmp, size(tmp), rc)

c**   #2: CMA-report pointer
      tmp(:) = obs(jp_key_ptr,:)
      CALL cma_writei(io, tmp, size(tmp), rc)

c**   #3: CMA-report length
      tmp(:) = obs(jp_key_len,:)
      CALL cma_writei(io, tmp, size(tmp), rc)
      
c**   #4: OWNER PE
      tmp(:) = obs(jp_key_owner_proc,:)
      CALL cma_writei(io, tmp, size(tmp), rc)

c**   #5: OBSTYPE/CODETYPE combination (10000 * obstype + codetype)
      tmp(:) = obs(jp_key_obstype,:)
      CALL cma_writei(io, tmp, size(tmp), rc)

c--   Close the file

      CALL cma_close(io, rc)

      end subroutine write_obsmap
