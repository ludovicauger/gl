      SUBROUTINE matchup_prepare(     
     $     log_io, 
     $     CCMA_FLAG,
     $     cmalength, CMA_INPUT_ARRAY,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, global_nobs,
     $     input)



      USE PARCONST , ONLY : MIN_OBSTYPE,JP_BIGNUM
      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC,JP_KEY_DEST_PROC
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSTDIN , ONLY : NULOUT   ,OUT_OF_CORE_ECMA,MAXREPLEN
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMONM   ,
     &            NCMOTP   ,NCMNLV

      implicit none

      integer, intent(in) ::
     $     log_io,
     $     cmalength, cmanobs,
     $     dim1_obs, global_nobs

      logical, intent(in) ::  CCMA_FLAG
      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(out)::  obs(dim1_obs, global_nobs)
      INTEGER, intent(in) ::  k_obs
      integer, intent(in), OPTIONAL :: input
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "endrun.h"
      END INTERFACE

      integer, parameter :: max_obstype    = JPMXOTP

      integer min_report_len, max_report_len, avg_report_len
      integer min_seqno, max_seqno
      integer min_body_len, max_body_len
      integer j, jj, i_ptrcma, report_len, body_len, nbodies
      integer header_len, cumul_report_len, total_nbodies
      integer obs_seqno, obs_type
      logical single_report_mode
      integer error_code
      integer obs_count(min_obstype:max_obstype)

      if (myproc == 1) write(NULOUT,*)'=== MATCHUP_PREPARE ==='

c-----------------------------------------------------------------------
c**   Initialize OBS-table

      obs(:,:) = 0

      min_report_len = jp_bignum
      max_report_len = 0
      avg_report_len = 0
      
      min_seqno = jp_bignum
      max_seqno = 0

      min_body_len = jp_bignum
      max_body_len = 0

      obs_count(:) = 0

      write(log_io,*)'MATCHUP_PREPARE: With CCMA_FLAG = ',CCMA_FLAG

      single_report_mode = 
     $     (.not. CCMA_FLAG .and. OUT_OF_CORE_ECMA .and. present(input))
      if (single_report_mode) then
         write(log_io,*)
     $        'MATCHUP_PREPARE: Single report mode switched on'
      endif

      total_nbodies = 0

      i_ptrcma = 0
      cumul_report_len = 0

      do j=1,cmanobs
         if (single_report_mode) then
            CALL cma_read(
     $           input, CMA_INPUT_ARRAY(i_ptrcma + 1),
     $           maxreplen, 1, 
     $           error_code)
         endif
         
         report_len = CMA_INPUT_ARRAY(i_ptrcma + NCMRLN)
         header_len = CMA_INPUT_ARRAY(i_ptrcma + NCMHLN)
         body_len   = CMA_INPUT_ARRAY(i_ptrcma + NCMBLN)
         nbodies    = CMA_INPUT_ARRAY(i_ptrcma + NCMNLV)
         body_len   = body_len * nbodies

         if (report_len /= header_len + body_len) then
            write(log_io,*)
     $           'MATCHUP_PREPARE: Invalid observation#',j
            write(log_io,*)
     $           'report_len not equal to header_len + body_len'
            call endrun
         endif

         obs_seqno  = CMA_INPUT_ARRAY(i_ptrcma + NCMONM)
         obs_type   = CMA_INPUT_ARRAY(i_ptrcma + NCMOTP)

         if ( obs_type < min_obstype .or. 
     $        obs_type > max_obstype) then
            write(log_io,*)
     $           'MATCHUP_PREPARE: Invalid observation#',j
            write(log_io,'(1x,a,i5,a,i3,a,i3)')
     $           'Obstype (=',obs_type,
     $           ') < ', min_obstype,
     $           ' or > ',max_obstype
            call endrun
         endif

         obs_count(obs_type) = obs_count(obs_type) + 1

         min_report_len = min(min_report_len, report_len)
         max_report_len = max(max_report_len, report_len)
         avg_report_len = avg_report_len + report_len
         total_nbodies  = total_nbodies + nbodies

         min_seqno = min(min_seqno, obs_seqno)
         max_seqno = max(max_seqno, obs_seqno)

         min_body_len = min(min_body_len, body_len)
         max_body_len = max(max_body_len, body_len)

         jj = j + k_obs
         obs(jp_key_seqno,jj) = obs_seqno
         if (.not. single_report_mode) then
            obs(jp_key_ptr,jj) = i_ptrcma
         else
            obs(jp_key_ptr,jj) = cumul_report_len
            cumul_report_len   = cumul_report_len + report_len
         endif
         if (CCMA_FLAG) then
            obs(jp_key_len,jj)        = report_len
            obs(jp_key_owner_proc,jj) = myproc
            obs(jp_key_dest_proc,jj)  = 0
         endif
         
         if (.not. single_report_mode) then
            i_ptrcma = i_ptrcma + report_len
         endif
      enddo

      if (min_report_len > max_report_len) min_report_len = 0
      if (min_body_len   > max_report_len) min_body_len   = 0
      if (cmanobs > 0) avg_report_len = avg_report_len/cmanobs

      if (min_seqno > max_seqno) min_seqno = 0

      write(log_io,*)'MATCHUP_PREPARE: Minimum report length   =',
     $     min_report_len
      write(log_io,*)'                 Maximum report length   =',
     $     max_report_len
      write(log_io,*)'                 Average report length   =',
     $     avg_report_len
      write(log_io,*)'                 Minimum sequence number =',
     $     min_seqno
      write(log_io,*)'                 Maximum sequence number =',
     $     max_seqno
      write(log_io,*)'                 Minimum body length     =',
     $     min_body_len
      write(log_io,*)'                 Maximum body length     =',
     $     max_body_len
      write(log_io,*)'                 Total # of bodies       =',
     $     total_nbodies

      do j=min_obstype,max_obstype
         if (obs_count(j) > 0) then
            write(log_io,*)'              Obstype#',j,' : ',obs_count(j)
         endif
      enddo

      END SUBROUTINE matchup_prepare
