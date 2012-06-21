      SUBROUTINE vmatchup_prepare(     
     $     log_io, 
     $     cmanobs,
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     obs_vcma, dim1_obs, global_nobs)

      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC, JP_KEY_PROC
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSTDIN , ONLY : NULOUT
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMHDR , ONLY : NCMRLN,NCMONM
      USE YOMNUMC  , ONLY : NMDI

      implicit none

      integer, intent(in) ::
     $     log_io,
     $     cmanobs,
     $     dim1_obs, global_nobs

      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(in) ::  CMA_INPUT_PTR(:)
      INTEGER, intent(out)::  obs_vcma(dim1_obs, global_nobs)
! === END OF INTERFACE BLOCK ===

      INTERFACE COLLECT
#include "int_collect.h"
      END INTERFACE

      INTERFACE
#include "print_obs.h"
      END INTERFACE

      integer j, i_ptrcma, report_len, seqno
      integer number_of_obs, k_obs, root
      character(len=11) title(5)

      title(:) = ' '

      title(1) = '      Seqno'
      title(2) = 'CMA-pointer'
      title(3) = 'Report len.'
      title(4) = '      Owner'
      title(5) = '<undefined>'

      if (myproc == 1) write(NULOUT,*)'=== VMATCHUP_PREPARE ==='

c-----------------------------------------------------------------------
c**   Initialize OBS_VCMA-table

      obs_vcma(:,:) = 0

      write(log_io,*)
     $     'VMATCHUP_PREPARE: cmanobs=',cmanobs,
     $     ', global_nobs=',global_nobs

      do j=1,cmanobs
         i_ptrcma = CMA_INPUT_PTR(j)
         report_len = CMA_INPUT_ARRAY(i_ptrcma + NCMRLN)
         seqno = CMA_INPUT_ARRAY(i_ptrcma + NCMONM)
         obs_vcma(JP_KEY_SEQNO     , j) = seqno
         obs_vcma(JP_KEY_PTR       , j) = i_ptrcma
         obs_vcma(JP_KEY_LEN       , j) = report_len
         obs_vcma(JP_KEY_OWNER_PROC, j) = MYPROC
         obs_vcma(JP_KEY_PROC      , j) = NMDI
      enddo

#ifdef DEBUG
      CALL print_obs(log_io, -1,
     $     '*** Local OBS_VCMA after initialization ***',
     $     obs_vcma, dim1_obs, cmanobs,
     $     title)
      call flush(log_io)
#endif

      number_of_obs = cmanobs
      k_obs = 0
      root = -1

      write(log_io,*)
     $     'VMATCHUP_PREPARE:  number_of_obs[in]=',number_of_obs

      CALL collect(log_io, 
     $     obs_vcma, dim1_obs, global_nobs,
     $     k_obs, number_of_obs,
     $     root)

      write(log_io,*)
     $     'VMATCHUP_PREPARE: number_of_obs[out]=',number_of_obs

#ifdef DEBUG
      CALL print_obs(log_io, -1,
     $     '*** Glocal OBS_VCMA after initialization ***',
     $     obs_vcma, dim1_obs, global_nobs,
     $     title)
      call flush(log_io)
#endif

      if (number_of_obs /= global_nobs) then
         write(log_io,*)
     $        "*** Error in VMATCHUP_PREPARE: '//
     $        '# of obs. & max. # of obs. don't agree"
         write(log_io,*)"     # of obs. =",number_of_obs
         write(log_io,*)"max. # of obs. =",global_nobs
         CALL endrun
      endif

      END SUBROUTINE vmatchup_prepare
