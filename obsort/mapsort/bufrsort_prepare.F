      SUBROUTINE bufrsort_prepare(     
     $     log_io, 
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     num_cmplist, BUFR_CMPLIST,
     $     obs, dim1_obs, k_obs, global_nobs)


      USE PARCONST , ONLY : MIN_OBSTYPE_BUFR,MAX_OBSTYPE_BUFR,
     &            TEN_THOUSAND,ONE_MILLION,JP_BIGNUM
      USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_TIME,JP_KEY_J ,JP_KEY_OBSTYPE
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE,
     &            NPROCA   ,NPROCB
      USE YOMSTDIN , ONLY : NULOUT
      USE YOMWT    , ONLY : NWTMETHOD,NWT      ,WTSCALING,NWT1,NWT2,WT1
      USE YOMSEQNO , ONLY : NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST

      implicit none

      integer, intent(in) ::
     $     log_io,
     $     dim1_obs, global_nobs

      integer, intent(in)  :: bufrlength, bufrnobs
      integer, intent(in)  :: BUFR_INPUT_ARRAY(:)
      integer, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
      integer, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
      integer, intent(in)  :: num_cmplist
      integer, intent(out) :: BUFR_CMPLIST(num_cmplist, bufrnobs)
      INTEGER, intent(out) :: obs(dim1_obs, global_nobs)
      INTEGER, intent(in)  :: k_obs
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "crack_bufr_hdr.h"
#include "endrun.h"
#include "allocate_msg.h"
#include "memory_usage.h"
      END INTERFACE

      integer min_report_len, max_report_len, avg_report_len
      integer min_body_len, max_body_len
      integer j, jj, jjj, jw, report_len, body_len, nbodies
      integer header_len, total_nbodies
      integer obs_seqno, obs_type,      obs_subtype
      integer          t_obs_type(1), t_obs_subtype(1), t_nbodies(1)
      integer weight
      integer obs_count(min_obstype_bufr:max_obstype_bufr)
      real    rweight, wtfactor, a
      logical LL_wtfunc
      integer latitude, longitude, x
      integer dA, dB, jPE, jlatbox, jlonbox
      latitude(x)  = ((jlatbox-1)*dA - 90)*one_million + x
      longitude(x) = ((jlonbox-1)*dB -179)*one_million + x

      if (myproc == 1) write(NULOUT,*)'=== BUFRSORT_PREPARE ==='

c-----------------------------------------------------------------------
c**   Initialize OBS-table

      obs(:,:) = 0

c-----------------------------------------------------------------------
c**   Initialize the sequence number table (if available)

      if (NUM_CMP_SEQNO_LIST > 0) then
         jjj = NUM_CMP_SEQNO_LIST - bufrnobs
         do j=1,bufrnobs
            jjj = jjj + 1
            BUFR_CMPLIST(num_cmplist, j) = CMP_SEQNO_LIST(jjj, 1)
         enddo
      endif

c-----------------------------------------------------------------------
c**   Initialize variables for unique latitude,longitude generator

      dA = 180/nprocA
      dB = 360/nprocB

c-----------------------------------------------------------------------
c--   No weight functioning if collecting things or WT-method eq. 0
      LL_wtfunc = .not. (COLLECT_NODE > 0 .or. NWTMETHOD == 0 
     $                                    .or. NPROC     == 1)
      if (LL_wtfunc) then
         write(log_io,*)
     $'BUFRSORT_PREPARE: A genuine weight functioning will be performed'
      else
         write(log_io,*)
     $'BUFRSORT_PREPARE: A genuine weight functioning will be skipped'
      endif

c-----------------------------------------------------------------------

      min_report_len = jp_bignum
      max_report_len = 0
      avg_report_len = 0
      
      min_body_len = jp_bignum
      max_body_len = 0

      total_nbodies = 0

      obs_count(:) = 0

      if (NUM_CMP_SEQNO_LIST > 0) then
         jjj = NUM_CMP_SEQNO_LIST - bufrnobs
      else
         jjj = 0
      endif

      obs_seqno = 0
      do j=1,bufrnobs
         report_len = BUFR_INPUT_LEN(j)
         header_len = 0
         body_len   = 1

         if (NUM_CMP_SEQNO_LIST > 0) then
            jjj = jjj + 1
            obs_type    = CMP_SEQNO_LIST(jjj,2)
            obs_subtype = CMP_SEQNO_LIST(jjj,3)
            nbodies     = CMP_SEQNO_LIST(jjj,4)
         else
            CALL crack_bufr_hdr(
     $           log_io, 1, j-1,
     $           BUFR_INPUT_LEN(j:j), BUFR_INPUT_PTR(j:j), 
     $           BUFR_INPUT_ARRAY, 
     $           t_obs_type, t_obs_subtype, t_nbodies)
            obs_type    = t_obs_type(1)
            obs_subtype = t_obs_subtype(1)
            nbodies     = t_nbodies(1)
         endif

         body_len   = body_len * nbodies

         if ( obs_subtype < min_obstype_bufr .or. 
     $        obs_subtype > max_obstype_bufr) then
            write(log_io,*)
     $           'BUFRSORT_PREPARE: Invalid observation#',j
            write(log_io,'(1x,a,i5,a,i3,a,i3)')
     $           'Obs_subtype (=',obs_subtype,
     $           ') < ', min_obstype_bufr,
     $           ' or > ',max_obstype_bufr
            call endrun
         endif

         obs_count(obs_subtype) = obs_count(obs_subtype) + 1

         min_report_len = min(min_report_len, report_len)
         max_report_len = max(max_report_len, report_len)
         avg_report_len = avg_report_len + report_len
         total_nbodies  = total_nbodies + nbodies

         min_body_len = min(min_body_len, body_len)
         max_body_len = max(max_body_len, body_len)

c--   Weight calculation (bypass it if LL_wtfunc == .FALSE.)

         rweight = body_len

         if (LL_wtfunc) then

         select case (NWTMETHOD)

         case (100)
            wtfactor = 1
            rweight = wtfactor

         case (1:2)
            wtfactor = 1
            if (NWT1 >= 1 .and. NWT2 >= 1) then
               do jw=1,NWT
                  if (WT1(1,jw) == -1 .or. WT1(1,jw) == obs_subtype)then
c--   Note: ------------------------------------------------^^^
                     if (NWTMETHOD == 1) then
                        a = report_len
                        wtfactor = WTSCALING * a
                     else if (NWTMETHOD == 2) then
                        a = nbodies
                        wtfactor = WTSCALING * a
                     else
                        wtfactor = 0
                     endif
                     exit       ! do jw=1,NWT
                  endif
               enddo
            endif
            rweight = wtfactor
         case (101:102)
            wtfactor = 1
            if (NWT1 >= 2 .and. NWT2 >= 1) then
               do jw=1,NWT
                  if ((WT1(1,jw) == -1 .or. 
     $                 WT1(1,jw) == obs_subtype) .and.
c--   Note: ----------------------------^^^
     $                (WT1(2,jw) == -1 .or.
     $                 WT1(2,jw) == obs_type)) then
                     if (NWTMETHOD == 1) then
                        a = report_len
                        wtfactor = WTSCALING * a
                     else if (NWTMETHOD == 2) then
                        a = nbodies
                        wtfactor = WTSCALING * a
                     else
                        wtfactor = 0
                     endif
                     exit       ! do jw=1,NWT
                  endif
               enddo
            endif
            rweight = wtfactor
         end select

         endif

         weight = nint(rweight)
         weight = max(0,min(weight,jp_bignum/ten_thousand - 1))

         jj = j + k_obs

         BUFR_CMPLIST(1,j) = report_len
         if (NUM_CMP_SEQNO_LIST > 0) then
            BUFR_CMPLIST(2,j) = nbodies
c--         BUFR_CMPLIST(num_cmplist,j) := sequence_number ! Already stored !
            obs_seqno = BUFR_CMPLIST(num_cmplist, j)
         else
            obs_seqno = obs_seqno + 1
         endif

         jPE = mod(j-1,nproc) + 1
         jlatbox = mod(jPE-1,nprocA) + 1
         jlonbox = (jPE-1)/nprocA + 1

         obs(jp_key_lat,jj)   = latitude(jj)
         obs(jp_key_lon,jj)   = longitude(jj)

#ifdef DEBUG
         write(log_io,1996) 
     $        j, obs_seqno, jPE, jlatbox, jlonbox,
     $        obs(jp_key_lat,jj), obs(jp_key_lon,jj)
 1996    format(1x,i6,i12,3i5,2i12)
#endif

         obs(jp_key_seqno,jj) = obs_seqno
         obs(jp_key_proc,jj)  = weight * ten_thousand + myproc
         obs(jp_key_j,jj)     = j
         obs(jp_key_time,jj)  = 0
         obs(jp_key_obstype,jj) = obs_subtype * ten_thousand + obs_type
      enddo

      if (min_report_len > max_report_len) min_report_len = 0
      if (min_body_len   > max_report_len) min_body_len   = 0
      if (bufrnobs > 0) avg_report_len = avg_report_len/bufrnobs

      write(log_io,*)
     $     'BUFRSORT_PREPARE: Minimum message length   =',
     $     min_report_len
      write(log_io,*)
     $     '                  Maximum message length   =',
     $     max_report_len
      write(log_io,*)
     $     '                  Average message length   =',
     $     avg_report_len
      write(log_io,*)
     $     '                  Minimum no. of subsets   =',
     $     min_body_len
      write(log_io,*)
     $     '                  Maximum no. of subsets   =',
     $     max_body_len
      write(log_io,*)
     $     '                  Total # of subsets       =',
     $     total_nbodies

      do j=min_obstype_bufr,max_obstype_bufr
         if (obs_count(j) > 0) then
            write(log_io,*)' BUFR obs. subtype#',j,' : ',obs_count(j)
         endif
      enddo

      END SUBROUTINE bufrsort_prepare


