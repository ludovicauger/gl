      SUBROUTINE sort_prepare(     
     $     log_io, 
     $     cmalength, CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, global_nobs)



      USE PARCONST , ONLY : MIN_OBSTYPE,TEN_THOUSAND,ONE_MILLION,
     &            JP_BIGNUM
      USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_TIME,JP_KEY_OBSTYPE,
     &            JP_KEY_STATID_PART1,JP_KEY_STATID_PART2,
     &            jp_key_ptr, jp_key_len, jp_key_j
      USE YOMPARALLEL, ONLY : MYPROC   ,COLLECT_NODE
      USE YOMSTDIN , ONLY : NULOUT   ,TIMERANGE_CHECK,TIMECLUSTER_CHECK,
     &            NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,
     &            TIME_DELTA_4DVAR
      USE YOMWT    , ONLY : NWTMETHOD,NWT      ,WTSCALING,NWT1,NWT2,
     &            WT1      ,WT2
      USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD,TIME_SLOT_HHMMSS
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMONM   ,
     &            NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,
     &            NCMSID   ,NCMSID2  ,NCMSID3  ,NCMSID4  ,NCMSID5  ,
     &            NCMSID6  ,NCMSID7  ,NCMSID8  ,NCMLAT   ,NCMLON   ,
     &            NCDTBP   ,NCDTOC
      USE yomvirt, only : vnproc

      implicit none

      integer, intent(in) ::
     $     log_io,
     $     cmalength, cmanobs,
     $     dim1_obs, global_nobs

      REAL,    intent(in) ::  CMA_INPUT_ARRAY(:)
      INTEGER, intent(in) ::  CMA_INPUT_PTR(:)
      INTEGER, intent(out)::  obs(dim1_obs, global_nobs)
      INTEGER, intent(in) ::  k_obs
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "ref_time.h"
      END INTERFACE

       INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE        

      integer, parameter :: max_obstype    = JPMXOTP

      integer min_report_len, max_report_len, avg_report_len
      integer min_seqno, max_seqno
      integer min_body_len, max_body_len
      integer j, jj, jw, i_ptrcma, report_len, body_len, nbodies
      integer header_len, total_nbodies
      integer obs_seqno, obs_type, obs_subtype
      integer iodate, iotime, code_type
      integer latitude, longitude, weight
      integer obs_count(min_obstype:max_obstype)
      integer global_obs_count(min_obstype:max_obstype), nreps
      integer i_reftime, init_ref_time1, init_ref_time2
      integer min_date, min_time, min_ref
      integer max_date, max_time, max_ref
      real    rlat, rlon
      real    rmin_lat, rmax_lat
      real    rmin_lon, rmax_lon
      real    rweight, wtfactor, a, b, c, p, L
      integer N
      logical LL_wtfunc
      integer statid1, statid2
      integer replen(cmanobs)

c**   From radians to degrees
      real rad_to_deg, arg
!     rad_to_deg(arg) = 180.0D0 * arg / acos(-1.0D0)
      rad_to_deg(arg) = 57.295779513082323D0 * arg

      if (myproc == 1) write(NULOUT,*)'=== SORT_PREPARE ==='

c-----------------------------------------------------------------------
c**   Get reference time

      CALL ref_time(TIME_INIT_YYYYMMDD, 
     $              TIME_INIT_HHMMSS,
     $              init_ref_time1)
      CALL ref_time(TIME_SLOT_YYYYMMDD(NUM_TIME_SLOTS),
     $              TIME_SLOT_HHMMSS(NUM_TIME_SLOTS),
     $              init_ref_time2)

c-----------------------------------------------------------------------
c**   Initialize OBS-table

      obs(:,:) = 0

c--   No weight functioning if collecting things or WT-method  eq. 0
      LL_wtfunc = .not. (COLLECT_NODE > 0 .or. NWTMETHOD == 0
     $                                    .or. VNPROC    == 1)
      if (LL_wtfunc) then
         write(log_io,*)
     $   'SORT_PREPARE: A genuine weight functioning will be performed'
      else
         write(log_io,*)
     $   'SORT_PREPARE: A genuine weight functioning will be skipped'
      endif

      min_report_len = jp_bignum
      max_report_len = 0
      avg_report_len = 0
      
      min_seqno = jp_bignum
      max_seqno = 0

      min_body_len = jp_bignum
      max_body_len = 0

      total_nbodies = 0

      obs_count(:) = 0
      global_obs_count(:) = 0

      min_date =  jp_bignum
      min_time =  jp_bignum
      min_ref  =  jp_bignum
      max_date = -jp_bignum
      max_time = -jp_bignum
      max_ref  = -jp_bignum

      do j=1,cmanobs
         i_ptrcma = CMA_INPUT_PTR(j)
         report_len = CMA_INPUT_ARRAY(i_ptrcma + NCMRLN)
         replen(j) = report_len
         header_len = CMA_INPUT_ARRAY(i_ptrcma + NCMHLN)
         body_len   = CMA_INPUT_ARRAY(i_ptrcma + NCMBLN)
         nbodies    = CMA_INPUT_ARRAY(i_ptrcma + NCMNLV)
         body_len   = body_len * nbodies
         code_type  = CMA_INPUT_ARRAY(i_ptrcma + NCMOCH)
         code_type  = IBITS(code_type,NCDTBP,NCDTOC)

         if (report_len /= header_len + body_len) then
            write(log_io,*)
     $           'SORT_PREPARE: Invalid observation#',j
            write(log_io,*)
     $           'report_len not equal to header_len + body_len'
            call endrun
         endif

         obs_seqno  = CMA_INPUT_ARRAY(i_ptrcma + NCMONM)
         obs_type   = CMA_INPUT_ARRAY(i_ptrcma + NCMOTP)

         if ( obs_type < min_obstype .or. 
     $        obs_type > max_obstype) then
            write(log_io,*)
     $           'SORT_PREPARE: Invalid observation#',j
            write(log_io,'(1x,a,i5,a,i3,a,i3)')
     $           'Obstype (=',obs_type,
     $           ') < ', min_obstype,
     $           ' or > ',max_obstype
            call endrun
         endif

         obs_count(obs_type) = obs_count(obs_type) + 1

         iodate     = CMA_INPUT_ARRAY(i_ptrcma + NCMDAT)
         iotime     = CMA_INPUT_ARRAY(i_ptrcma + NCMETM)

         CALL ref_time(iodate, iotime, i_reftime)

         if (TIMERANGE_CHECK) then
            if ( i_reftime < init_ref_time1 .or.
     $           i_reftime > init_ref_time2 ) then
               write(log_io,*)
     $         'SORT_PREPARE: Observation time out of range '//
     $         'obs. seqno',obs_seqno,', j=',j
               write(log_io,*)
     $         '              Start date & time : ',
     $              TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS
               write(log_io,*)
     $         '              No. of time slots : ',
     $              NUM_TIME_SLOTS
               write(log_io,*)
     $         '              Time delta / slot : ',
     $              TIME_DELTA_4DVAR
               write(log_io,*)
     $         '              Obs.  date & time : ',
     $              iodate, iotime
               call endrun
            endif
         endif

         if (TIMECLUSTER_CHECK) then
c-----------------------------------------------------------------------
            statid1 = int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID))
            statid1 = 256*statid1 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID2))
            statid1 = 256*statid1 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID3))
            statid1 = 256*statid1 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID4))

            statid2 = int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID5))
            statid2 = 256*statid2 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID6))
            statid2 = 256*statid2 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID7))
            statid2 = 256*statid2 + 
     $           int(CMA_INPUT_ARRAY(i_ptrcma + NCMSID8))
         endif

         i_reftime = i_reftime - init_ref_time1

         if (i_reftime < min_ref) then
            min_date = iodate
            min_time = iotime
            min_ref  = i_reftime
         endif

         if (i_reftime > max_ref) then
            max_date = iodate
            max_time = iotime
            max_ref  = i_reftime
         endif

         min_report_len = min(min_report_len, report_len)
         max_report_len = max(max_report_len, report_len)
         avg_report_len = avg_report_len + report_len
         total_nbodies  = total_nbodies + nbodies

         min_seqno = min(min_seqno, obs_seqno)
         max_seqno = max(max_seqno, obs_seqno)

         min_body_len = min(min_body_len, body_len)
         max_body_len = max(max_body_len, body_len)

c--   Weight calculation (bypass it if LL_wtfunc == .FALSE.)
         rweight = report_len

         if (LL_wtfunc) then

         select case (NWTMETHOD)

         case (100)
            wtfactor = 1
            rweight = wtfactor

         case (107)
            if (obs_type == 7) then
               wtfactor = max(2,nbodies) ! If nbodies = 1 or 2, then no performance diffs
            else
               wtfactor = 1
            endif
            rweight = wtfactor

         case (1:5)
            wtfactor = 1
            if (NWT1 >= 1 .and. NWT2 >= 1) then
               do jw=1,NWT
                  if (WT1(1,jw) == -1 .or. WT1(1,jw) == obs_type)then
                     if (NWTMETHOD == 1) then
                        a = report_len
                        wtfactor = WTSCALING * WT2(1,jw) * a
                     else if (NWTMETHOD == 2) then
                        N = nbodies
                        wtfactor = WTSCALING * WT2(1,jw) * N
                     else if (NWTMETHOD == 3 .and. NWT2 >= 5) then
                        a = WT2(1,jw) 
                        b = WT2(2,jw)
                        c = WT2(3,jw)
                        p = WT2(4,jw)
                        L = WT2(5,jw)
                        N = nbodies
                        wtfactor = WTSCALING * 
     $                       (a + b * p * L + c * (N - p * L))
                     else if (NWTMETHOD == 4 .and. NWT2 >= 2) then
                        a = WT2(1,jw) 
                        b = WT2(2,jw)
                        N = nbodies
                        wtfactor = WTSCALING * (a + b * N)
                     else if (NWTMETHOD == 5) then
                        wtfactor = obs_type
                     else
                        wtfactor = 0
                     endif
                     exit       ! do jw=1,NWT
                  endif
               enddo
            endif
            rweight = wtfactor

         case (101:105)
            wtfactor = 1
            if (NWT1 >= 2 .and. NWT2 >= 1) then
               do jw=1,NWT
                  if ( (WT1(1,jw) == -1 .or. WT1(1,jw) == obs_type)
     $                 .and.
     $                 (WT1(2,jw) == -1 .or. WT1(2,jw) == code_type)
     $                 ) then
                     if (NWTMETHOD == 101) then
                        a = report_len
                        wtfactor = WTSCALING * WT2(1,jw) * a
                     else if (NWTMETHOD == 102) then
                        N = nbodies
                        wtfactor = WTSCALING * WT2(1,jw) * N
                     else if (NWTMETHOD == 103 .and. NWT2 >= 5) then
                        a = WT2(1,jw) 
                        b = WT2(2,jw)
                        c = WT2(3,jw)
                        p = WT2(4,jw)
                        L = WT2(5,jw)
                        N = nbodies
                        wtfactor = WTSCALING * 
     $                       (a + b * p * L + c * (N - p * L))
                     else if (NWTMETHOD == 104 .and. NWT2 >= 2) then
                        a = WT2(1,jw) 
                        b = WT2(2,jw)
                        N = nbodies
                        wtfactor = WTSCALING * (a + b * N)
                     else if (NWTMETHOD == 105) then
                        wtfactor = obs_type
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
         obs(jp_key_seqno,jj) = obs_seqno
         obs(jp_key_proc,jj)  = weight * ten_thousand + myproc
         obs(jp_key_obstype,jj) = 
     $        obs_type * ten_thousand + code_type

         if (TIMECLUSTER_CHECK) then
            obs(jp_key_statid_part1,jj) = statid1
            obs(jp_key_statid_part2,jj) = statid2
         endif

         obs(jp_key_time,jj)  = i_reftime

         if (jp_key_j > 0) obs(jp_key_j,jj) = j
      enddo

      if (NWTMETHOD ==   5 .or. NWTMETHOD == 105) then
         global_obs_count(:) = obs_count(:)

         CALL global('SUM',log_io, 
     $        global_obs_count, size(global_obs_count), -1)

         do j=1,cmanobs
            jj = j + k_obs

            weight = obs(jp_key_proc,jj)/ten_thousand
            obs_type = weight
            nreps = global_obs_count(obs_type)

            rweight = 0

            if (NWTMETHOD == 5) then
               if (NWT1 >= 1 .and. NWT2 >= 2) then
                  do jw=1,NWT
                     if ((WT1(1,jw) == -1 .or. 
     $                    WT1(1,jw) == obs_type)
     $                    ) then
                        a = WT2(1,jw)
                        b = WT2(2,jw)
                        rweight = a + b * nreps
                        exit    ! do jw=1,NWT
                     endif
                  enddo
               else
                  rweight = nreps
               endif
           
            else if (NWTMETHOD == 105) then
               if (NWT1 >= 2 .and. NWT2 >= 2) then
                  do jw=1,NWT
                     if ((WT1(1,jw) == -1 .or. 
     $                    WT1(1,jw) == obs_type)
     $              .and.(WT1(2,jw) == -1 .or.
     $                    WT1(2,jw) == code_type)
     $                 ) then
                        a = WT2(1,jw)
                        b = WT2(2,jw)
                        rweight = a + b * nreps
                        exit    ! do jw=1,NWT
                     endif
                  enddo
               else
                  rweight = nreps
               endif

            endif

c--   The following should NEVER have divide-by-zero since
c     we have now at least one obs. of this type !

            rweight = (WTSCALING * rweight) / nreps

            weight = nint(rweight)
            weight = max(0,min(weight,jp_bignum/ten_thousand - 1))

            obs(jp_key_proc,jj)  = weight * ten_thousand + myproc
         enddo
      endif

      rmin_lat  =  jp_bignum
      rmax_lat  = -jp_bignum
      rmin_lon  =  jp_bignum
      rmax_lon  = -jp_bignum

      do j=1,cmanobs
         i_ptrcma = CMA_INPUT_PTR(j)

         rlat       = rad_to_deg(CMA_INPUT_ARRAY(i_ptrcma + NCMLAT))
         rlon       = rad_to_deg(CMA_INPUT_ARRAY(i_ptrcma + NCMLON))
         rmin_lat = min(rmin_lat, rlat)
         rmin_lon = min(rmin_lon, rlon)
         rmax_lat = max(rmax_lat, rlat)
         rmax_lon = max(rmax_lon, rlon)

         latitude   = nint(one_million * rlat)
         longitude  = nint(one_million * rlon)

         jj = j + k_obs
         obs(jp_key_lat,jj)  = latitude
         obs(jp_key_lon,jj)  = longitude
         obs(jp_key_ptr, jj) = i_ptrcma
         obs(jp_key_len, jj) = replen(j)
      enddo
      
      if (min_report_len > max_report_len) min_report_len = 0
      if (min_body_len   > max_report_len) min_body_len   = 0
      if (cmanobs > 0) avg_report_len = avg_report_len/cmanobs

      if (min_seqno > max_seqno) min_seqno = 0

      write(log_io,*)'SORT_PREPARE: Minimum report length   =',
     $     min_report_len
      write(log_io,*)'              Maximum report length   =',
     $     max_report_len
      write(log_io,*)'              Average report length   =',
     $     avg_report_len
      write(log_io,*)'              Minimum sequence number =',
     $     min_seqno
      write(log_io,*)'              Maximum sequence number =',
     $     max_seqno
      write(log_io,*)'              Minimum body length     =',
     $     min_body_len
      write(log_io,*)'              Maximum body length     =',
     $     max_body_len
      write(log_io,*)'              Total # of bodies       =',
     $     total_nbodies

      if (cmanobs > 0) then
         write(log_io,'(1x,a,f7.2)')
     $        '              Smallest latitude       =',
     $        rmin_lat
         write(log_io,'(1x,a,f7.2)')
     $        '              Smallest longitude      =',
     $        rmin_lon
         write(log_io,'(1x,a,f7.2)')
     $        '              Largest  latitude       =',
     $        rmax_lat
         write(log_io,'(1x,a,f7.2)')
     $        '              Largest  longitude      =',
     $        rmax_lon
         write(log_io,'(1x,a,i12.8,2x,i8.6," : Reftime=",i12)')
     $        '              Minimum date & time     =',
     $        min_date, min_time, min_ref
         write(log_io,'(1x,a,i12.8,2x,i8.6," : Reftime=",i12)')
     $        '              Maximum date & time     =',
     $        max_date, max_time, max_ref
      endif

      do j=min_obstype,max_obstype
         if (obs_count(j) > 0) then
            write(log_io,*)'              Obstype#',j,' : ',obs_count(j)
         endif
      enddo

      END SUBROUTINE sort_prepare
