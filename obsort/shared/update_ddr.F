      SUBROUTINE update_ddr(
     $     log_io, 
     $     update_timeslot_section,
     $     ddrlength, 
     $     cmalength, cmanobs,
     $     CMA_DDRS, CMA_ARRAY)


      USE PARCONST , ONLY : MIN_OBSTYPE,NW_LAT   ,NW_LON   ,SE_LAT   ,
     &            SE_LON
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,
     &            TIME_INIT_HHMMSS,TIME_DELTA_4DVAR,BACKWARD_TIME,
     &            FORWARD_TIME,MAXREPLEN
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMPER   , ONLY : PER_TSLOT_OBSTYPE_LOCAL,TIME_SLOT_YYYYMMDD,
     &            TIME_SLOT_HHMMSS,TIME_SLOT_DATALEN,TIME_SLOT_NOBS,
     &            TIME_SLOT_WEIGHT,TIME_SLOT_PART_CORNERS
      USE PARCMA   , ONLY : JPMXOTP  ,JPXSATS
      USE YOMCMA   , ONLY : NMXSATS
      USE YOMCMDDR , ONLY : NLENCD1  ,NCD1CT   ,NCD1CD   ,NCD1OT   ,
     &            NCD1OD   ,NCD1DR   ,NCD1MR   ,NCD1RM   ,NCD1MOT  ,
     &            NCD1TO   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,
     &            NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,
     &            NCD1SC   ,NCD1NRR  ,NCD1NSSM ,NCD1AL   ,NTSL_STEPSIZE,
     &            NCD1TSL_WORDS,NCD1TSL_INIT_DATE,NCD1TSL_INIT_TIME,
     &            NCD1TSL_BACKWARD_TIME,NCD1TSL_FORWARD_TIME,
     &            NCD1TSL_TIME_DELTA,NCD1TSL_NUMSLOTS,
     &            NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,NCD1TSL_END_TIME,
     &            NCD1TSL_DATALEN,NCD1TSL_NOBS,NCD1TSL_WEIGHT,
     &            NCD1TSL_NWLAT,NCD1TSL_NWLON,NCD1TSL_SELAT,
     &            NCD1TSL_SELON,NCD1TSL_OBSTYPE1,NCD1TSL_OBSTYPE2,
     &            NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,NCD1TSL_OBSTYPE5,
     &            NCD1TSL_OBSTYPE6,NCD1TSL_OBSTYPE7,NCD1TSL_OBSTYPE8,
     &            NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10,NCD2SAI1 ,
     &            NCD2SAT1 ,NCD2SAI2 ,NCD2SAT2 ,NCD2SAI3 ,NCD2SAT3 ,
     &            NCD2SAI4 ,NCD2SAT4 ,NCD2SAI5 ,NCD2SAT5 ,NCD2SAI6 ,
     &            NCD2SAT6
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCMSID   ,
     &            NCMSID2  ,NCMSID3  ,NCMSID4  ,NCMSID5  ,NCMSID6  ,
     &            NCMSID7  ,NCMSID8  ,NCDTBP   ,NCDTOC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMNUMC  , ONLY : NMDI

      implicit none
      logical, intent(in) :: update_timeslot_section
      integer, intent(in) :: log_io, ddrlength, cmalength, cmanobs
      real,    intent(inout) :: CMA_DDRS(:, 0:)
      real,    intent(in) :: CMA_ARRAY(:)
! === END OF INTERFACE BLOCK ===




      INTERFACE
#include "add_satellite.h"
#include "date.h"
#include "clock.h"
#include "endrun.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "real_global.h"
      END INTERFACE

      integer max_report_len
      integer, parameter :: p_ddr1 = 0
      integer p_ddr2
      integer report_len, obs_type, j, tslot, i_ptrcma
      integer SATEM_NONRAD, SATEM_RAD, SATEM_SSMI, code_type
      integer NANDAT, NANTIM
      integer current_CCCC, next_CCCC
      integer analysis_YY, creation_YY
      real ZTIME, ZDATE
      integer Creation_Time, Creation_Date
      character CLTIM*8, CLTIME*6
      character CLDAT*8, CLDATE*6

      integer, parameter :: max_obstype    = JPMXOTP
      integer, parameter :: max_satellites = JPXSATS
      integer               num_satellites
      integer, parameter :: max_statid_len = 8

      integer, parameter :: real_datatype = 2  ! REAL in the MPE-lib

      integer nobs(max_obstype)
      integer num_sat
      integer  sat_id(max_satellites)
      integer nsat   (max_satellites)

      integer ICD2SAI(max_satellites)
      integer ICD2SAT(max_satellites)
      integer ICMSID(max_statid_len)

      integer ICD1TSL_TIMESLOT_NO(NUM_TIME_SLOTS)
      integer ICD1TSL_END_DATE(NUM_TIME_SLOTS)
      integer ICD1TSL_END_TIME(NUM_TIME_SLOTS)
      integer ICD1TSL_DATALEN(NUM_TIME_SLOTS)
      integer ICD1TSL_NOBS(NUM_TIME_SLOTS)
      integer ICD1TSL_WEIGHT(NUM_TIME_SLOTS)
      integer ICD1TSL_NWLAT(NUM_TIME_SLOTS)
      integer ICD1TSL_NWLON(NUM_TIME_SLOTS)
      integer ICD1TSL_SELAT(NUM_TIME_SLOTS)
      integer ICD1TSL_SELON(NUM_TIME_SLOTS)
      integer ICD1TSL_OBSTYPE(max_obstype, NUM_TIME_SLOTS)
      integer STEPSIZE
      integer bck_time, fwd_time
      integer init_ref_time, nan_ref_time, finish_ref_time

      real local_DDR(size(CMA_DDRS,dim=1))

      if (myproc == 1) write(NULOUT,*)'=== UPDATE_DDR ==='

c-----------------------------------------------------------------------

      write(log_io,*)'UPDATE_DDR: ddrlength, cmalength, cmanobs=',
     $     ddrlength, cmalength, cmanobs

c-----------------------------------------------------------------------
c**   Get reasonable defaults from proc#1

      local_DDR(:) = 0
      if (myproc == 1) local_DDR(:) = CMA_DDRS(:,1)

      CALL global('SUM', log_io, local_DDR, size(local_DDR), -1)

      max_report_len = 0
c--   p_ddr1 = 0  ! A constant
      p_ddr2 = NLENCD1
      nobs(:) = 0
      SATEM_NONRAD = 0
      SATEM_RAD = 0
      SATEM_SSMI = 0
      num_sat = 0
      sat_id(:) = 0
      nsat(:) = 0

      num_satellites = max(0,min(max_satellites,NMXSATS))

      ICD2SAI(1) = NCD2SAI1
      ICD2SAI(2) = NCD2SAI2
      ICD2SAI(3) = NCD2SAI3
      ICD2SAI(4) = NCD2SAI4
      ICD2SAI(5) = NCD2SAI5
      ICD2SAI(6) = NCD2SAI6

      ICD2SAT(1) = NCD2SAT1
      ICD2SAT(2) = NCD2SAT2
      ICD2SAT(3) = NCD2SAT3
      ICD2SAT(4) = NCD2SAT4
      ICD2SAT(5) = NCD2SAT5
      ICD2SAT(6) = NCD2SAT6

      ICMSID(1)  = NCMSID
      ICMSID(2)  = NCMSID2
      ICMSID(3)  = NCMSID3
      ICMSID(4)  = NCMSID4
      ICMSID(5)  = NCMSID5
      ICMSID(6)  = NCMSID6
      ICMSID(7)  = NCMSID7
      ICMSID(8)  = NCMSID8

c-----------------------------------------------------------------------
c**   Get date & time

      CALL clock(ZTIME)
c--   WRITE(CLTIM  ,'(A8)') ZTIME
      CLTIM = transfer(ZTIME, CLTIM)
      CLTIME            =  CLTIM  (1:2)//CLTIM  (4:5)//CLTIM  (7:8)
      READ(CLTIME ,'(I6)') Creation_Time

      CALL date(ZDATE)
c--   WRITE(CLDAT  ,'(A8)') ZDATE
      CLDAT = transfer(ZDATE, CLDAT)
      CLDATE            =  CLDAT  (7:8)//CLDAT  (1:2)//CLDAT  (4:5)
      READ(CLDATE ,'(I6)') Creation_Date

      NANDAT = local_DDR(p_ddr1 + NCD1OD)
      current_CCCC  = (NANDAT/1000000) * 100
      next_CCCC     = (NANDAT/1000000 + 1) * 100
      analysis_YY   = mod(NANDAT/10000,100)
      creation_YY   = mod(Creation_Date/10000,100)

      if (creation_YY >= analysis_YY) then
         Creation_Date = current_CCCC*10000 + Creation_Date
      else
         Creation_Date = next_CCCC*10000 + Creation_Date
      endif

      local_DDR(p_ddr1 + NCD1CT)   = Creation_Time
      local_DDR(p_ddr1 + NCD1CD)   = Creation_Date

c-----------------------------------------------------------------------
c**   Gather information for DDR

      i_ptrcma = 0
      do j=1,cmanobs
         report_len = CMA_ARRAY(i_ptrcma + NCMRLN)
         max_report_len = max(max_report_len, report_len)

         if (i_ptrcma + report_len > cmalength) exit ! do j=1,cmanobs

         obs_type   = CMA_ARRAY(i_ptrcma + NCMOTP)

         if ( obs_type < min_obstype .or. 
     $        obs_type > max_obstype) then
            write(log_io,*)'UPDATE_DDR: Invalid obs_type=',obs_type,
     $           ' found at obs#',j
            exit                ! do j=1,cmanobs
         endif

         nobs(obs_type) = nobs(obs_type) + 1

         if (obs_type == NSATEM) then
            code_type  = CMA_ARRAY(i_ptrcma + NCMOCH)
            code_type  = IBITS(code_type,NCDTBP,NCDTOC)

            if (code_type == NSTMCD .or. code_type == NSTOVS) then
               SATEM_NONRAD = SATEM_NONRAD + 1
            else if (code_type == NGTHR2 .or. code_type == NGTHR1) then
               SATEM_RAD    = SATEM_RAD + 1
            else if (code_type == NSSMI )                     then
               SATEM_SSMI   = SATEM_SSMI + 1
            else
               write(log_io,*)'UPDATE_DDR: Invalid SATEM code_type=',
     $              ' found at obs#',j
               exit                ! do j=1,cmanobs
            endif

            CALL add_satellite(
     $           log_io,
     $           CMA_ARRAY(i_ptrcma + ICMSID(1):
     $                     i_ptrcma + ICMSID(max_statid_len)),
     $           num_sat,
     $           sat_id(1:num_satellites), nsat)

            if (num_sat > num_satellites) exit ! do j=1,cmanobs
         endif

         i_ptrcma = i_ptrcma + report_len
      enddo

      if (i_ptrcma /= cmalength) then
         write(log_io,*)'UPDATE_DDR: Invalid CMA output array'
         write(log_io,*)'            i_ptrcma =',i_ptrcma
         write(log_io,*)'            cmalength=',cmalength
         write(log_io,*)'            cmanobs  =',cmanobs
         call endrun
      endif
      
      local_DDR(p_ddr1 + NCD1DR)   = cmanobs
      local_DDR(p_ddr1 + NCD1MR)   = max_report_len
      local_DDR(p_ddr1 + NCD1RM)   = max_report_len
c---  local_DDR(p_ddr1 + NCD1TM)   = NUM_TIME_SLOTS
      local_DDR(p_ddr1 + NCD1MOT)  = max_obstype
      local_DDR(p_ddr1 + NCD1TO)   = cmanobs
      local_DDR(p_ddr1 + NCD1NSY)  = nobs(NSYNOP)
      local_DDR(p_ddr1 + NCD1NAI)  = nobs(NAIREP)
      local_DDR(p_ddr1 + NCD1NSA)  = nobs(NSATOB)
      local_DDR(p_ddr1 + NCD1NDB)  = nobs(NDRIBU)
      local_DDR(p_ddr1 + NCD1NTE)  = nobs(NTEMP)
      local_DDR(p_ddr1 + NCD1NPI)  = nobs(NPILOT)
      local_DDR(p_ddr1 + NCD1NSM)  = SATEM_NONRAD
      local_DDR(p_ddr1 + NCD1NT)   = SATEM_RAD
      local_DDR(p_ddr1 + NCD1NPA)  = nobs(NPAOB)
      local_DDR(p_ddr1 + NCD1SC)   = nobs(NSCATT)
      local_DDR(p_ddr1 + NCD1NRR)  = nobs(NRARAD)
      local_DDR(p_ddr1 + NCD1AL)   = cmalength


c--   Update timeslot records in DDR#1

      if (update_timeslot_section) then

      local_DDR(p_ddr1 + NCD1TSL_NUMSLOTS)   = NUM_TIME_SLOTS

      STEPSIZE = local_DDR(p_ddr1 + NCD1TSL_WORDS)
      if (STEPSIZE == NMDI) STEPSIZE = NTSL_STEPSIZE
      local_DDR(p_ddr1 + NCD1TSL_WORDS) = STEPSIZE

      local_DDR(p_ddr1 + NCD1TSL_INIT_DATE)  = TIME_INIT_YYYYMMDD
      local_DDR(p_ddr1 + NCD1TSL_INIT_TIME)  = TIME_INIT_HHMMSS
      local_DDR(p_ddr1 + NCD1TSL_TIME_DELTA) = TIME_DELTA_4DVAR

      bck_time = BACKWARD_TIME
      fwd_time = FORWARD_TIME

      if (bck_time == NMDI .or. fwd_time == NMDI) then

         CALL ref_time(
     $        TIME_INIT_YYYYMMDD, 
     $        TIME_INIT_HHMMSS,
     $        init_ref_time)

         NANDAT = local_DDR(p_ddr1 + NCD1OD)
         NANTIM = local_DDR(p_ddr1 + NCD1OT)
         
         CALL ref_time(
     $        NANDAT,
     $        NANTIM,
     $        nan_ref_time)
         
         bck_time = init_ref_time - nan_ref_time

         CALL ref_time(
     $        TIME_SLOT_YYYYMMDD(NUM_TIME_SLOTS), 
     $        TIME_SLOT_HHMMSS(NUM_TIME_SLOTS),
     $        finish_ref_time)

         fwd_time = finish_ref_time - nan_ref_time

         BACKWARD_TIME = bck_time
         FORWARD_TIME = fwd_time
      endif

      local_DDR(p_ddr1 + NCD1TSL_BACKWARD_TIME) = BACKWARD_TIME
      local_DDR(p_ddr1 + NCD1TSL_FORWARD_TIME)  = FORWARD_TIME

#include "update_code.h"

      do tslot=1,NUM_TIME_SLOTS
         local_DDR(p_ddr1 + ICD1TSL_TIMESLOT_NO(tslot)) =
     $        tslot
         local_DDR(p_ddr1 + ICD1TSL_END_DATE(tslot)) = 
     $        TIME_SLOT_YYYYMMDD(tslot)
         local_DDR(p_ddr1 + ICD1TSL_END_TIME(tslot)) = 
     $        TIME_SLOT_HHMMSS(tslot)
         local_DDR(p_ddr1 + ICD1TSL_DATALEN(tslot)) = 
     $        TIME_SLOT_DATALEN(tslot)
         local_DDR(p_ddr1 + ICD1TSL_NOBS(tslot)) =
     $        TIME_SLOT_NOBS(tslot)
         local_DDR(p_ddr1 + ICD1TSL_WEIGHT(tslot)) =
     $        TIME_SLOT_WEIGHT(tslot)
         local_DDR(p_ddr1 + ICD1TSL_NWLAT(tslot)) =
     $        TIME_SLOT_PART_CORNERS(NW_lat,tslot)
         local_DDR(p_ddr1 + ICD1TSL_NWLON(tslot)) =
     $        TIME_SLOT_PART_CORNERS(NW_lon,tslot)
         local_DDR(p_ddr1 + ICD1TSL_SELAT(tslot)) =
     $        TIME_SLOT_PART_CORNERS(SE_lat,tslot)
         local_DDR(p_ddr1 + ICD1TSL_SELON(tslot)) =
     $        TIME_SLOT_PART_CORNERS(SE_lon,tslot)
         do j=1,max_obstype
            local_DDR(p_ddr1 + ICD1TSL_OBSTYPE(j,tslot)) = 
     $        PER_TSLOT_OBSTYPE_LOCAL(j,tslot)
         enddo
      enddo

      endif                     ! update_timeslot_section

c--   Update satellite records in DDR#2
      CMA_DDRS(p_ddr1 + NCD1NSSM,1) = SATEM_SSMI

      do j=1,num_satellites
         local_DDR(p_ddr2 + ICD2SAI(j)) = sat_id(j)
         local_DDR(p_ddr2 + ICD2SAT(j)) = nsat(j)
      enddo

c--   Finally: copy the local_DDR back to the CMA_DDRS(:,1)

      CMA_DDRS(:,1) = local_DDR(:)

      maxreplen = max_report_len

      END SUBROUTINE update_ddr
