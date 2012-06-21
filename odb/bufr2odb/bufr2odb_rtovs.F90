 subroutine bufr2odb_rtovs(h,message_number,kerr)
#include "tsmbkind.h"
!
!
!**** *bufr2odb_rtovs*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

 USE odb_module
 USE bufr_module
 USE init_module
 USE varindex_module
 USE getval_module

    implicit none


!-- ODB variable
!
    character(len=10) :: dbase = 'ECMA'
    INTEGER_M rc, npools, poolno
    REAL_B str_real8


    REAL_B, allocatable :: hdr(:,:)
    REAL_B, allocatable :: body(:,:)
    REAL_B, allocatable :: bufr_tables(:,:)
    REAL_B, allocatable :: bufr(:,:)
    REAL_B, allocatable :: sat(:,:)
    REAL_B, allocatable :: rtovs(:,:)
    REAL_B, allocatable :: errstat(:,:)


    INTEGER_M nrows_hdr, ncols_hdr
    INTEGER_M nrows_body, ncols_body
    INTEGER_M nrows_bufr_tables, ncols_bufr_tables
    INTEGER_M nrows_bufr, ncols_bufr
    INTEGER_M nrows_sat, ncols_sat
    INTEGER_M nrows_rtovs, ncols_rtovs
    INTEGER_M nrows_errstat, ncols_errstat



!   Local variable


    INTEGER_M                 :: i,ix,ii,iii,n,j,k,iy
    INTEGER_M                 :: narg
    INTEGER_M                 :: ic
    INTEGER_M                 :: ir
    INTEGER_M                 :: iunit
    INTEGER_M                 :: ierr
    INTEGER_M                 :: ibst
    INTEGER_M                 :: ik
    INTEGER_M                 :: iword
    INTEGER_M                 :: kel
    INTEGER_M                 :: ist
    INTEGER_M                 :: iend
    INTEGER_M                 :: nbytpw
    INTEGER_M                 :: iret
    INTEGER_M                 :: idate
    INTEGER_M                 :: itime

    INTEGER_M                                :: i_001007
    INTEGER_M                                :: i_004001, i_004002, i_004003
    INTEGER_M                                :: i_004004, i_004005, i_004006
    INTEGER_M                                :: i_005001, i_006001, i_005002, i_006002
    INTEGER_M                                :: i_007022, i_002022, i_002025, i_027020
    INTEGER_M                                :: i_008003, i_015001, i_010004, i_020010
    INTEGER_M                                :: i_008012, i_010001, i_012061, i_007004
    INTEGER_M                                :: i_012007, i_013016, i_012062, i_012001



    INTEGER_M                                :: val
    INTEGER_M                                :: number_of_variables

    INTEGER_M, dimension( 4)                 :: B_index
    INTEGER_M, dimension( 4)                 :: B_list=(/007004,012007,013016,012062/)


    INTEGER_M                                :: ival,skip,width,irval,br

    INTEGER_M                                :: body_offset, bufr_offset, length
    INTEGER_M                                :: sat_offset, rtovs_offset, errstat_offset

    INTEGER_M                                :: iobs, jobs, ibufr
    INTEGER_M                                :: number_of_subsets
    INTEGER_M                                :: number_of_levels
    INTEGER_M                                :: sequence_number, entry_number
    INTEGER_M                                :: total_bufr_size
    INTEGER_M                                :: offset,start,inc
    INTEGER_M                                :: number_of_levels_1

    character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

 INTEGER_M              , intent(inout)    :: h
 INTEGER_M              , intent(inout)    :: message_number
 INTEGER_M              , intent(inout)    :: kerr


!--------------------------------------------------------------------------------------


    nbytpw=jbpw/8

    iobs=0
    jobs=0
    ibufr=0

    ierr=0
    ksec1(7)=0
    iword=kbufl/nbytpw+1
    call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
    if(ierr /= 0) then
        print*,'bus012 : ierr=',ierr
        call bexit(2)
    end if


    kel=kelem
    if(ksup(6) > 1) then
       kel=jwork/ksup(6)
       if(kel > kelem) kel=kelem
    end if

    ierr=0
    call bufrex(iword,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
                ksec4,kel,cnames,cunits,kvals,values,cvals,ierr)

    if(ierr /= 0)  then
       print*,'bufrex : error=',ierr
       call bexit(2)
    end if

!   Set number of variables for temp and pilot
!   ------------------------------------------
   
    if(ksec1(7) >= 51 .and. ksec1(7) <= 53 ) then
       number_of_variables=1
    end if


    call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
    if(ierr.ne.0) call bexit(2)

!   Print section zero of bufr message.
!    -----------------------------------

!   call buprs0(ksec0)

!   Print section one of bufr message.
!   -----------------------------------

!   call buprs1(ksec1)


!   Print section two of bufr message.
!   -----------------------------------

!   ecmwf section 2 contains rdb key.
!              so unpack key

    call buukey(ksec1,ksec2,key,ksup,ierr)

!   print key

!   call buprs2(ksup ,key)

!   call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


    ist=1
    iend=1


!   do  ik=ist,iend
!
!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)
!
!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

!   end do


!-- Get no. of columns in hdr and body table
!   Note: @LINK contains actually two columns: offset & length

    rc = ODB_getsize(h, '@hdr', nrows_hdr, ncols_hdr,poolno=pool_number)
!   write(0,*) 'No. of columns in "hdr"-table : ',ncols_hdr
!   write(0,*) 'No. of rows    in "hdr"-table : ',nrows_hdr

    rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

    rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

    rc = ODB_getsize(h, '@rtovs', nrows_rtovs, ncols_rtovs,poolno=pool_number)
!   write(0,*) 'No. of columns in "rtovs"-table: ',ncols_rtovs
!   write(0,*) 'No. of rows    in "rtovs"-table: ',nrows_rtovs

    rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat

!   rc = ODB_getsize(h, '@bufr_tables', nrows_bufr_tables, ncols_bufr_tables,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr_tables"-table: ',ncols_bufr_tables
!   write(0,*) 'No. of rows    in "bufr_tables"-table: ',nrows_bufr_tables

    rc = ODB_getsize(h, '@bufr', nrows_bufr, ncols_bufr,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr"-table: ',ncols_bufr
!   write(0,*) 'No. of rows    in "bufr"-table: ',nrows_bufr

    body_offset=nrows_body
    bufr_offset=nrows_bufr
    sequence_number=nrows_hdr
    sat_offset=nrows_sat
    rtovs_offset=nrows_rtovs
    errstat_offset=nrows_errstat

    
    if(ksec1(7) == 51  .or. ksec1(7) == 53) then
       number_of_levels=45
    end if

!-- Create poolno=pool_number


!   nrows_bufr_tables=1

!   if(.not.allocated(bufr_tables)) allocate(bufr_tables(nrows_bufr_tables, 0:ncols_bufr_tables))
!   bufr_tables=0


!   fill in bufr_tables

!   bufr_tables(1,1)=bcd_tables(1:bcd_len)    ! bcd_len in words

!-- hdr

    number_of_subsets=ksec3(3)
    nrows_hdr =number_of_subsets  ! number of possitions or times = number of sub-sets

    if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
    hdr=0


    nrows_body=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
!                                                                        of variables * number of levels

    if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
    body=0


    nrows_sat=number_of_subsets
    if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
    sat=0

    nrows_rtovs=number_of_subsets
    if(.not. allocated(rtovs))  allocate(rtovs(nrows_rtovs, 0:ncols_rtovs))
    rtovs=0

    nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
    if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
    errstat=0


    nrows_bufr=iword
    if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
    bufr=0


!   Allocate memory for identifiers

    if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
    csgn=' '


!           6. Resolve bit map
!              ---------------



    do i=1,ksec3(3)   !  1 to number of subsets


      ierr=0
      call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
&                  kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)
      if(ierr /= 0) then
         print*,'bubox error'
         call bexit(2)
      end if
!   


      iobs=iobs+1
      sequence_number=sequence_number+1

!     Fill in hdr

    !--  Fill in body

      if( i == 1 ) then

      i_001007=0
      i_004001=0
      i_004002=0
      i_004003=0
      i_004004=0
      i_004005=0
      i_004006=0
      i_005001=0
      i_006001=0
      i_005002=0
      i_006002=0
      i_007022=0
      i_002022=0
      i_002025=0
      i_027020=0
      i_008003=0
      i_015001=0
      i_010004=0
      i_020010=0
      i_008012=0
      i_010001=0
      i_012061=0
      i_007004=0
      i_012007=0
      i_013016=0
      i_012062=0
      i_012001=0


      do ix=1,kbox 
        if(kboxr(ix) == 001007) i_001007=ix
        if(kboxr(ix) == 004001) i_004001=ix
        if(kboxr(ix) == 004002) i_004002=ix
        if(kboxr(ix) == 004003) i_004003=ix
        if(kboxr(ix) == 004004) i_004004=ix
        if(kboxr(ix) == 004005) i_004005=ix
        if(kboxr(ix) == 004006) i_004006=ix
        if(kboxr(ix) == 005001) i_005001=ix
        if(kboxr(ix) == 006001) i_006001=ix
        if(kboxr(ix) == 005002) i_005002=ix
        if(kboxr(ix) == 006002) i_006002=ix
        if(kboxr(ix) == 007022) i_007022=ix   !     solar elevation
        if(kboxr(ix) == 002025) i_002025=ix   !     satellite channels used in computation
        if(kboxr(ix) == 002022) i_002022=ix   !     satellite data processing technique used
        if(kboxr(ix) == 027020) i_027020=ix   !     satellite location counter
        if(kboxr(ix) == 015001) i_015001=ix   !     ozone
        if(kboxr(ix) == 010004) i_010004=ix   !     pressure
        if(kboxr(ix) == 020010) i_020010=ix   !     cloud cover total
        if(kboxr(ix) == 008012) i_008012=ix   !     land/sea 
        if(kboxr(ix) == 010001) i_010001=ix   !     surf height
        if(kboxr(ix) == 012061) i_012061=ix   !     skin temperature

!       verical coordinates



      end do

      B_index = 0

      do iy=1,kbox 
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           if(B_index(ix) == 0) then
              B_index(ix)=iy
           else
              exit
           end if
         end if
      end do
      end do

      end if

      if(i_001007 /= 0) then
         ibst=my_nint(vals(i_001007))
         write(csgn(i),'(i8)') ibst
      end if


      if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
         idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
      else
         print*,'Date not complete.'
         call bexit(2)
      end if

      if(i_004004 /= 0 .and. i_004005 /= 0 .and. i_004006 /= 0) then
         itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
      else
         print*,'Time not complete'
         call bexit(2)
      end if


!     qc latitude

      if(i_005001 /= 0 ) then
         br=i_005001
      elseif(i_005002 /= 0 ) then
         br=i_005002
      else
         print*,'Latitude/Longitude is missing'
         call bexit(2)
      end if
      ival=0
      irval=0
      skip=27
      width=2
      call sbyte(irval,ival,skip,width)

!     qc longitude

      if(i_006001 /= 0 ) then
         br=i_006001
      elseif(i_006002 /= 0 ) then
         br=i_006002
      else
         print*,'Latitude/Longitude is missing'
         call bexit(2)
      end if

      ival=0
      skip=21
      width=2
      call sbyte(irval,ival,skip,width)



      hdr(iobs,i_subtype) = ksec1(7)        ! subtype
      hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
      hdr(iobs,i_date)    = idate           ! date
      hdr(iobs,i_time)    = itime           ! time
      hdr(iobs,i_rdbflag) = irval           ! reports flags
      hdr(iobs,i_ident)  = ibst
      hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
      if(i_005001 /= 0 .and. i_006001 /= 0) then
         hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
         hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
      elseif(i_005002 /= 0 .and. i_006002 /= 0) then
         hdr(iobs,i_lat)     = vals(i_005002)        ! latitude
         hdr(iobs,i_lon)     = vals(i_006002)        ! longitude
      else
         print*,'Latitude/Longitude not found'
         call bexit(2)
      end if
      hdr(iobs,i_stalt) = -nvind    ! station height
      hdr(iobs,i_varno_presence)=1544          ! presence of variables
      hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
      hdr(iobs,i_seqno )  = sequence_number ! sequence number
      if(ksec3(3) > 1 ) then
         hdr(iobs,i_subsetno)= i
      else
         hdr(iobs,i_subsetno)= 0
      end if
      hdr(iobs,i_satinst)= 629         ! TOVS ( hirs/2 + msu+ssu) TIROS operational verical sounder
      

      
      if( ksec1(7) == 51 .or. ksec1(7) == 53 )then
            start=28
      end if



!     Loop through all levels
!     ------------------------


!     Mean layer temperatures
!     -----------------------

      number_of_levels_1=15

      entry_number=0
      do k=1,number_of_levels_1

      if( ksec1(7) == 51 .or. ksec1(7) == 53 )then
          inc=2
          start=start+3
      end if

      B_index = 0

      do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           B_index(ix)=iy
           if(B_list(ix) == 007004 ) i_007004=B_index(ix)
           if(B_list(ix) == 012007 ) i_012007=B_index(ix)
        end if
      end do
      end do


      
      do j=1,size(B_list)

      if(B_index(j) == 0) cycle


       select case( B_list(j))

       case( 012007)

!          Virtual temperature
!          ----------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_vt
           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           else
              print*,'There is no pressure vertical coordinate'
              call bexit(2)
           end if

           br=i_012007
           ival=0
           irval=0

           skip=27
           width=2
           call sbyte(irval,ival,skip,width)
           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=vals(i_007004-1)
           body(jobs,j_obsvalue)=vals(i_012007)

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind


       case default


       end select

      end do   ! 1 to number of variables

      end do   ! 1 to number of levels


!     Precipitable water
!     ------------------

      entry_number=0
      start=74
      number_of_levels_1=3

      do k=1,number_of_levels_1

      if( ksec1(7) == 51 .or. ksec1(7) == 53 )then
          inc=2
          start=start+3
      end if

      B_index = 0

      do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           B_index(ix)=iy
           if(B_list(ix) == 007004 ) i_007004=B_index(ix)
           if(B_list(ix) == 013016 ) i_013016=B_index(ix)
        end if
      end do
      end do



      do j=1,size(B_list)

      if(B_index(j) == 0) cycle


       select case( B_list(j))

       case( 013016)

!          Virtual temperature
!          ----------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_vt
           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
           else
              print*,'There is no pressure vertical coordinate'
              call bexit(2)
           end if

           br=i_013016
           ival=0
           irval=0

           skip=27
           width=2
           call sbyte(irval,ival,skip,width)
           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=vals(i_007004-1)
           body(jobs,j_obsvalue)=vals(i_013016)

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind



       case default


       end select

      end do   ! 1 to number of variables

      end do   ! 1 to number of levels


!     Equivalent black body temperatur
!     --------------------------------

      entry_number=0
      start=86
      number_of_levels_1=27

      do k=1,number_of_levels_1

      if( ksec1(7) == 51 .or. ksec1(7) == 53 )then
          inc=0
          start=start+1
      end if

      B_index = 0

      do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           B_index(ix)=iy
           if(B_list(ix) == 012062 ) i_012062=B_index(ix)
        end if
      end do
      end do



      do j=1,size(B_list)

      if(B_index(j) == 0) cycle


       select case( B_list(j))

       case( 012062)

!          Virtual temperature
!          ----------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_rawbt
           body(jobs,j_varno)  = val
           body(jobs,j_vertco_type) = g_tovs_cha

           br=i_012062
           ival=0
           irval=0

           skip=27
           width=2
           call sbyte(irval,ival,skip,width)
           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           body(jobs,j_press)=k                    ! TOVS channel number
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_012062)

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind



       case default


       end select

      end do   ! 1 to number of variables

      end do   ! 1 to number of levels



!     Update body length

      if(i == 1) then
         body_offset=body_offset
         bufr_offset=bufr_offset
         sat_offset=sat_offset
         errstat_offset=errstat_offset

         length=number_of_variables*number_of_levels

         hdr(iobs,i_bufr  )=bufr_offset
         hdr(iobs,i_bufr+1)=iword

         hdr(iobs,i_body  )=body_offset
         hdr(iobs,i_body+1)=length

         hdr(iobs,i_sat  )=sat_offset
         hdr(iobs,i_sat+1)=1

         hdr(iobs,i_errstat  )=errstat_offset
         hdr(iobs,i_errstat+1)=length

      else
         length=number_of_variables*number_of_levels
         body_offset=body_offset+length
         sat_offset=sat_offset+1
         errstat_offset=errstat_offset+length

         hdr(iobs,i_body  )=body_offset
         hdr(iobs,i_body+1)= length        !  length

         hdr(iobs,i_bufr  )=bufr_offset
         hdr(iobs,i_bufr+1)=iword

         hdr(iobs,i_sat  )=sat_offset
         hdr(iobs,i_sat+1)=1

         hdr(iobs,i_errstat  )=errstat_offset
         hdr(iobs,i_errstat+1)=length

      end if


      sat(iobs,k_satid           ) = ibst

      if(i == 1 ) then
         rtovs_offset=rtovs_offset 
         sat(iobs,k_rtovs           ) = rtovs_offset
         sat(iobs,k_rtovs+1         ) = 1
      else
         rtovs_offset=rtovs_offset+1
         sat(iobs,k_rtovs           ) = rtovs_offset
         sat(iobs,k_rtovs+1         ) = 1
      end if

      rtovs(iobs,idx_rtovs%l_solar_elevation)   =vals(i_007022)
      rtovs(iobs,idx_rtovs%l_numchan)           =vals(i_002025)
      rtovs(iobs,idx_rtovs%l_dataproc)          =vals(i_002022)
      rtovs(iobs,idx_rtovs%l_loc_counter)       =vals(i_027020)
      rtovs(iobs,idx_rtovs%l_vertsign_1)        =vals(20)
      rtovs(iobs,idx_rtovs%l_vertsign_2)        =vals(22)
      rtovs(iobs,idx_rtovs%l_vertsign_3)        =vals(25)
      rtovs(iobs,idx_rtovs%l_vertsign_4)        =vals(30)
      rtovs(iobs,idx_rtovs%l_press_1)           =vals(23)
      rtovs(iobs,idx_rtovs%l_press_2)           =vals(29)
      rtovs(iobs,idx_rtovs%l_cloud_cover)       =vals(i_020010)
      rtovs(iobs,idx_rtovs%l_landsea)           =vals(i_008012)
      rtovs(iobs,idx_rtovs%l_landsurf_height)   =vals(i_010001)
      rtovs(iobs,idx_rtovs%l_skintemp)          =vals(i_012061)
      rtovs(iobs,idx_rtovs%l_ozone)             =vals(i_015001)

    end do   ! 1 to number of subsets



!   Fill in bufr message
!   --------------------
    do iii=1,iword
    ibufr=ibufr+1
    bufr(ibufr,1)=kbuff(iii)
    end do



!   Write data into ODB
!   -------------------



    where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
      hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
    end where

    rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
     deallocate(hdr)

    where (body(1:nrows_body,1:ncols_body) == rvind)
       body(1:nrows_body,1:ncols_body)=-nvind
    end where

    rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
     deallocate(body)

    where( sat(1:nrows_sat,1:ncols_sat) == rvind)
     sat(1:nrows_sat,1:ncols_sat)=-nvind
    end where

    where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
      errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
    end where

    rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
     deallocate(errstat)


    rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
     deallocate(sat)

    where( rtovs(1:nrows_rtovs,1:ncols_rtovs) == rvind)
     rtovs(1:nrows_rtovs,1:ncols_rtovs)=-nvind
    end where

    rc = ODB_put(h, '@rtovs', rtovs, nrows_rtovs, poolno=pool_number)
     deallocate(rtovs)

     rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
     deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



    return 

end subroutine bufr2odb_rtovs
