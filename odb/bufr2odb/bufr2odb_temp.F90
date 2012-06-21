 subroutine bufr2odb_temp(h,message_number,kerr)
#include "tsmbkind.h"
!
!
!**** *bufr2odb_temp*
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
    REAL_B, allocatable :: errstat(:,:)

    INTEGER_M nrows_hdr, ncols_hdr
    INTEGER_M nrows_body, ncols_body
    INTEGER_M nrows_bufr_tables, ncols_bufr_tables
    INTEGER_M nrows_bufr, ncols_bufr
    INTEGER_M nrows_errstat, ncols_errstat



!   Local variable

    REAL_B     , parameter    :: eps=1.0E-6_JPRB
    REAL_B     , parameter    :: g=9.90665_JPRB

    INTEGER_M                 :: i,ix,ii,iii,n,j,k,iy
    INTEGER_M                 :: narg
    INTEGER_M                 :: ic
    INTEGER_M                 :: ir
    INTEGER_M                 :: iunit
    INTEGER_M                 :: ierr
    INTEGER_M                 :: ibst, ios
    INTEGER_M                 :: ind_008024,ind_222000
    INTEGER_M                 :: ind_pressure
    INTEGER_M                 :: ik
    INTEGER_M                 :: iword
    INTEGER_M                 :: kel
    INTEGER_M                 :: ist
    INTEGER_M                 :: iend
    INTEGER_M                 :: nbytpw
    INTEGER_M                 :: iret
    INTEGER_M                 :: idate
    INTEGER_M                 :: itime


    INTEGER_M                                :: i_001011, i_001001, i_001002
    INTEGER_M                                :: i_004001, i_004002, i_004003
    INTEGER_M                                :: i_004004, i_004005
    INTEGER_M                                :: i_005001, i_006001, i_005002, i_006002
    INTEGER_M                                :: i_011001, i_011002, i_012001, i_012003
    INTEGER_M                                :: i_010003, i_008001
    INTEGER_M                                :: i_007001, i_007004
    INTEGER_M                                :: i_002011, i_002012

    INTEGER_M                                :: val
    INTEGER_M                                :: number_of_variables

    INTEGER_M, dimension( 7)                 :: B_index
    INTEGER_M, dimension( 7)                 :: B_list=(/007004, 008001, 010003, 012001, 012003, &
                                                       011001, 011002/)

    INTEGER_M                                :: br, b_surface, b_sign_w, b_sign_t
    INTEGER_M                                :: b_trop, b_maxw, b_std

    INTEGER_M                                :: ival,skip,width,irval
    INTEGER_M                                :: body_offset, bufr_offset, length, errstat_offset

    INTEGER_M                                :: iobs, jobs, ibufr
    INTEGER_M                                :: number_of_subsets
    INTEGER_M                                :: number_of_levels
    INTEGER_M                                :: sequence_number, entry_number
    INTEGER_M                                :: total_bufr_size
    INTEGER_M                                :: offset,start,inc

    character(len=256), dimension(:), allocatable :: csgn

    INTEGER_M :: b2o_f008001
    REAL_B    :: p

! subroutine arguments

 INTEGER_M              , intent(inout)    :: h
 INTEGER_M              , intent(inout)    :: message_number
 INTEGER_M              , intent(inout) :: kerr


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
   
    if(ksec1(7) >= 91 .and. ksec1(7) <= 92 ) then
       number_of_variables=5
    else
       number_of_variables= 9  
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

    rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat


    rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

!   rc = ODB_getsize(h, '@bufr_tables', nrows_bufr_tables, ncols_bufr_tables,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr_tables"-table: ',ncols_bufr_tables
!   write(0,*) 'No. of rows    in "bufr_tables"-table: ',nrows_bufr_tables

    rc = ODB_getsize(h, '@bufr', nrows_bufr, ncols_bufr,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr"-table: ',ncols_bufr
!   write(0,*) 'No. of rows    in "bufr"-table: ',nrows_bufr

    body_offset=nrows_body
    bufr_offset=nrows_bufr
    sequence_number=nrows_hdr
    errstat_offset=nrows_errstat

    if(ksec1(7) == 101 ) then
       number_of_levels=values(20)
    elseif(ksec1(7) >= 102 .and. ksec1(7) <= 106 ) then
       number_of_levels=values(21)
    elseif(ksec1(7) == 91 ) then
       number_of_levels=values(13)
    elseif(ksec1(7) == 92 ) then
       number_of_levels=values(14)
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
!                                                              of variables * number of levels

    if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
    body=0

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

      iobs=iobs+1
      sequence_number=sequence_number+1

!     Fill in hdr

    !--  Fill in body

      if( i == 1 ) then

      i_001011=0
      i_001001=0
      i_001002=0
      i_002011=0
      i_002012=0
      i_004001=0
      i_004002=0
      i_004003=0
      i_004004=0
      i_004005=0
      i_005001=0
      i_006001=0
      i_005002=0
      i_006002=0
      i_007001=0
      i_007004=0
      i_010003=0
      i_012001=0
      i_012003=0
      i_011001=0
      i_011002=0
      i_008001=0
      


      do ix=1,kbox
        if(kboxr(ix) == 001001) i_001001=ix
        if(kboxr(ix) == 001002) i_001002=ix
        if(kboxr(ix) == 001011) i_001011=ix
        if(kboxr(ix) == 002011) i_002011=ix
        if(kboxr(ix) == 002012) i_002012=ix
        if(kboxr(ix) == 004001) i_004001=ix
        if(kboxr(ix) == 004002) i_004002=ix
        if(kboxr(ix) == 004003) i_004003=ix
        if(kboxr(ix) == 004004) i_004004=ix
        if(kboxr(ix) == 004005) i_004005=ix
        if(kboxr(ix) == 005001) i_005001=ix
        if(kboxr(ix) == 006001) i_006001=ix
        if(kboxr(ix) == 005002) i_005002=ix
        if(kboxr(ix) == 006002) i_006002=ix


!       verical coordinates

        if(kboxr(ix) == 007001) i_007001=ix         ! Station height


      end do

      B_index = 0

      do iy=1,kbox
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) B_index(ix)=iy
      end do
      end do

      end if

      if(i_001001 /= 0) then
!        Check for missing block and station number
         if(abs(vals(i_001001)-rvind) < eps .or. abs(vals(i_001002)-rvind) < eps) then
            print*,'Missing block or station number found.'
            print*,'This observation is skipped.'
            deallocate(errstat)
            deallocate(body)
            deallocate(hdr)
            deallocate(bufr)
            return
         elseif(vals(i_001001) > 99. .or. vals(i_001002) > 999.) then
            print*,'Block/station number greater than 99/999'
            print*,'This observation is skipped.'
            deallocate(errstat)
            deallocate(body)
            deallocate(hdr)
            deallocate(bufr)
            return
         end if
         ibst=my_nint(vals(i_001001)*1000+vals(i_001002))
         write(csgn(i),'(i5.5)',iostat=ios) ibst
         if(ios /= 0 ) then
            print*,'Wrong ident. Observation skipped.'
            deallocate(errstat)
            deallocate(body)
            deallocate(hdr)
            deallocate(bufr)
            return
          end if
      elseif(i_001011 /= 0) then
         ibst=my_nint(vals(i_001011))/1000
         csgn(i)=cvals(ibst)
      end if


      if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
         idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
      else
         print*,'Date not complete.'
         call bexit(2)
      end if

      if(i_004004 /= 0 .and. i_004005 /= 0) then
         itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100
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
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3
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
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3

      skip=21
      width=2
      call sbyte(irval,ival,skip,width)


      if(ksec1(7) == 101) then
         number_of_levels=vals(26)
      elseif(ksec1(7) >= 102 .and. ksec1(7)  <= 106) then
         number_of_levels=vals(27)
      elseif(ksec1(7) == 91 ) then
         number_of_levels=vals(19)
      elseif(ksec1(7) == 92 ) then
         number_of_levels=vals(20)
      end if

      hdr(iobs,i_subtype) = ksec1(7)                         ! subtype
      hdr(iobs,i_bufrtype)= ksec1(6)                         ! bufr_type
      hdr(iobs,i_date)    = idate                            ! date
      hdr(iobs,i_time)    = itime                            ! time
      hdr(iobs,i_rdbflag) = irval                            ! reports flags
      hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
      if(i_005001 /= 0 .and. i_006001 /= 0) then
         hdr(iobs,i_lat)     = vals(i_005001)                ! latitude
         hdr(iobs,i_lon)     = vals(i_006001)                ! longitude
      elseif(i_005002 /= 0 .and. i_006002 /= 0) then
         hdr(iobs,i_lat)     = vals(i_005002)                ! latitude
         hdr(iobs,i_lon)     = vals(i_006002)                ! longitude
      else
         print*,'Latitude/Longitude not found'
         call bexit(2)
      end if
      hdr(iobs,i_stalt) = vals(i_007001)                     ! station height
      hdr(iobs,i_varno_presence)=114                         ! presence of variables
      hdr(iobs,i_numlev)  = number_of_levels                 ! Number of distinct pressure levels
      hdr(iobs,i_seqno )  = sequence_number                  ! sequence number
      if(ksec3(3) > 1 ) then
         hdr(iobs,i_subsetno)= i
      else
         hdr(iobs,i_subsetno)= 0
      end if
      hdr(iobs,i_anemoht)= -nvind 
      hdr(iobs,i_sonde_type)= vals(i_002011)
      hdr(iobs,i_baroht)= -nvind

      
      if( ksec1(7) == 101 )then
         start=20
      elseif(ksec1(7) >= 102 .and. ksec1(7) <= 106) then
         start=21
      elseif(ksec1(7) == 91) then
         start=15
      elseif(ksec1(7) == 92) then
         start=16
      end if

!     Loop through all levels

      entry_number=0
      do k=1,number_of_levels

      if( ksec1(7) == 101 )then
         inc=6
         start=start+7
      elseif(ksec1(7) >= 102 .and. ksec1(7) <= 106) then
         inc=6
         start=start+7
      elseif(ksec1(7) == 91) then
         inc=4
         start=start+5
      elseif(ksec1(7) == 92) then
         inc=4
         start=start+5
      end if

      B_index = 0

      do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           B_index(ix)=iy
           if(B_list(ix) == 007004 ) i_007004=B_index(ix)
           if(B_list(ix) == 008001 ) i_008001=B_index(ix)
           if(B_list(ix) == 010003 ) i_010003=B_index(ix)
           if(B_list(ix) == 012001 ) i_012001=B_index(ix)
           if(B_list(ix) == 012003 ) i_012003=B_index(ix)
           if(B_list(ix) == 011001 ) i_011001=B_index(ix)
           if(B_list(ix) == 011002 ) i_011002=B_index(ix)
        end if
      end do
      end do


      
      do j=1,size(B_list)

      if(B_index(j) == 0) cycle


       select case( B_list(j))

       case( 011001)

!          Wind direction
!          --------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_dd
           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           else
              print*,'There is no pressure vertical coordinate'
              call bexit(2)
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)


           br=i_011001
           ival=0
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           skip=12
           width=2
           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_011001)

           ival=0
           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if

           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind


!          Wind speed
!          ----------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_ff

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3


           call sbyte(irval,ival,skip,width)


           br=i_011002
           ival=0
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           skip=12
           width=2
           irval=0
           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_011002)
           irval=0

           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind

!          u - wind component  - reserve space
!          -----------------------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_u

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=-nvind

           irval=0

           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind



!          v - wind component
!          ------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_v

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=-nvind

           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind


       case( 012001)

           if(ksec1(7) /= 91 .and. ksec1(7) /= 92) then

!          Temperature
!          -----------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_t

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)


           br=i_012001
           ival=0
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           skip=12
           width=2
           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_012001)
           ival=0
           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind

           end if

  
       case( 012003)

           if(ksec1(7) /= 91 .and. ksec1(7) /= 92) then

!          Dew point Temperature
!          -----------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_td

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)


           br=i_012003
           ival=0
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           skip=12
           width=2
           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_012003)

           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind


!          Relative humudity



           jobs=jobs+1
           entry_number=entry_number+1

           val= g_rh

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3


           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=-nvind
           ival=0
           irval=0

           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind

!          Specific humidity reserved space
!          --------------------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_q

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3


           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=-nvind

           ival=0
           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind

           end if

       case( 010003)

!          Geopotential
!          -----------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_z

           body(jobs,j_varno)  = val
           if(i_007004  /= 0) then
              body(jobs,j_vertco_type) = g_pressure
              br=i_007004
           end if

           ival=0
           irval=0
           skip=27
           width=2
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           call sbyte(irval,ival,skip,width)

           br=i_010003
           ival=0
           if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
           if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
           if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
           if(vals(br+klen) <= 23) ival= 3

           skip=12
           width=2
           call sbyte(irval,ival,skip,width)

           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_007004 /= 0) then
              body(jobs,j_press)=vals(i_007004)
           end if
           body(jobs,j_press_rl)=-nvind
           if(abs(vals(1+2*klen)-rvind) < eps) then
               body(jobs,j_obsvalue)=vals(i_010003)
           else
           if(kapp == 3 .and. my_nint(vals(1+2*klen)) == 223000) then

!             Substituted geopotential heights

              if(abs(vals(br+2*klen) - rvind) > eps ) then
                 body(jobs,j_obsvalue)=vals(i_010003+2*klen)
              else
                 body(jobs,j_obsvalue)=vals(i_010003)
              end if
           else
              body(jobs,j_obsvalue)=vals(i_010003)
           end if
           end if
           ival=0
           irval=0
           ival = vals(i_008001)
           if(abs(vals(i_007004)- rvind) < eps) then
              body(jobs,j_level)=b2o_f008001(100.0_JPRB*p(vals(i_010003)/g),ival )
           else
              body(jobs,j_level)=b2o_f008001(vals(i_007004),ival)
           end if
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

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
         errstat_offset=errstat_offset

         length=number_of_variables*number_of_levels

         hdr(iobs,i_bufr  )=bufr_offset
         hdr(iobs,i_bufr+1)=iword

         hdr(iobs,i_body  )=body_offset
         hdr(iobs,i_body+1)=length

         hdr(iobs,i_errstat  )=errstat_offset
         hdr(iobs,i_errstat+1)=length

      else
         length=number_of_variables*number_of_levels

         body_offset=body_offset+length
         errstat_offset=errstat_offset+length

         hdr(iobs,i_body  )=body_offset
         hdr(iobs,i_body+1)= length        !  length

         hdr(iobs,i_bufr  )=bufr_offset
         hdr(iobs,i_bufr+1)=iword
 
         hdr(iobs,i_errstat  )=errstat_offset
         hdr(iobs,i_errstat+1)=length

      end if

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

    where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
      errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
    end where

    rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
     deallocate(errstat)

    where (body(1:nrows_body,1:ncols_body) == rvind)
       body(1:nrows_body,1:ncols_body)=-nvind
    end where

    rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
     deallocate(body)

    rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
     deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



    return 

end subroutine bufr2odb_temp
