 subroutine bufr2odb_atovs(h,message_number,thinning,kerr)
#include "tsmbkind.h"
!
!
!**** *bufr2odb_atovs*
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
    REAL_B, allocatable :: atovs(:,:)
    REAL_B, allocatable :: errstat(:,:)


    INTEGER_M nrows_hdr, ncols_hdr
    INTEGER_M nrows_body, ncols_body
    INTEGER_M nrows_bufr_tables, ncols_bufr_tables
    INTEGER_M nrows_bufr, ncols_bufr
    INTEGER_M nrows_sat, ncols_sat
    INTEGER_M nrows_atovs, ncols_atovs
    INTEGER_M nrows_errstat, ncols_errstat



!   Local variable


    REAL_B, parameter         :: eps=1.0E-6_JPRB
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


    INTEGER_M                 :: ikk
    INTEGER_M                 :: ikel
    INTEGER_M                 :: iikel
    INTEGER_M                 :: ijj
    INTEGER_M                 :: ij
    INTEGER_M                 :: ksec33
    INTEGER_M                 :: kdlen, kk
    REAL_B, dimension(kvals)  :: values1


    INTEGER_M                                :: i_001007
    INTEGER_M                                :: i_004001, i_004002, i_004003
    INTEGER_M                                :: i_004004, i_004005, i_004006
    INTEGER_M                                :: i_005001, i_006001, i_005002, i_006002
    INTEGER_M                                :: i_007001, i_005041, i_005043, i_005021
    INTEGER_M                                :: i_007025, i_005022, i_002048
    INTEGER_M                                :: i_002150, i_025076, i_025077, i_025078
    INTEGER_M                                :: i_033032, i_012063, i_014045
    INTEGER_M                                :: i_007024
    

    INTEGER_M                                :: val
    INTEGER_M                                :: number_of_variables

    INTEGER_M, dimension( 7)                 :: B_index
    INTEGER_M, dimension( 7)                 :: B_list=(/002150, 025076, 025077, 025078, 033032, &
                                                      012063, 014045 /)



    INTEGER_M                                :: ival,skip,width,irval,br

    INTEGER_M                                :: body_offset, bufr_offset, length
    INTEGER_M                                :: sat_offset, atovs_offset, errstat_offset

    INTEGER_M                                :: iobs, jobs, ibufr
    INTEGER_M                                :: number_of_subsets
    INTEGER_M                                :: number_of_levels
    INTEGER_M                                :: sequence_number, entry_number
    INTEGER_M                                :: total_bufr_size
    INTEGER_M                                :: offset,start,inc

    character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

 INTEGER_M              , intent(inout)    :: h
 INTEGER_M              , intent(inout)    :: message_number
 INTEGER_M              , intent(inout)    :: thinning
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

    if(ksec3(3) == 0) then
       print*,'zero subsets'
       call bexit(2)
    end if

    call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
    if(ierr.ne.0) call bexit(2)

!   If thinning required repack bufr data

    if( thinning > 1 ) then

       ierr=0
       call buukey(ksec1,ksec2,key,ksup,ierr)
       if(ierr /= 0) then
          call bexit(2)
       end if

       ii=0
       do i=1,ksup(6),thinning
       ii=ii+1
       ikel=(i-1)*kel
       iikel=(ii-1)*kel
       do j=1,ksup(5)
       ij=j+ikel
       ijj=j+iikel
       values1(ijj)=values(ij)      
       end do
       end do

       kk=0
       do  k=1,ksup(5)
       if(ktdexp(k).eq.31001 .or. ktdexp(k).eq.31002 .or. ktdexp(k).eq.31000) then
         kk=kk+1
         kdata(kk)=my_nint(values1(k))
       end if
       end do

       kdlen=2
       if(kk.ne.0) kdlen=kk

       ksec33=ksec3(3)
       ksec3(3)=ii
       ksup(6)=ii
       
       ierr=0
       call bucrekey(ktdexp,ksup,ksec1,key,values1,cvals,ierr)
       if(ierr /= 0) then
          print*,'bucrekey error ' ,ierr
          call bexit(2)
       end if

       call bupkey(key,ksec1,ksec2,ierr)
       if(ierr.ne.0) call bexit(2)

       ierr=0
       kbufl=iword*nbytpw
       call bufren(ksec0,ksec1,ksec2,ksec3,ksec4, &
&                       ktdlen,ktdlst,kdlen,kdata,kel,kvals, &
&                       values1,cvals,kbufl,kbuff,ierr)
       if(ierr > 0 ) then
          print*,'bufren error ', ierr
          call bexit(2)
       end if

       iword=kbufl
       ksec3(3)=ksec33 
       ksup (6)=ksec33

    end if

!   Set number of variables
!   -----------------------
  
    number_of_variables=1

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

!   call buukey(ksec1,ksec2,key,ksup,ierr)

!   print key

!   call buprs2(ksup ,key)

!   call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


!   ist=1
!   iend=1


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

    rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat


    rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

    rc = ODB_getsize(h, '@atovs', nrows_atovs, ncols_atovs,poolno=pool_number)
!   write(0,*) 'No. of columns in "atovs"-table: ',ncols_atovs
!   write(0,*) 'No. of rows    in "atovs"-table: ',nrows_atovs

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
    atovs_offset=nrows_atovs
    errstat_offset=nrows_errstat
    
      
    select case ( my_nint(values(8)))
       case( 0 )
          number_of_levels=20
       case( 1 )
          number_of_levels=4
       case( 2 )
          number_of_levels=3
       case( 3 )
          number_of_levels=15
       case( 4 )
          number_of_levels=5
       case( 5 )
          number_of_levels=5
       case( 6 )
          number_of_levels=7
       case default
          print*,'Unexpected satellite sensor', my_nint(values(8))
          call bexit(2)

    end select

!-- Create poolno=pool_number


!   nrows_bufr_tables=1

!   if(.not.allocated(bufr_tables)) allocate(bufr_tables(nrows_bufr_tables, 0:ncols_bufr_tables))
!   bufr_tables=0


!   fill in bufr_tables

!   bufr_tables(1,1)=bcd_tables(1:bcd_len)    ! bcd_len in words

!-- hdr

    if(ksec3(3) < thinning ) then
       number_of_subsets=1
    else
       number_of_subsets=ksec3(3)/thinning
       if(ksec3(3)-number_of_subsets*thinning > 0) number_of_subsets=number_of_subsets+1
    end if


    nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

    if(.not. allocated(hdr)) allocate(hdr(nrows_hdr, 0:ncols_hdr))
    hdr=0


    nrows_body=number_of_variables*number_of_levels*number_of_subsets ! redefine nrows_body to numbers
!                                                                       of variables * number of levels

    if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
    body=0


    nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
    if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
    errstat=0

    nrows_sat=number_of_subsets 
    if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
    sat=0

    nrows_atovs=number_of_subsets 
    if(.not. allocated(atovs))  allocate(atovs(nrows_atovs, 0:ncols_atovs))
    atovs=0


    nrows_bufr=iword
    if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
    bufr=0


!   Allocate memory for identifiers

    if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
    csgn=' '


!           6. Resolve bit map
!              ---------------


    ierr=0
    do i=1,ksec3(3),thinning   !  1 to number of subsets, step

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

         i_001007=0
         i_002048=0
         i_005041=0
         i_005043=0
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
         i_007001=0
         i_007024=0
         i_005021=0
         i_007025=0
         i_005022=0
         i_002150=0
         i_025076=0
         i_025077=0
         i_025078=0
         i_033032=0
         i_012063=0
         i_014045=0
      


         do ix=1,kbox 
           if(kboxr(ix) == 001007) i_001007=ix
           if(kboxr(ix) == 002048) i_002048=ix
           if(kboxr(ix) == 005041) i_005041=ix
           if(kboxr(ix) == 005043) i_005043=ix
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
           if(kboxr(ix) == 007024) i_007024=ix
           if(kboxr(ix) == 005021) i_005021=ix
           if(kboxr(ix) == 007025) i_007025=ix
           if(kboxr(ix) == 005022) i_005022=ix


!          verical coordinates

           if(kboxr(ix) == 007001) i_007001=ix         ! Station height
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
      hdr(iobs,i_stalt) = vals(i_007001)    ! station height
      hdr(iobs,i_varno_presence)=3072          ! presence of variables
      hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
      hdr(iobs,i_seqno )  = sequence_number ! sequence number
      if(ksec3(3) > 1 ) then
         hdr(iobs,i_subsetno)= i
      else
         hdr(iobs,i_subsetno)= 0
      end if
      if(abs(vals(i_002048)-rvind) < eps ) then
          hdr(iobs,i_sensor)=nvind
      else
          hdr(iobs,i_sensor)= my_nint(vals(i_002048))
      end if
      if(abs(vals(i_002048)-rvind) < eps ) then
          hdr(iobs,i_satinst)=nvind
      else
          if(my_nint(vals(i_002048)) == 0) hdr(iobs,i_satinst)=606
          if(my_nint(vals(i_002048)) == 1) hdr(iobs,i_satinst)=623
          if(my_nint(vals(i_002048)) == 2) hdr(iobs,i_satinst)=627
          if(my_nint(vals(i_002048)) == 3) hdr(iobs,i_satinst)=570
          if(my_nint(vals(i_002048)) == 4) hdr(iobs,i_satinst)=574
          if(my_nint(vals(i_002048)) == 5) hdr(iobs,i_satinst)=593
          if(my_nint(vals(i_002048)) == 6) hdr(iobs,i_satinst)=905
      end if

      
      select case( my_nint(vals(i_002048)))
         case ( 0 )
!           hirs channels 20 channels
            start=38
         case ( 1 )
!           MSU channel 4 channels
            start=38
         case ( 2 )
!           SSU channel 3 channels
            start=38
         case ( 3 )
!           AMSU-A 15 channels
            start=38
         case ( 4 )
!           AMSU-B  5 channels
            start=38
         case ( 5 )
!           AVHRR   5 channels
            start=38
         case ( 6 )
!           SSMI/BT 7 channels
            start=38
         case default
            print*,'Unexpected sensor type.'
            call bexit(2)
      end select



!     Loop through all levels
!     ------------------------

      entry_number=0
      do k=1,number_of_levels


      select case( my_nint(vals(i_002048)))
         case ( 0:6 )
            inc=5
            start=start+6
         case default
      end select


      B_index = 0

      do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
           B_index(ix)=iy
           if(B_list(ix) == 002150 ) i_002150=B_index(ix)
           if(B_list(ix) == 025076 ) i_025076=B_index(ix)
           if(B_list(ix) == 025077 ) i_025077=B_index(ix)
           if(B_list(ix) == 025078 ) i_025078=B_index(ix)
           if(B_list(ix) == 033032 ) i_033032=B_index(ix)
           if(B_list(ix) == 012063 ) i_012063=B_index(ix)
           if(B_list(ix) == 014045 ) i_014045=B_index(ix)
        end if
      end do
      end do


      
      do j=1,size(B_list)

      if(B_index(j) == 0) cycle


       select case( B_list(j))

       case( 012063)

!          Brightness temperature
!          ----------------------

           jobs=jobs+1
           entry_number=entry_number+1

           val= g_rawbt
           body(jobs,j_varno)  = val
           if(i_002150  /= 0) then
              body(jobs,j_vertco_type) = g_tovs_cha
           else
              print*,'There is no pressure vertical coordinate'
              call bexit(2)
           end if

           br=i_012063
           ival=0
           irval=0

           skip=27
           width=2
           call sbyte(irval,ival,skip,width)
           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_002150 /= 0) then
              body(jobs,j_press)=vals(i_002150)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_012063)
           
           body(jobs,j_an_depar)=-nvind
           body(jobs,j_fg_depar)=-nvind
           body(jobs,j_fg_check_1)=-nvind
           body(jobs,j_fg_check_2)=-nvind

           errstat(jobs, m_final_obs_error) = -nvind
           errstat(jobs, m_obs_error      ) = -nvind
           errstat(jobs, m_repres_error   ) = -nvind
           errstat(jobs, m_pers_error     ) = -nvind
           errstat(jobs, m_fg_error       ) = -nvind


        case( 014045 )

!          Channel radiance
!          ----------------

           jobs=jobs+1
           entry_number=entry_number+1

!          val= g_rawra
           val= g_rawbt
           body(jobs,j_varno)  = val
           if(i_002150  /= 0) then
              body(jobs,j_vertco_type) = g_tovs_cha
           else
              print*,'There is no pressure vertical coordinate'
              call bexit(2)
           end if

           br=i_014045
           ival=0
           irval=0

           skip=27
           width=2
           call sbyte(irval,ival,skip,width)
           body(jobs,j_rdbflag)=irval
           body(jobs,j_entryno)=entry_number
           if(i_002150 /= 0) then
              body(jobs,j_press)=vals(i_002150)
           end if
           body(jobs,j_press_rl)=-nvind
           body(jobs,j_obsvalue)=vals(i_014045)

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
         atovs_offset=atovs_offset 
         sat(iobs,k_atovs           ) = atovs_offset
         sat(iobs,k_atovs+1         ) = 1
      else
         atovs_offset=atovs_offset+1
         sat(iobs,k_atovs           ) = atovs_offset
         sat(iobs,k_atovs+1         ) = 1
      end if

      atovs(iobs,idx_atovs%l_scanline)       =vals(i_005041)
      atovs(iobs,idx_atovs%l_fov)            =vals(i_005043)
      atovs(iobs,idx_atovs%l_station_height )=vals(i_007001)
      atovs(iobs,idx_atovs%l_zenith)         =vals(i_007024)
      atovs(iobs,idx_atovs%l_bearing_azimuth)=vals(i_005021)
      atovs(iobs,idx_atovs%l_solar_zenith)   =vals(i_007025)
      atovs(iobs,idx_atovs%l_solar_azimuth)  =vals(i_005022)

    end do   ! 1 to number of subsets



!   Fill in bufr message
!   --------------------
    
    do iii=1,iword
    ibufr=ibufr+1
    bufr(ibufr,1)=kbuff(iii)
    end do



!   Write data into ODB
!   -------------------



    if( iobs /=0 ) then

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

    where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
      errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
    end where

    rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
     deallocate(errstat)

    where( sat(1:nrows_sat,1:ncols_sat) == rvind)
     sat(1:nrows_sat,1:ncols_sat)=-nvind
    end where

    rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
     deallocate(sat)

    where( atovs(1:nrows_atovs,1:ncols_atovs) == rvind)
     atovs(1:nrows_atovs,1:ncols_atovs)=-nvind
    end where

    rc = ODB_put(h, '@atovs', atovs, nrows_atovs, poolno=pool_number)
     deallocate(atovs)

     rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
     deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)

    else
     deallocate(hdr)
     deallocate(errstat)
     deallocate(body)
     deallocate(sat)
     deallocate(atovs)
     deallocate(bufr)
!    deallocate(bufr_tables)
    end if

    return 

end subroutine bufr2odb_atovs
