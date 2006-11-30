subroutine bufr2odb_satob(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_satob*


!     Purpose.
!     --------




!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

implicit none


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: bufr_tables(:,:)
REAL(KIND=JPRB), allocatable :: bufr(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: satob(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat 
INTEGER(KIND=JPIM) :: nrows_satob, ncols_satob
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst
INTEGER(KIND=JPIM)                 :: ind_008024,ind_222000
INTEGER(KIND=JPIM)                 :: ind_pressure
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM), parameter                     :: number_of_variables=5

INTEGER(KIND=JPIM), dimension(25)                 :: B_header_idx
INTEGER(KIND=JPIM), dimension(25)                 :: B_header=(/001007, 002023, 002252, 004001, 004002, &
 & 004003, 004004, 004005, 004006, 005001, &
 & 006001, 005002, 006002, 011001, 011002, &
 & 012001, 007002, 007003, 007004, 010004, &
 & 002221, 002222, 007024, 012193, 002197/) 

INTEGER(KIND=JPIM), dimension( 4)                 :: B_index
INTEGER(KIND=JPIM), dimension( 4)                 :: B_list=(/ 010004, 012001, 011001, 011002/)

INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, satob_offset, errstat_offset
INTEGER(KIND=JPIM)                                :: sat_length, satob_length

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start

character(len=256), dimension(:), allocatable :: csgn

INTEGER(KIND=JPIM)                                :: ID_FREQ

INTEGER(KIND=JPIM)                                :: idataproc
INTEGER(KIND=JPIM)                                :: IKTDEXL,offset_subset,kk


! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout) :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SATOB',0,ZHOOK_HANDLE)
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
ENDIF


kel=kelem
if(ksup(6) > 1) then
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
ENDIF

ierr=0
call bufrex(iword,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
 & ksec4,kel,cnames,cunits,kvals,values,cvals,ierr) 

if(ierr /= 0)  then
  print*,'bufrex : error=',ierr
  call bexit(2)
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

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

!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)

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


!   rc = ODB_getsize(h, '@bufr_tables', nrows_bufr_tables, ncols_bufr_tables,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr_tables"-table: ',ncols_bufr_tables
!   write(0,*) 'No. of rows    in "bufr_tables"-table: ',nrows_bufr_tables

rc = ODB_getsize(h, '@bufr', nrows_bufr, ncols_bufr,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr"-table: ',ncols_bufr
!   write(0,*) 'No. of rows    in "bufr"-table: ',nrows_bufr

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat


rc = ODB_getsize(h, '@satob', nrows_satob, ncols_satob,poolno=pool_number)
!   write(0,*) 'No. of columns in "satob"-table: ',ncols_satob
!   write(0,*) 'No. of rows    in "satob"-table: ',nrows_satob



body_offset=nrows_body
bufr_offset=nrows_bufr
sat_offset =nrows_sat
satob_offset=nrows_satob
sequence_number=nrows_hdr
errstat_offset=nrows_errstat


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


nrows_body=number_of_variables*number_of_subsets  ! redefine nrows_body to numbers of variables

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=0

nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0

nrows_sat=number_of_subsets   ! number of subsets

if(.not. allocated(sat)) allocate(sat(nrows_sat, 0:ncols_sat))
sat=0


nrows_satob=number_of_subsets

if(.not. allocated(satob)) allocate(satob(nrows_satob, 0:ncols_satob))
    !-- initialize @satob carefully
satob(1:nrows_satob,0) = 0
satob(1:nrows_satob,1:ncols_satob) = -nvind

!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3)   !  1 to number of subsets


  ierr=0
  call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
  if(ierr /= 0) then
    print*,'bubox error'
    call bexit(2)
  ENDIF

  iobs=iobs+1
  sequence_number=sequence_number+1

!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    B_header_idx = 0

    do ix=1,size(B_header_idx)
      do iy=1,kbox
        if(B_header(ix) == kboxr(iy)) then
          B_header_idx(ix)=iy
          exit
        ENDIF
      ENDDO
    ENDDO

    B_index = 0

    do ix=1,size(B_list)
      do iy=1,kbox
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          exit
        ENDIF
      ENDDO
    ENDDO

  ENDIF



!     Create hdr
!     ---------

  if(B_header_idx(1)  /= 0) then

      ibst = my_nint(vals(B_header_idx(1))) ! satellite identifier
      idataproc = vals(2+klen) 


         IF(ibst.eq.783 .or. ibst.eq.784 ) THEN        
            IF(idataproc .eq. 98) THEN
! skew the satid number to 773/774 for CIMSS MODIS WINDS (MCIDAS)
               ibst=ibst-10          
            ENDIF         
         ENDIF            

    write(csgn(i),'(i3.3)') ibst
  else
    print*,'Satellite identifier not found'
    call bexit(2)
  ENDIF


  if(B_header_idx(4) /= 0 .and. B_header_idx(5) /= 0 .and. B_header_idx(6) /= 0) then
    idate=my_nint(vals(B_header_idx(4)))*10000+my_nint(vals(B_header_idx(5)))*100+my_nint(vals(B_header_idx(6)))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(B_header_idx(7) /= 0 .and. B_header_idx(8) /= 0) then
    itime=my_nint(vals(B_header_idx(7)))*10000+my_nint(vals(B_header_idx(8)))*100
    if(B_header_idx(9) /= 0 ) then
      itime=itime+int(vals(B_header_idx(9)))
    ENDIF
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(B_header_idx(10) /= 0 ) then
    br=B_header_idx(10)
  elseif(B_header_idx(12) /= 0 ) then
    br=B_header_idx(12)
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF
  ival=0
  irval=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23)                             ival=3
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)

!     qc longitude

  if(B_header_idx(11) /= 0 ) then
    br=B_header_idx(11)
  elseif(B_header_idx(13) /= 0 ) then
    br=B_header_idx(13)
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF

  ival=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23)                             ival= 3
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)




  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  hdr(iobs,i_ident)   = ibst            ! satellite ident
  if(B_header_idx(10) /= 0 .and. B_header_idx(11) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(10))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(11))        ! longitude
  elseif(B_header_idx(12) /= 0 .and. B_header_idx(13) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(12))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(13))        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_varno_presence)=12         ! presence of variables
  hdr(iobs,i_numlev)  = 1               ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_satinst)=nvind
  if(ksec1(7) == 87 .and. ibst >=200 .and. ibst <=299) then
    hdr(iobs,i_satinst)=998                     ! goes HD winds
  elseif(ksec1(7) == 87 .and. ibst == 783) then
    hdr(iobs,i_satinst)=997                     ! terra satellite modis winds
  elseif(ksec1(7) == 87 .and. ibst >=0 .and. ibst <=99) then
    hdr(iobs,i_satinst)=996                     ! Eumetsat HD winds
  elseif(ksec1(7) == 87 .and. ibst == 784) then
    hdr(iobs,i_satinst)=995                     ! aqua satellite modis winds
  ENDIF


  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) then
      if(B_list(j) == 012001) then

!          Coldest cluster Temperature 
!          ---------------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_t

        body(jobs,j_varno)  = val
        if(B_header_idx(17) /= 0 ) then
          body(jobs,j_vertco_type) = g_gpheight
          br=B_header_idx(17)
        elseif(B_header_idx(19)  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
          br=B_header_idx(19)
        elseif(B_header_idx(20) /= 0) then
          body(jobs,j_vertco_type) = g_pressure
          br=B_header_idx(20)
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3

        call sbyte(irval,ival,skip,width)

!          Temperature ( 012001)

        br=B_header_idx(16)
        ival=0


        skip=12
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(B_header_idx(17) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(17))
        elseif(B_header_idx(19) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(19))
        elseif(B_header_idx(20) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(20))
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      ENDIF

      cycle

    ENDIF


    select case( B_list(j))

    case( 011001)

!          Wind direction
!          --------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_dd
      body(jobs,j_varno)  = val
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)


      br=B_header_idx(14)
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(B_header_idx(14))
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
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      br=B_header_idx(15)
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(B_header_idx(15))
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
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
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
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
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

!          Temperature
!          -----------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_t

      body(jobs,j_varno)  = val
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      br=B_header_idx(16)
      ival=0
      if(ksec1(7) == 82) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3
      ENDIF


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      if(ksec1(7) == 87) then
        body(jobs,j_obsvalue)=-nvind
      else
        body(jobs,j_obsvalue)=vals(B_header_idx(16))
      ENDIF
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

  ENDDO   ! 1 to number of variables


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    bufr_offset=bufr_offset
    satob_offset=satob_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    length=number_of_variables

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length
         
    hdr(iobs,i_sat   )=sat_offset
    hdr(iobs,i_sat+1 )=1
 
    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables

    body_offset=body_offset+length
    sat_offset=sat_offset+1
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length


    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_sat   )=sat_offset
    hdr(iobs,i_sat+1 )=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  ENDIF



  sat(iobs,k_satid              ) = ibst

  if(i == 1 ) then
    sat(iobs,k_satob           ) = satob_offset
    sat(iobs,k_satob+1         ) = 1
  else
    satob_offset=satob_offset+1
    sat(iobs,k_satob           ) = satob_offset
    sat(iobs,k_satob+1         ) = 1

  ENDIF


  if(B_header_idx(2) /= 0 ) then
    satob(iobs,idx_satob%l_comp_method   ) = vals(B_header_idx(2))

! map comp. method=8 (reserved value) to 1 = IR as 3.9um IR winds are meant by NOAA/NESDIS
! satobfreq.F90 is changed:channel number will be added to the computational method 
! this remapping from 8 --> 1 is only temporarily!! It should be done during acquisition.
       IF( (ibst.eq.254. .or. ibst.eq.256.).and. &
      (satob(iobs,idx_satob%l_comp_method   ).eq.8.) ) THEN
         satob(iobs,idx_satob%l_comp_method   )=1.
      ENDIF

! update of the computational Method for satellites with more than one channel per band (computational Method)
      CALL SATOBFREQ(ibst,vals(B_header_idx(25)),ID_FREQ)
      satob(iobs,idx_satob%l_comp_method   )=satob(iobs,idx_satob%l_comp_method   )+ &
      ID_FREQ*100
  else
    satob(iobs,idx_satob%l_comp_method   ) =  nvind
  ENDIF
! make computation method also available in the header 
  hdr(iobs,i_sensor) = satob(iobs,idx_satob%l_comp_method   )

  if(B_header_idx(3) /= 0 ) then
    satob(iobs,idx_satob%l_instdata      ) = vals(B_header_idx(3))
  else
    satob(iobs,idx_satob%l_instdata      ) =   nvind
  ENDIF
      

  if(ksec1(7) == 87 ) then
      satob(iobs,idx_satob%l_dataproc      ) =  vals(2+klen) ! Identification of originating/generating centre
! for each centre the order of QI values is different, but should be harmonized here to put the following
! QI_1: FG-QI
! QI_2: rff
! QI_3: noFG-QI
! if not available set to nvind
      satob(iobs,idx_satob%l_QI_1          ) =  nvind
      satob(iobs,idx_satob%l_QI_2          ) =  nvind
      satob(iobs,idx_satob%l_QI_3          ) =  nvind
      if(satob(iobs,idx_satob%l_dataproc) == 254) then !EUMETSAT 
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = nvind
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+4*klen)
      endif 
      if(satob(iobs,idx_satob%l_dataproc) == 160) then !NOAA/NESDIS
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+3*klen)
         satob(iobs,idx_satob%l_QI_2          ) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+1*klen)
      endif 
      if(satob(iobs,idx_satob%l_dataproc) ==  98) then !CIMSS/WISCONSIN
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3          ) = nvind
      endif 
      if(satob(iobs,idx_satob%l_dataproc) ==  34) then !JMA
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = nvind
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+4*klen)
      endif 
      satob(iobs,idx_satob%l_segment_size_x) = vals(B_header_idx(21))
      satob(iobs,idx_satob%l_segment_size_y) = vals(B_header_idx(22))
      satob(iobs,idx_satob%l_zenith        ) = vals(B_header_idx(23))
      satob(iobs,idx_satob%l_tb            ) = vals(B_header_idx(24))
      satob(iobs,idx_satob%l_chan_freq     ) = vals(B_header_idx(25))
  else
      satob(iobs,idx_satob%l_dataproc      ) =  nvind
      satob(iobs,idx_satob%l_QI_1          ) =  nvind
      satob(iobs,idx_satob%l_QI_2          ) =  nvind
      satob(iobs,idx_satob%l_QI_3          ) =  nvind
      satob(iobs,idx_satob%l_segment_size_x) =  -nvind
      satob(iobs,idx_satob%l_segment_size_y) =  -nvind
      satob(iobs,idx_satob%l_zenith        ) =  -nvind
      satob(iobs,idx_satob%l_tb            ) =  -nvind
      satob(iobs,idx_satob%l_chan_freq     ) =  -nvind
  ENDIF
     
ENDDO   ! 1 to number of subsets



!   Fill in bufr message
!   --------------------
do iii=1,iword
  ibufr=ibufr+1
  bufr(ibufr,1)=kbuff(iii)
ENDDO



!   Write data into ODB
!   -------------------



where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
  hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
ENDWHERE

rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
deallocate(hdr)

where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
  errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
ENDWHERE

rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
deallocate(errstat)

where (body(1:nrows_body,1:ncols_body) == rvind)
  body(1:nrows_body,1:ncols_body)=-nvind
ENDWHERE

rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
deallocate(body)

where( sat(1:nrows_sat,1:ncols_sat) == rvind)
  sat(1:nrows_sat,1:ncols_sat)=-nvind
ENDWHERE

rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
deallocate(sat)

where( satob(1:nrows_satob,1:ncols_satob) == rvind)
  satob(1:nrows_satob,1:ncols_satob)=-nvind
ENDWHERE

rc = ODB_put(h, '@satob', satob, nrows_satob, poolno=pool_number)
deallocate(satob)

rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SATOB',1,ZHOOK_HANDLE)

end subroutine bufr2odb_satob
