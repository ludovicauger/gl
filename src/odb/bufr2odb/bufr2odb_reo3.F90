subroutine bufr2odb_reo3(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_reo3*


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
REAL(KIND=JPRB), allocatable :: reo3(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_reo3, ncols_reo3
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime


INTEGER(KIND=JPIM)                 :: ikk
INTEGER(KIND=JPIM)                 :: ikel
INTEGER(KIND=JPIM)                 :: iikel
INTEGER(KIND=JPIM)                 :: ijj
INTEGER(KIND=JPIM)                 :: ij
INTEGER(KIND=JPIM)                 :: ksec33
INTEGER(KIND=JPIM)                 :: kdlen, kk
REAL(KIND=JPRB), dimension(kvals)  :: values1


INTEGER(KIND=JPIM)                                :: i_001007, i_002019, i_002172
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_027001, i_028001
INTEGER(KIND=JPIM)                                :: i_007022, i_005043, i_020010, i_020016, i_033003
INTEGER(KIND=JPIM)                                :: i_010040, i_007004, i_015020, i_010002
INTEGER(KIND=JPIM)                                :: i_012101, i_013098
    


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 5)                 :: B_index
INTEGER(KIND=JPIM), dimension( 5)                 :: B_list=(/007004, 015020, 010002, 012101, 013098/)



INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, reo3_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, kobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc
INTEGER(KIND=JPIM)                                :: number_of_levels_1
INTEGER(KIND=JPIM)                                :: sat_inst_idx

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_REO3',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
kobs=0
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

!   Set number of variables for temp and pilot
!   ------------------------------------------
   
call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

!   Find position of satellite instrument

sat_inst_idx=0
do i=1,ktdexl
  if(ktdexp(i) == 002019) then
    sat_inst_idx=i
    exit
  ENDIF
ENDDO

if(ksec1(7) == 206 ) then
  number_of_variables=1
  if(nint(values(sat_inst_idx)) ==  161 .or. &
   & nint(values(sat_inst_idx)) ==  172 .or. &
   & nint(values(sat_inst_idx)) ==  386 ) number_of_variables=3 
else
  print*,'Wrong subtype for reo3 data ', ksec1(7)
  call bexit(2)
ENDIF



if( thinning > 1 ) then

  ierr=0
  call buukey(ksec1,ksec2,key,ksup,ierr)
  if(ierr /= 0) then
    call bexit(2)
  ENDIF

  ii=0
  do i=1,ksup(6),thinning
    ii=ii+1
    ikel=(i-1)*kel
    iikel=(ii-1)*kel
    do j=1,ksup(5)
      ij=j+ikel
      ijj=j+iikel
      values1(ijj)=values(ij)
    ENDDO
  ENDDO

  kk=0
  do  k=1,ksup(5)
    if(ktdexp(k) == 31001 .or. ktdexp(k) == 31002 .or. ktdexp(k) == 31000) then
      kk=kk+1
      kdata(kk)=my_nint(values1(k))
    ENDIF
  ENDDO

  kdlen=2
  if(kk /= 0) kdlen=kk

  ksec33=ksec3(3)
  ksec3(3)=ii
  ksup(6)=ii

  ierr=0
  call bucrekey(ktdexp,ksup,ksec1,key,values1,cvals,ierr)
  if(ierr /= 0) then
    print*,'bucrekey error ' ,ierr
    call bexit(2)
  ENDIF

  call bupkey(key,ksec1,ksec2,ierr)
  if(ierr /= 0) call bexit(2)

  ierr=0
  kbufl=iword*nbytpw
  call bufren(ksec0,ksec1,ksec2,ksec3,ksec4, &
   & ktdlen,ktdlst,kdlen,kdata,kel,kvals, &
   & values1,cvals,kbufl,kbuff,ierr) 
  if(ierr > 0 ) then
    print*,'bufren error ', ierr
    call bexit(2)
  ENDIF

  iword=kbufl
  ksec3(3)=ksec33
  ksup (6)=ksec33

ENDIF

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


do  ik=ist,iend
 
  call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
 
!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

ENDDO
do ix=1,kbox
  if(kboxr(ix) == 010040 ) i_010040=ix
ENDDO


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

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

rc = ODB_getsize(h, '@reo3', nrows_reo3, ncols_reo3,poolno=pool_number)
!   write(0,*) 'No. of columns in "reo3"-table: ',ncols_reo3
!   write(0,*) 'No. of rows    in "reo3"-table: ',nrows_reo3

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
reo3_offset=nrows_reo3
errstat_offset=nrows_errstat

    
if(ksec1(7) == 206 ) then
  number_of_levels=nint(vals(i_010040))
ENDIF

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
ENDIF

nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
                                                                       ! of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=0



nrows_sat=number_of_subsets
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_reo3=number_of_subsets
if(.not. allocated(reo3))  allocate(reo3(nrows_reo3, 0:ncols_reo3))
reo3=0


nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0


!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3),thinning   !  1 to number of subsets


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


    i_001007=0
    i_002019=0
    i_002172=0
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
    i_027001=0
    i_028001=0
    i_007022=0
    i_005043=0
    i_020010=0
    i_020016=0
    i_033003=0
    i_010040=0
    i_010002=0
    i_015020=0
    i_007004=0
    i_012101=0
    i_013098=0


    do ix=1,kbox 
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 002019) i_002019=ix
      if(kboxr(ix) == 002172) i_002172=ix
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
      if(kboxr(ix) == 027001 .and. i_027001 == 0) i_027001=ix
      if(kboxr(ix) == 028001 .and. i_028001 == 0) i_028001=ix 
      if(kboxr(ix) == 007022) i_007022=ix
      if(kboxr(ix) == 005043) i_005043=ix
      if(kboxr(ix) == 020010) i_020010=ix
      if(kboxr(ix) == 020016) i_020016=ix
      if(kboxr(ix) == 033003) i_033003=ix
      if(kboxr(ix) == 010040) i_010040=ix

!       verical coordinates



    ENDDO

    B_index = 0

!     do iy=1,kbox 
!     do ix=1,size(B_list)
!       if(kboxr(iy) == B_list(ix)) then
!          if(B_index(ix) == 0) then
!             B_index(ix)=iy
!          else
!             exit
!          end if
!        end if
!     end do
!     end do

  ENDIF

  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i8)') ibst
  ENDIF


  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0 .and. i_004006 /= 0) then
    itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(i_005001 /= 0 ) then
    br=i_005001
  elseif(i_005002 /= 0 ) then
    br=i_005002
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF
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
  ENDIF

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
  ENDIF
  hdr(iobs,i_stalt) = -nvind    ! station height
  hdr(iobs,i_varno_presence)=4096       ! varoable presence
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF

!  hdr(iobs,i_sensor)= nvind
  hdr(iobs,i_satinst)=vals(i_002019)
  hdr(iobs,i_sensor)=hdr(iobs,i_satinst)

!     if(ibst == 2) then
!       hdr(iobs,i_sensor)= nvind
!       hdr(iobs,i_satinst)=170    ! GOMI/I
!     elseif(ibst == 60) then    
!       hdr(iobs,i_sensor)= nvind
!       hdr(iobs,i_satinst)=vals(i_002019)  ! Envisat ( gomos 172, mipas 161, sciamachy 175)
!     else
!       hdr(iobs,i_satinst)= 363   ! SBUV/I
!       hdr(iobs,i_sensor)= nvind
!     end if
      
      

!     Set body table 

!     Ozone
!     -----

  entry_number=0
  if(hdr(iobs,i_satinst) == 161) then
    start=28
    inc=5
  elseif( hdr(iobs,i_satinst) == 172) then
    start=28
    inc=5
  elseif( hdr(iobs,i_satinst) == 386) then
    start=28
    inc=5
  else
    start=30
    inc=3
  ENDIF

  number_of_levels_1=nint(vals(i_010040))

!     Loop through all levels
!     ------------------------

  do k=1,number_of_levels_1

    if(hdr(iobs,i_satinst) == 172) then
!        GOMOS
      start=start+6
    elseif(hdr(iobs,i_satinst) == 161) then
!        MIPAS
      start=start+6
    elseif(hdr(iobs,i_satinst) == 386) then
!        MLS
      start=start+6
    else
      start=start+4
    ENDIF

    B_index = 0
    i_007004=0
    i_015020=0
    i_010002=0
    i_012101=0
    i_013098=0


    do iy=start,start+inc


      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 007004 .and. i_007004 == 0 ) i_007004=B_index(ix)
          if(B_list(ix) == 015020 ) i_015020=B_index(ix)
          if(B_list(ix) == 010002 ) i_010002=B_index(ix)
          if(B_list(ix) == 012101 ) i_012101=B_index(ix)
          if(B_list(ix) == 013098 ) i_013098=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

      

!     Loop through variables
!     ----------------------

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 015020)

!          O3 ozone
!          --------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_o3lay
        body(jobs,j_varno)  = val
        body(jobs,j_vertco_type) = g_pressure

        br=i_015020
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        body(jobs,j_press)=vals(i_007004)
        body(jobs,j_press_rl)=vals(i_007004+1)
        body(jobs,j_obsvalue)=vals(i_015020)
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

!          Height in aux_1
        body(jobs,j_aux_1)=vals(i_010002)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = vals(i_015020+klen)
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      case( 012101)

!          Temprerature
!          --------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_t
        body(jobs,j_varno)  = val
        body(jobs,j_vertco_type) = g_pressure

        br=i_012101
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        body(jobs,j_press)=vals(i_007004)
        body(jobs,j_press_rl)=vals(i_007004+1)
        body(jobs,j_obsvalue)=vals(i_012101)
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

!          Height in aux_1
        body(jobs,j_aux_1)=vals(i_010002)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = vals(i_012101+klen)
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      case( 013098)

!          PWC
!          --------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_pwc
        body(jobs,j_varno)  = val
        body(jobs,j_vertco_type) = g_pressure

        br=i_013098
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        body(jobs,j_press)=vals(i_007004)
        body(jobs,j_press_rl)=vals(i_007004+1)
        body(jobs,j_obsvalue)=vals(i_013098)
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

!          Height in aux_1
        body(jobs,j_aux_1)=vals(i_010002)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = vals(i_013098+klen)
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind


      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels


!     Set reo3 table

  kobs=kobs+1
      
  reo3(kobs,idx_reo3%l_instrument_type) = vals(i_002019)
  reo3(kobs,idx_reo3%l_product_type)    = vals(i_002172)
  reo3(kobs,idx_reo3%l_lat_fovcorner_1) = vals(i_027001)
  reo3(kobs,idx_reo3%l_lat_fovcorner_2) = vals(i_027001+2)
  reo3(kobs,idx_reo3%l_lat_fovcorner_3) = vals(i_027001+4)
  reo3(kobs,idx_reo3%l_lat_fovcorner_4) = vals(i_027001+6)
  reo3(kobs,idx_reo3%l_lon_fovcorner_1) = vals(i_028001)
  reo3(kobs,idx_reo3%l_lon_fovcorner_2) = vals(i_028001+2)
  reo3(kobs,idx_reo3%l_lon_fovcorner_3) = vals(i_028001+4)
  reo3(kobs,idx_reo3%l_lon_fovcorner_4) = vals(i_028001+6)
  reo3(kobs,idx_reo3%l_solar_elevation) = vals(i_007022)
  reo3(kobs,idx_reo3%l_fov            ) = vals(i_005043)
  reo3(kobs,idx_reo3%l_cloud_cover    ) = vals(i_020010)
  reo3(kobs,idx_reo3%l_cloud_top_press) = vals(i_020016)
  reo3(kobs,idx_reo3%l_quality_retrieval)=vals(i_033003)
  reo3(kobs,idx_reo3%l_number_layers  ) = vals(i_010040)
      
       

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

  ENDIF


  sat(iobs,k_satid           ) = ibst

  if(i == 1 ) then
    reo3_offset=reo3_offset 
    sat(iobs,k_reo3           ) = reo3_offset
    sat(iobs,k_reo3+1         ) = 1
  else
    reo3_offset=reo3_offset+1
    sat(iobs,k_reo3           ) = reo3_offset
    sat(iobs,k_reo3+1         ) = 1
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

where( reo3(1:nrows_reo3,1:ncols_reo3) == rvind)
  reo3(1:nrows_reo3,1:ncols_reo3)=-nvind
ENDWHERE

rc = ODB_put(h, '@reo3', reo3, nrows_reo3, poolno=pool_number)
deallocate(reo3)

rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_REO3',1,ZHOOK_HANDLE)

end subroutine bufr2odb_reo3
