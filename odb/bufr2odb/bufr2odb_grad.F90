subroutine bufr2odb_grad(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_grad*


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

!  Matt Szyndel 20050323 Added MTSAT and FY-2, removed MSG (to bufr2odb_msg)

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
REAL(KIND=JPRB), allocatable :: atovs(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)


INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_atovs, ncols_atovs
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


INTEGER(KIND=JPIM)                                :: i_001007
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007024, i_002252, i_002254, i_002251
INTEGER(KIND=JPIM)                                :: i_002197, i_002198, i_012195, i_012063
INTEGER(KIND=JPIM)                                :: i_010002, i_012196, i_020194
INTEGER(KIND=JPIM)                                :: i_008023h, i_std, i_operator



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 8)                 :: B_index
INTEGER(KIND=JPIM), dimension( 8)                 :: B_list=(/002252, 002254, 002251, 002197, 002198, &
 & 012195, 012196, 012063 /) 


INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, atovs_offset, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc, start_cloud, inc_cloud

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_GRAD',0,ZHOOK_HANDLE)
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

if(ksec3(3) == 0) then
  print*,'zero subsets'
  call bexit(2)
ENDIF
!   Set number of variables for geostationary radiances
!   ---------------------------------------------------
   
if(ksec1(7) >= 89  ) then
  number_of_variables=1
ENDIF


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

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

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

rc = ODB_getsize(h, '@atovs', nrows_atovs, ncols_atovs,poolno=pool_number)
!   write(0,*) 'No. of columns in "atovs"-table: ',ncols_atovs
!   write(0,*) 'No. of rows    in "atovs"-table: ',nrows_atovs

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
atovs_offset=nrows_atovs
errstat_offset=nrows_errstat

    
if(ksec1(7) == 89 ) then
      
  number_of_levels=6
else
  print*,'Unexpected obs type ',ksec1(7)
  call bexit(2)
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

if(.not. allocated(hdr)) allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_levels*number_of_subsets ! redefine nrows_body to numbers
!                                                                       of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0


nrows_sat=number_of_subsets 
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_atovs=number_of_subsets 
if(.not. allocated(atovs))  allocate(atovs(nrows_atovs, 0:ncols_atovs))
atovs=0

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



do i=1,ksec3(3),thinning   !  1 to number of subsets, step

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
    i_007024=0
    i_010002=0
    i_002252=0
    i_002254=0
    i_002251=0
    i_002197=0
    i_002198=0
    i_012195=0
    i_012063=0
      
    i_008023h=0
    i_std=0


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
      if(kboxr(ix) == 007024) i_007024=ix
        


!       verical coordinates

      if(kboxr(ix) == 010002) i_010002=ix

    ENDDO

    do ix=2,kapp
      i_operator=1+(ix-1)*klen
      if(kboxr(i_operator) == 224000) then
         k=(ix-1)*klen
         i_008023h=4+k
         if(nint(vals(i_008023h)) == 10) i_std=ix ! index to std column
      end if
    ENDDO
    B_index = 0

    do iy=1,kbox
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          if(B_index(ix) == 0) then
            B_index(ix)=iy
          else
            exit
          ENDIF
        ENDIF
      ENDDO
    ENDDO

  ENDIF

  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i3.3)') ibst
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
  hdr(iobs,i_stalt) = vals(i_010002)    ! station height
  hdr(iobs,i_varno_presence)=3072          ! presence of variables
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
      
!     Set sensor type for goes satellite to 22

  if(ibst >= 250 .and. ibst <260) then
    hdr(iobs,i_sensor)=22
    hdr(iobs,i_satinst)=615            ! IMAGER of NOAA 
  elseif((ibst >= 50 .and. ibst <55) .or. ibst==59) then
    hdr(iobs,i_sensor)=20
    hdr(iobs,i_satinst)=205            ! MVIRI Eumetsat
  elseif(ibst == 171) then
    hdr(iobs,i_sensor)=24
    hdr(iobs,i_satinst)=294            ! MTSAT-1R Imager (Japanese)
  elseif(ibst == 510) then
    print*,'BUFR Values not yet known for FY-2! ',ibst
    call bexit(2)
  else
    print*,'Not known satellite ',ibst
    call bexit(2)
  ENDIF

      
  if( ksec1(7) == 89  )then
    start=59
    start_cloud=28
  ENDIF



!     Loop through all levels
!     ------------------------

  entry_number=0

  do k=1,number_of_levels

    if( ksec1(7) == 89 )then
      inc=7
      start=start+8
      inc_cloud=4
      start_cloud=start_cloud+5
    ENDIF

    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 002252 ) i_002252=B_index(ix)
          if(B_list(ix) == 002254 ) i_002254=B_index(ix)
          if(B_list(ix) == 002251 ) i_002251=B_index(ix)
          if(B_list(ix) == 002197 ) i_002197=B_index(ix)
          if(B_list(ix) == 002198 ) i_002198=B_index(ix)
          if(B_list(ix) == 012195 ) i_012195=B_index(ix) !spectral radiance
          if(B_list(ix) == 012196 ) i_012196=B_index(ix) !radiance
          if(B_list(ix) == 012063 ) i_012063=B_index(ix) !brightness temperature
        ENDIF
      ENDDO
    ENDDO

    i_020194=0
    do iy=start_cloud,start_cloud+inc_cloud
      if(kboxr(iy) == 020194) i_020194=iy
    ENDDO

      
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
        if(i_002197  /= 0) then
          body(jobs,j_vertco_type) = g_tovs_cha
        else
          print*,'There is no pressure vertical coordinate'
          call bexit(2)
        ENDIF

        br=i_012063
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=0.0_JPRB
        body(jobs,j_entryno)=entry_number
        if(i_002197 /= 0) then
          body(jobs,j_press)=k
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_press_rl)=vals(i_020194)     ! Amount of segment cloud free
        body(jobs,j_obsvalue)=vals(i_012063)
           
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        if(i_std /= 0) then
           errstat(jobs, m_repres_error   ) = vals(i_012063+(i_std-1)*klen)
        else
           errstat(jobs, m_repres_error   ) = -nvind
        end if
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind



      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels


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

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

  else
    length=number_of_variables*number_of_levels
    body_offset=body_offset+length
    sat_offset=sat_offset+1
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

  ENDIF


  sat(iobs,k_satid           ) = ibst

  if(i == 1 ) then
    atovs_offset=atovs_offset 
    sat(iobs,k_atovs           ) = atovs_offset
    sat(iobs,k_atovs+1         ) = 1
  else
    atovs_offset=atovs_offset+1
    sat(iobs,k_atovs           ) = atovs_offset
    sat(iobs,k_atovs+1         ) = 1
  ENDIF

  atovs(iobs,idx_atovs%l_scanline)       =nvind
  atovs(iobs,idx_atovs%l_fov)            =nvind
  atovs(iobs,idx_atovs%l_station_height )=vals(i_010002)
  atovs(iobs,idx_atovs%l_zenith)         =vals(i_007024)
  atovs(iobs,idx_atovs%l_bearing_azimuth)=-nvind
  atovs(iobs,idx_atovs%l_solar_zenith)   =-nvind
  atovs(iobs,idx_atovs%l_solar_azimuth)  =-nvind

ENDDO   ! 1 to number of subsets



!   Fill in bufr message
!   --------------------
do iii=1,iword
  ibufr=ibufr+1
  bufr(ibufr,1)=kbuff(iii)
ENDDO



!   Write data into ODB
!   -------------------



if( iobs /=0 ) then

  where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
    hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
  deallocate(hdr)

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

  where( atovs(1:nrows_atovs,1:ncols_atovs) == rvind)
    atovs(1:nrows_atovs,1:ncols_atovs)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@atovs', atovs, nrows_atovs, poolno=pool_number)
  deallocate(atovs)

  where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
    errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
  deallocate(errstat)

  rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
  deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)

else
  deallocate(hdr)
  deallocate(body)
  deallocate(sat)
  deallocate(atovs)
  deallocate(bufr)
  deallocate(errstat)
!    deallocate(bufr_tables)
ENDIF

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_GRAD',1,ZHOOK_HANDLE)

end subroutine bufr2odb_grad
