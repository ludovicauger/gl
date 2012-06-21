subroutine odb2bufr_dep_001(output_unit,error)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *odb2bufr_dep*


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
USE init_module
USE bufr_module
USE odbaccess_module
USE odb2bufr_varindex_module

implicit none

INTEGER(KIND=JPIM) , intent(inout)    :: output_unit
INTEGER(KIND=JPIM) , intent(inout)    :: error

INTEGER(KIND=JPIM)                  :: status, event1,rejected,not_analysis_varno
!---------------------------------------------------------------------------------------------------
INTEGER(KIND=JPIM)                  :: year,iyear
INTEGER(KIND=JPIM)                  :: month
INTEGER(KIND=JPIM)                  :: day
INTEGER(KIND=JPIM)                  :: hour
INTEGER(KIND=JPIM)                  :: minute
INTEGER(KIND=JPIM)                  :: second
INTEGER(KIND=JPIM)                  :: no_elements
REAL(KIND=JPRB)                    :: latitude
REAL(KIND=JPRB)                    :: longitude
REAL(KIND=JPRB)                    :: statalt
INTEGER(KIND=JPIM)                  :: reminder
INTEGER(KIND=JPIM)                  :: datum
INTEGER(KIND=JPIM)                  :: time
INTEGER(KIND=JPIM), parameter      :: template_len=40
INTEGER(KIND=JPIM), dimension(template_len)  :: template
INTEGER(KIND=JPIM), dimension(template_len)  :: templateidx
INTEGER(KIND=JPIM)                  :: iptsub
INTEGER(KIND=JPIM)                  :: kel
INTEGER(KIND=JPIM)                  :: kdleng
INTEGER(KIND=JPIM)                  :: station_o
character(len=8)        :: yident
INTEGER(KIND=JPIM)                  :: first
INTEGER(KIND=JPIM)                  :: ival
INTEGER(KIND=JPIM)                  :: i_001001, i_001002, i_004001, i_004002
INTEGER(KIND=JPIM)                  :: i_004003, i_004004, i_004005, i_005001
INTEGER(KIND=JPIM)                  :: i_006001, i_007001, i_007004, i_011192
INTEGER(KIND=JPIM)                  :: i_011193, i_010195, i_012004, i_013192
INTEGER(KIND=JPIM)                  :: i_225000, i_236000, i_031031, i_001031
INTEGER(KIND=JPIM)                  :: i_001032, i_008024, i_225255, i_033210
INTEGER(KIND=JPIM)                  :: i_033211, i_001005, i_001011, i_001006
INTEGER(KIND=JPIM)                  :: i_012001, i_013003, i_011003, i_011004
INTEGER(KIND=JPIM)                  :: i_237000, i_001063
INTEGER(KIND=JPIM)                  :: i_237000old, i_225255old, i_008024old, i_225000old
INTEGER(KIND=JPIM)                  :: i_033210old, i_033211old

!   Local variable


INTEGER(KIND=JPIM)                  :: i,j , jj, ij, isubtype, ii, k, station_type
INTEGER(KIND=JPIM)                  :: iret
INTEGER(KIND=JPIM)                  :: iunit
INTEGER(KIND=JPIM)                  :: ierr
INTEGER(KIND=JPIM)                  :: ilen
INTEGER(KIND=JPIM)                  :: ioffset
INTEGER(KIND=JPIM)                  :: n
INTEGER(KIND=JPIM)                  :: jbodyold
INTEGER(KIND=JPIM)                  :: rdbtype, ijbody, ios

INTEGER(KIND=JPIM), parameter      :: number_of_departures=4

INTEGER(KIND=JPIM),parameter        :: subsets_to_pack=250
INTEGER(KIND=JPIM)                  :: isubs

REAL(KIND=JPRB)                    :: dep_val
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-------------------------------------------------------------------------------
! subroutine interface

interface

subroutine get_templateidx(ksubtype,ktdlen,ktdlst,kdlen,kdata,ktemplate, ktemplateidx)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM)              , intent(inout):: ksubtype
INTEGER(KIND=JPIM)              , intent(inout):: ktdlen
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktdlst
INTEGER(KIND=JPIM)              , intent(inout):: kdlen
INTEGER(KIND=JPIM), dimension(:), intent(inout):: kdata
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktemplate
INTEGER(KIND=JPIM), dimension(:), intent(inout):: ktemplateidx
end subroutine get_templateidx

end interface

interface
subroutine create_bitmap(sidx,no_elements,no_subsets,kelem, bitmap)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM),  intent(inout)  :: sidx
INTEGER(KIND=JPIM),  intent(inout)  :: no_elements
INTEGER(KIND=JPIM),  intent(inout)  :: no_subsets
INTEGER(KIND=JPIM),  intent(inout)  :: kelem
REAL(KIND=JPRB) , dimension(:),intent(inout) :: bitmap
end subroutine create_bitmap
end interface


!--------------------------------------------------------------------------------



IF (LHOOK) CALL DR_HOOK('ODB2BUFR_DEP_001',0,ZHOOK_HANDLE)
isubs=0
jbufr = 0
bufr_offset = -1
jbody = 1
values=rvind



!   Create content of section 3


n=1
ktdlst( n)=001031
n=n+1
ktdlst( n)=001032
if(subtype >=9 .and.subtype <= 14) then
  n=n+1
  ktdlst( n)=001011
elseif(subtype == 19) then
  n=n+1
  ktdlst( n)=001011
elseif(subtype == 140) then
  n=n+1
  ktdlst( n)=001063
else
  n=n+1
  ktdlst( n)=001001
  n=n+1
  ktdlst( n)=001002
ENDIF
n=n+1
ktdlst( n)=004001
n=n+1
ktdlst( n)=004002
n=n+1
ktdlst( n)=004003
n=n+1
ktdlst( n)=004004
n=n+1
ktdlst( n)=004005
n=n+1
ktdlst( n)=005001
n=n+1
ktdlst( n)=006001
n=n+1
ktdlst( n)=007001
n=n+1
ktdlst( n)=007004
n=n+1
ktdlst( n)=011192
n=n+1
ktdlst( n)=011193
n=n+1
ktdlst( n)=010195
n=n+1
ktdlst( n)=012004
n=n+1
ktdlst( n)=013192
n=n+1
ktdlst( n)=225000
n=n+1
ktdlst( n)=236000
n=n+1
ktdlst( n)=101006
n=n+1
ktdlst( n)=031031
n=n+1
ktdlst( n)=001031
n=n+1
ktdlst( n)=001032
n=n+1
ktdlst( n)=008024
n=n+1
ktdlst( n)=101006
n=n+1
ktdlst( n)=225255
do ij=1,number_of_updates
  do jj=1,number_of_departures
    n=n+1
    ktdlst( n)=225000
    n=n+1
    ktdlst( n)=237000
    n=n+1
    ktdlst( n)=001031
    n=n+1
    ktdlst( n)=001032
    n=n+1
    ktdlst( n)=008024
    n=n+1
    ktdlst( n)=033210
    n=n+1
    ktdlst( n)=033211
    n=n+1
    ktdlst( n)=101006
    n=n+1
    ktdlst( n)=225255
  ENDDO
ENDDO

n=n+1
ktdlst( n)=225000
n=n+1
ktdlst( n)=237000
n=n+1
ktdlst( n)=001031
n=n+1
ktdlst( n)=001032
n=n+1
ktdlst( n)=008024
n=n+1
ktdlst( n)=033210
n=n+1
ktdlst( n)=033211
n=n+1
ktdlst( n)=101006
n=n+1
ktdlst( n)=225255

ktdlen=n

n=1
template(n)=001031
n=n+1
template(n)=001032
if(subtype >=9 .and.subtype <= 14) then
  n=n+1
  template( n)=001011
elseif(subtype == 19) then
  n=n+1
  template( n)=001011
elseif(subtype == 140) then
  n=n+1
  template( n)=001063
else
  n=n+1
  template( n)=001001
  n=n+1
  template( n)=001002
ENDIF
n=n+1
template(n)=004001
n=n+1
template(n)=004002
n=n+1
template(n)=004003
n=n+1
template(n)=004004
n=n+1
template(n)=004005
n=n+1
template(n)=005001
n=n+1
template(n)=006001
n=n+1
template(n)=007001
n=n+1
template(n)=007004
n=n+1
template(n)=011192
n=n+1
template(n)=011193
n=n+1
template(n)=010195
n=n+1
template(n)=012004
n=n+1
template(n)=013192
n=n+1
template(n)=225000
n=n+1
template(n)=236000
n=n+1
template(n)=031031
n=n+1
template(n)=008024
n=n+1
template(n)=033210
n=n+1
template(n)=033211
n=n+1
template(n)=225255
n=n+1
template(n)=237000
     

call get_templateidx(subtype,ktdlen,ktdlst,kdleng,kdata,template,templateidx)


n=1
i_001031=templateidx(n)
n=n+1
i_001032=templateidx(n)
if(subtype >=9 .and.subtype <= 14) then
  n=n+1
  i_001011=templateidx(n)
elseif(subtype == 19) then
  n=n+1
  i_001011=templateidx(n)
elseif(subtype == 140) then
  n=n+1
  i_001063=templateidx(n)
else
  n=n+1
  i_001001=templateidx(n)
  n=n+1
  i_001002=templateidx(n)
ENDIF
n=n+1
i_004001=templateidx(n)
n=n+1
i_004002=templateidx(n)
n=n+1
i_004003=templateidx(n)
n=n+1
i_004004=templateidx(n)
n=n+1
i_004005=templateidx(n)
n=n+1
i_005001=templateidx(n)
n=n+1
i_006001=templateidx(n)
n=n+1
i_007001=templateidx(n)
n=n+1
i_007004=templateidx(n)
n=n+1
i_011192=templateidx(n)
n=n+1
i_011193=templateidx(n)
n=n+1
i_010195=templateidx(n)
n=n+1
i_012004=templateidx(n)
n=n+1
i_013192=templateidx(n)
n=n+1
i_225000=templateidx(n)
n=n+1
i_236000=templateidx(n)
n=n+1
i_031031=templateidx(n)
n=n+1
i_008024=templateidx(n)
n=n+1
i_033210=templateidx(n)
n=n+1
i_033211=templateidx(n)
n=n+1
i_225255=templateidx(n)
n=n+1
i_237000=templateidx(n)



kel=kvals/subsets_to_pack
if(kel > kelem) kel=kelem

first=1
i_225000old=i_225000
i_008024old=i_008024
i_225255old=i_225255
i_237000old=i_237000
i_033210old=i_033210
i_033211old=i_033211

do jhdr=1,nrows_hdr

  i_225000=i_225000old
  i_008024=i_008024old
  i_225255=i_225255old
  i_237000=i_237000old
  i_033210=i_033210old
  i_033211=i_033211old

  isubs=isubs+1


  if (hdr(jhdr,1) /= bufr_offset) then ! Need next BUFR-message ?

    if (jbufr > 0) then
!          ilen=bufrlen(jbufr)*4
!          call pbwrite(iunit,tmpbufr,ilen,ierr)
    ENDIF

    jbufr = jbufr + 1
    tmpbufr(1:bufrlen(jbufr)) = bufr(bufroff(jbufr)+1:bufroff(jbufr)+bufrlen(jbufr),1)
    bufr_offset = hdr(jhdr,1)
  endif
!----------------------
!     Create bufr message containing analysis variables and departures




  iptsub=(isubs-1)*kel

 
  isubtype=hdr(jhdr,i_subtype)
  station_type=hdr(jhdr,i_station_type)

  datum  =nint(hdr(jhdr,i_date))
  year=datum/10000
  reminder=datum - year*10000
  month=reminder/100
  day=reminder - month*100

  time   =nint(hdr(jhdr,i_time))
  hour=time/10000
  reminder=time - hour*10000
  minute=reminder/100
  second=reminder - minute*100

  yident=transfer(hdr(jhdr,i_statid),yident)
  if( subtype >= 1 .and. subtype <=3 ) then
    read(yident,'(i8)',iostat=ios) station_o
    if(ios /= 0) then
      print*,'Internal read error ',ios
      print*,'Statid =',yident , ' Subtype =',isubtype
      print*,'station_o set to zero'
      station_o=0
    ENDIF
  ENDIF


  latitude=hdr(jhdr,i_lat)
  longitude=hdr(jhdr,i_lon)

  statalt  =hdr(jhdr,i_stalt)

  if(first == 1 ) then
!           Create bufr section 0
!           ------------------------

    ksec0(  1)=0        ! total lenght of section 0
    ksec0(  2)=0        ! total length of bufr message
    ksec0(  3)=3        ! bufr edition number

!           Create content of section 1

    ksec1(  1)=18       ! length of section 1 in bytes
    ksec1(  2)=3        ! bufr edition number
    ksec1(  3)=98       ! Originating centre
    ksec1(  4)=1        ! Update sequence number
    ksec1(  5)=0        ! Presence of section 2
    ksec1(  6)=bufrtype
    ksec1(  7)=isubtype
    ksec1(  8)=1        ! Version numbeer of local tables used
    if(year > 2000) then
      iyear=year-2000
    else
      iyear=year-1900
    ENDIF
    ksec1(  9)=iyear     ! Year
    ksec1( 10)=month
    ksec1( 11)=day
    ksec1( 12)=hour
    ksec1( 13)=minute
    ksec1( 14)=0        ! bufr master table
    ksec1( 15)=6        ! version number of master tables used
    ksec1( 16)=0        ! Originating subcentre
    ksec1( 17)=0
    ksec1( 18)=0


    first=0
  ENDIF

  values(i_001031+iptsub)=98.0_JPRB
  values(i_001032+iptsub)=66.0_JPRB
  if( subtype >= 1 .and. subtype <=8) then
    values(i_001001+iptsub)=station_o/1000
    values(i_001002+iptsub)=station_o - (station_o/1000)*1000
  elseif(subtype >=14 .and. subtype <= 18) then
    values(i_001001+iptsub)=station_o/1000
    values(i_001002+iptsub)=station_o - (station_o/1000)*1000
  elseif(subtype >= 9 .and. subtype <=14) then
    ival=jhdr*1000+9
    cvals(jhdr)=yident
    values(i_001011+iptsub)=real(ival)
  elseif(subtype == 19) then
    ival=jhdr*1000+9
    cvals(jhdr)=yident
    values(i_001011+iptsub)=real(ival)
  elseif(subtype == 140) then
    ival=jhdr*1000+8
    cvals(jhdr)=yident
    values(i_001063+iptsub)=real(ival)
  else
    values(i_001001+iptsub)=station_o/1000
    values(i_001002+iptsub)=station_o - (station_o/1000)*1000
  ENDIF
  values(i_004001+iptsub)=year
  values(i_004002+iptsub)=month
  values(i_004003+iptsub)=day
  values(i_004004+iptsub)=hour
  values(i_004005+iptsub)=minute
  values(i_005001+iptsub)=latitude
  values(i_006001+iptsub)=longitude
       
  jbodyold=jbody

  values(i_225000+iptsub)=0.0_JPRB
  values(i_236000+iptsub)=0.0_JPRB
  values(i_008024-2+iptsub)=98.0_JPRB    ! Originating centre
  values(i_008024-1+iptsub)=65.0_JPRB    ! originating application 4Dvar
  values(i_008024  +iptsub)=32.0_JPRB    ! departure significance
         

  do while (body(jbody,1) == bufr_offset)

    select case ( nint(body(jbody,j_varno)))

    case (  110 )
!                            Pressure
      if(body(jbody,j_obsvalue) /= rvind) then
        status=nint(body(jbody,j_status))
        event1=nint(body(jbody,j_event1))
        call gbyte(status,rejected,29,1)
        call gbyte(event1,not_analysis_varno,15,1)
        if( rejected == 1 .and. not_analysis_varno == 1) then
        else
          values(i_007004+iptsub)=body(jbody,j_obsvalue)
          values(i_225255+iptsub)=body(jbody,j_fg_depar)
        ENDIF
      ENDIF
    case (   41 )
!                            u wind component 10 m
      values(i_011192+iptsub)=body(jbody,j_obsvalue)
      values(i_225255+1+iptsub)=body(jbody,j_fg_depar)
      if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)


    case (   42 )
!                            v wind component 10 m
      values(i_011193+iptsub)=body(jbody,j_obsvalue)
      values(i_225255+2+iptsub)=body(jbody,j_fg_depar)
      if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)

    case (    1 )
!                            Height
      values(i_010195+iptsub)=rvind
      if(body(jbody,j_obsvalue) /= rvind) then
        values(i_010195+iptsub)=body(jbody,j_obsvalue)/9.8065_JPRB
      ENDIF
      values(i_225255+3+iptsub)=rvind
      if(body(jbody,j_fg_depar) /= rvind) then
        values(i_225255+3+iptsub)=body(jbody,j_fg_depar)/9.8065_JPRB
      ENDIF
      if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)

    case (   39 )
!                            Temperature 2 m
      values(i_012004+iptsub)=body(jbody,j_obsvalue)
      values(i_225255+4+iptsub)=body(jbody,j_fg_depar)
      if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)


    case (   58 )
!                             Relative humidity 2 m
      values(i_013192+iptsub)=rvind
      if(body(jbody,j_obsvalue) /= rvind) then
        values(i_013192+iptsub)=body(jbody,j_obsvalue)*100.0_JPRB
      ENDIF
      values(i_225255+5+iptsub)=rvind
      if(body(jbody,j_fg_depar) /= rvind) then
        values(i_225255+5+iptsub)= body(jbody,j_fg_depar)*100
      ENDIF
      if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)

    case default

      if(body(jbody,j_vertco_type) == 1.0_JPRB) then
!                    values(i_007004+iptsub)=body(jbody,j_press)
      elseif(body(jbody,j_vertco_type) == 2.0_JPRB) then
        values(i_010195+iptsub)=rvind
        if(body(jbody,j_press) /= rvind) then
          values(i_010195+iptsub)=body(jbody,j_press)/9.8065_JPRB
        ENDIF
      ENDIF

    end select


    jbody = jbody + 1
    if(jbody > nrows_body) then
      exit
    ENDIF

  enddo ! do while (body ...

  i_225000=i_237000-1
  i_008024=i_237000+3
  i_225255=i_237000+6
  i_033210=i_237000+4
  i_033211=i_237000+5

  do ii=1,number_of_updates

    do i=1,number_of_departures

      jbody=jbodyold

      values(i_225000+iptsub)=0.0_JPRB
      values(i_237000+iptsub)=0.0_JPRB
      values(i_008024-2+iptsub)=98.0_JPRB    ! Originating centre
      values(i_008024-1+iptsub)=65.0_JPRB    ! originating application 4Dvar
      values(i_008024  +iptsub)=33.0_JPRB ! departure significance
      values(i_033210+iptsub)=ii    ! increment update
      if( i == 1 ) then
        values(i_033211+iptsub)=0.0_JPRB ! minimisation number
      elseif(i == 2 ) then
        values(i_033211+iptsub)=1001.0_JPRB ! minimisation number
      elseif(i == 3 ) then
        values(i_033211+iptsub)=1002.0_JPRB ! minimisation number
      elseif(i == 4 ) then
        values(i_033211+iptsub)=999.0_JPRB
      ENDIF




      do while (body(jbody,1) == bufr_offset)

        select case ( nint(body(jbody,j_varno)))

        case (  110 )
!                            Pressure
          if(body(jbody,j_obsvalue) /= rvind) then
            status=nint(body(jbody,j_status))
            event1=nint(body(jbody,j_event1))
            call gbyte(status,rejected,29,1)
            call gbyte(event1,not_analysis_varno,15,1)
            if( rejected == 1 .and. not_analysis_varno == 1) then
              ijbody=0
            else
              ijbody=jbody
            ENDIF
          ENDIF

          if(ijbody /=0 ) then
            if(ii == 1 ) then   ! update number
              if(i == 1 ) then
                dep_val=update_1(jbody,k_initial)
              elseif(i == 2 ) then
                dep_val=update_1(jbody,k_hires)
              elseif(i == 3 ) then
                dep_val=update_1(jbody,k_lores)
              elseif(i == 4 ) then
                dep_val=update_1(jbody,k_final)
              ENDIF

            elseif(ii == 2 ) then
              if(i == 1 ) then
                dep_val=update_2(jbody,l_initial)
              elseif(i == 2 ) then
                dep_val=update_2(jbody,l_hires)
              elseif(i == 3 ) then
                dep_val=update_2(jbody,l_lores)
              elseif(i == 4 ) then
                dep_val=update_2(jbody,l_final)
              ENDIF

            elseif(ii == 3 ) then
              if(i == 1 ) then
                dep_val=update_3(jbody,n_initial)
              elseif(i == 2 ) then
                dep_val=update_3(jbody,n_hires)
              elseif(i == 3 ) then
                dep_val=update_3(jbody,n_lores)
              elseif(i == 4 ) then
                dep_val=update_3(jbody,n_final)
              ENDIF

            ENDIF

            values(i_225255+iptsub)=dep_val
          ENDIF
        case (   41 )
!                            u wind component 10 m

          if(ii == 1 ) then   ! update number
            if(i == 1 ) then
              dep_val=update_1(jbody,k_initial)
            elseif(i == 2 ) then
              dep_val=update_1(jbody,k_hires)
            elseif(i == 3 ) then
              dep_val=update_1(jbody,k_lores)
            elseif(i == 4 ) then
              dep_val=update_1(jbody,k_final)
            ENDIF

          elseif(ii == 2 ) then
            if(i == 1 ) then
              dep_val=update_2(jbody,l_initial)
            elseif(i == 2 ) then
              dep_val=update_2(jbody,l_hires)
            elseif(i == 3 ) then
              dep_val=update_2(jbody,l_lores)
            elseif(i == 4 ) then
              dep_val=update_2(jbody,l_final)
            ENDIF

          elseif(ii == 3 ) then
            if(i == 1 ) then
              dep_val=update_3(jbody,n_initial)
            elseif(i == 2 ) then
              dep_val=update_3(jbody,n_hires)
            elseif(i == 3 ) then
              dep_val=update_3(jbody,n_lores)
            elseif(i == 4 ) then
              dep_val=update_3(jbody,n_final)
            ENDIF

          ENDIF

          values(i_225255+1+iptsub)=dep_val


        case (   42 )
!                            v wind component 10 m


          if(ii == 1 ) then   ! update number
            if(i == 1 ) then
              dep_val=update_1(jbody,k_initial)
            elseif(i == 2 ) then
              dep_val=update_1(jbody,k_hires)
            elseif(i == 3 ) then
              dep_val=update_1(jbody,k_lores)
            elseif(i == 4 ) then
              dep_val=update_1(jbody,k_final)
            ENDIF

          elseif(ii == 2 ) then
            if(i == 1 ) then
              dep_val=update_2(jbody,l_initial)
            elseif(i == 2 ) then
              dep_val=update_2(jbody,l_hires)
            elseif(i == 3 ) then
              dep_val=update_2(jbody,l_lores)
            elseif(i == 4 ) then
              dep_val=update_2(jbody,l_final)
            ENDIF

          elseif(ii == 3 ) then
            if(i == 1 ) then
              dep_val=update_3(jbody,n_initial)
            elseif(i == 2 ) then
              dep_val=update_3(jbody,n_hires)
            elseif(i == 3 ) then
              dep_val=update_3(jbody,n_lores)
            elseif(i == 4 ) then
              dep_val=update_3(jbody,n_final)
            ENDIF

          ENDIF

          values(i_225255+2+iptsub)=dep_val

        case (    1 )
!                            Height


          if(ii == 1 ) then   ! update number
            if(i == 1 ) then
              dep_val=update_1(jbody,k_initial)
            elseif(i == 2 ) then
              dep_val=update_1(jbody,k_hires)
            elseif(i == 3 ) then
              dep_val=update_1(jbody,k_lores)
            elseif(i == 4 ) then
              dep_val=update_1(jbody,k_final)
            ENDIF

          elseif(ii == 2 ) then
            if(i == 1 ) then
              dep_val=update_2(jbody,l_initial)
            elseif(i == 2 ) then
              dep_val=update_2(jbody,l_hires)
            elseif(i == 3 ) then
              dep_val=update_2(jbody,l_lores)
            elseif(i == 4 ) then
              dep_val=update_2(jbody,l_final)
            ENDIF

          elseif(ii == 3 ) then
            if(i == 1 ) then
              dep_val=update_3(jbody,n_initial)
            elseif(i == 2 ) then
              dep_val=update_3(jbody,n_hires)
            elseif(i == 3 ) then
              dep_val=update_3(jbody,n_lores)
            elseif(i == 4 ) then
              dep_val=update_3(jbody,n_final)
            ENDIF

          ENDIF

          values(i_225255+3+iptsub)=rvind
          if(dep_val /= rvind) then
            values(i_225255+3+iptsub)=dep_val/9.8065_JPRB
          ENDIF

        case (   39 )
!                            Temperature 2 m

          if(ii == 1 ) then   ! update number
            if(i == 1 ) then
              dep_val=update_1(jbody,k_initial)
            elseif(i == 2 ) then
              dep_val=update_1(jbody,k_hires)
            elseif(i == 3 ) then
              dep_val=update_1(jbody,k_lores)
            elseif(i == 4 ) then
              dep_val=update_1(jbody,k_final)
            ENDIF

          elseif(ii == 2 ) then
            if(i == 1 ) then
              dep_val=update_2(jbody,l_initial)
            elseif(i == 2 ) then
              dep_val=update_2(jbody,l_hires)
            elseif(i == 3 ) then
              dep_val=update_2(jbody,l_lores)
            elseif(i == 4 ) then
              dep_val=update_2(jbody,l_final)
            ENDIF

          elseif(ii == 3 ) then
            if(i == 1 ) then
              dep_val=update_3(jbody,n_initial)
            elseif(i == 2 ) then
              dep_val=update_3(jbody,n_hires)
            elseif(i == 3 ) then
              dep_val=update_3(jbody,n_lores)
            elseif(i == 4 ) then
              dep_val=update_3(jbody,n_final)
            ENDIF

          ENDIF


          values(i_225255+4+iptsub)=dep_val


        case (   58 )
!                             Relative humidity 2 m


          if(ii == 1 ) then   ! update number
            if(i == 1 ) then
              dep_val=update_1(jbody,k_initial)
            elseif(i == 2 ) then
              dep_val=update_1(jbody,k_hires)
            elseif(i == 3 ) then
              dep_val=update_1(jbody,k_lores)
            elseif(i == 4 ) then
              dep_val=update_1(jbody,k_final)
            ENDIF

          elseif(ii == 2 ) then
            if(i == 1 ) then
              dep_val=update_2(jbody,l_initial)
            elseif(i == 2 ) then
              dep_val=update_2(jbody,l_hires)
            elseif(i == 3 ) then
              dep_val=update_2(jbody,l_lores)
            elseif(i == 4 ) then
              dep_val=update_2(jbody,l_final)
            ENDIF

          elseif(ii == 3 ) then
            if(i == 1 ) then
              dep_val=update_3(jbody,n_initial)
            elseif(i == 2 ) then
              dep_val=update_3(jbody,n_hires)
            elseif(i == 3 ) then
              dep_val=update_3(jbody,n_lores)
            elseif(i == 4 ) then
              dep_val=update_3(jbody,n_final)
            ENDIF

          ENDIF


          values(i_225255+5+iptsub)=rvind
          if(dep_val /= rvind) then
            values(i_225255+5+iptsub)=dep_val*100
          ENDIF

        case default

          if(body(jbody,j_vertco_type) == 1.0_JPRB) then
!                    values(i_007004+iptsub)=body(jbody,j_press)
          elseif(body(jbody,j_vertco_type) == 2.0_JPRB) then
            values(i_010195+iptsub)=body(jbody,j_press)
          ENDIF

        end select


        jbody = jbody + 1
        if(jbody > nrows_body) then
          exit
        ENDIF

      enddo ! do while (body ...

      i_237000=i_237000+13
      i_225000=i_237000-1
      i_008024=i_237000+3
      i_225255=i_237000+6
      i_033210=i_237000+4
      i_033211=i_237000+5

    ENDDO ! number_of_departures
  ENDDO ! number of updates

  jbody=jbodyold



  values(i_225000+iptsub)=0.0_JPRB
  values(i_237000+iptsub)=0.0_JPRB
  values(i_008024-2+iptsub)=98.0_JPRB    ! Originating centre
  values(i_008024-1+iptsub)=65.0_JPRB    ! originating application 4Dvar
  values(i_008024  +iptsub)=33.0_JPRB ! departure significance
  values(i_033210+iptsub)=9.0_JPRB    ! increment update
  values(i_033211+iptsub)=999.0_JPRB  ! final final departure



  do while (body(jbody,1) == bufr_offset)

    select case ( nint(body(jbody,j_varno)))

    case (  110 )
!                            Pressure
      if(body(jbody,j_obsvalue) /= rvind) then
        status=nint(body(jbody,j_status))
        event1=nint(body(jbody,j_event1))
        call gbyte(status,rejected,29,1)
        call gbyte(event1,not_analysis_varno,15,1)
        if( rejected == 1 .and. not_analysis_varno == 1) then
          ijbody=0
        else
          ijbody=jbody
        ENDIF

        if(ijbody /=0) then
          values(i_225255  +iptsub)=body(jbody,j_an_depar)
        ENDIF
      ENDIF
    case (   41 )
!                            u wind component 10 m
      values(i_225255+1+iptsub)=body(jbody,j_an_depar)


    case (   42 )
!                            v wind component 10 m
      values(i_225255+2+iptsub)=body(jbody,j_an_depar)

    case (    1 )
!                            Height
      values(i_225255+3+iptsub)=rvind
      if(body(jbody,j_an_depar) /= rvind) then
        values(i_225255+3+iptsub)=body(jbody,j_an_depar)/9.8065_JPRB
      ENDIF

    case (   39 )
!                            Temperature 2 m
      values(i_225255+4+iptsub)=body(jbody,j_an_depar)



    case (   58 )
!                             Relative humidity 2 m
      if(station_o == 10500) then
      ENDIF
      values(i_225255+5+iptsub)=rvind
      if(body(jbody,j_an_depar) /=rvind) then
        values(i_225255+5+iptsub)= body(jbody,j_an_depar)*100
      ENDIF

    case default

      if(body(jbody,j_vertco_type) == 1.0_JPRB) then
!                    values(i_007004+iptsub)=body(jbody,j_press)
      elseif(body(jbody,j_vertco_type) == 2.0_JPRB) then
        values(i_010195+iptsub)=rvind
        if(body(jbody,j_press) /= rvind) then
          values(i_010195+iptsub)=body(jbody,j_press)/9.8065_JPRB
        ENDIF
      ENDIF

    end select


    jbody = jbody + 1
    if(jbody > nrows_body) then
      exit
    ENDIF

  enddo ! do while (body ...

  if(isubs == subsets_to_pack .or. jhdr == nrows_hdr) then

!           Set bitmap
!           -----------
    no_elements=6

    call create_bitmap(i_031031,no_elements,isubs,kel, values)


!           Back into BUFR format
!           ---------------------

    ksec3(3)=isubs
    if(isubs > 1) then
      ksec3(4)=192       !  compress
    else
      ksec3(4)=128
    ENDIF

    ksec1(5)=128          !  section 2 included in bufr message

!           Create RDB key
!           --------------

    k=0
    call buxdes(k,ksec1,ktdlen,ktdlst,kdleng,kdata,kel,ktdexl,ktdexp,cname,cunit,ierr)
    if(ierr /= 0) then
      print*,'BUXDES : error. Aborting'
      call bexit(2)
    ENDIF

    select case (ksec1(6))
   
    case  (  0)
      rdbtype=1
    case  (  1)
      rdbtype=1
    case  (  3)
      rdbtype=2
    case  (  5)
      rdbtype=3
    case  (  2)
      rdbtype=5
      if(ksec1(6) >= 91 .and. ksec1(6) <= 97) rdbtype=4
    case  ( 31)
      rdbtype=6
    case  (  4)
      rdbtype=7
    case  ( 12)
      rdbtype=12
    case  (  7)
      rdbtype=8
    case  (  8)
      rdbtype=9
    case  (253)
      rdbtype=253
    case default
      print*,'Unknown subtype ',ksec1(6)
      call bexit(2)
    end select
    key(:)=0
    key(1)=52
    key(2)=rdbtype               ! RDB type
    key(3)=ksec1(7)        ! bufr subtype

    call bucrkey(kel,ktdexp,ksup,ksec1,ksec3,key,values,cvals,ierr)
    if(ierr /= 0) then
      print*,'error in bucrekey.'
      call bexit(2)
    ENDIF


!           Pack new rdb key
!           ----------------


    call bupkey(key,ksec1,ksec2,ierr)
    if(ierr /= 0) call bexit(2)


    ierr=0
    kdleng=3
    kbufl=jbufl
    call bufren( ksec0,ksec1,ksec2,ksec3,ksec4, &
     & ktdlen,ktdlst,kdleng,kdata,kel, &
     & kvals,values,cvals,kbufl,kbufr,ierr) 
    if(ierr > 0) then
      call bexit(2)
    elseif(ierr < 0) then
      print*,'Encoding return_code=',ierr
    ENDIF

!           Write data onto output file
!           ---------------------------

    ilen=kbufl*4
    call pbwrite(output_unit,kbufr,ilen,ierr)


    isubs=0
    first=1

  ENDIF
 



      
enddo ! do jhdr=1,nrows_hdr

IF (LHOOK) CALL DR_HOOK('ODB2BUFR_DEP_001',1,ZHOOK_HANDLE)

end subroutine odb2bufr_dep_001
