subroutine odb2bufr_summary(output_unit,error)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *odb2bufr_summary*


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
USE odbaccess_module
USE odb2bufr_varindex_module

#ifdef NAG
  use f90_unix_proc, only: exit
#endif

implicit none

INTEGER(KIND=JPIM) , intent(inout)    :: output_unit
INTEGER(KIND=JPIM) , intent(inout)    :: error

!---------------------------------------------------------------------------

INTEGER(KIND=JPIM)                 :: year,iyear
INTEGER(KIND=JPIM)                 :: month
INTEGER(KIND=JPIM)                 :: day
INTEGER(KIND=JPIM)                 :: hour
INTEGER(KIND=JPIM)                 :: minute
INTEGER(KIND=JPIM)                 :: second
INTEGER(KIND=JPIM)                 :: no_elements
REAL(KIND=JPRB)                    :: latitude
REAL(KIND=JPRB)                    :: longitude
REAL(KIND=JPRB)                    :: statalt
INTEGER(KIND=JPIM)                 :: reminder
INTEGER(KIND=JPIM)                 :: datum
INTEGER(KIND=JPIM)                 :: time
INTEGER(KIND=JPIM), parameter      :: template_len=40
INTEGER(KIND=JPIM), dimension(template_len)  :: template
INTEGER(KIND=JPIM), dimension(template_len)  :: templateidx
INTEGER(KIND=JPIM)                 :: iptsub, iptsub2
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: kdleng
INTEGER(KIND=JPIM)                 :: station_o
character(len=8)          :: yident
INTEGER(KIND=JPIM)                 :: first
INTEGER(KIND=JPIM)                 :: ival
INTEGER(KIND=JPIM)                 :: icval,icl,idx
INTEGER(KIND=JPIM)                 :: kpmiss, kprus, kokey

!   Local variable


INTEGER(KIND=JPIM)                 :: i,j , jj, ij, isubtype, iii, ii, jjj, k
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: isubs
INTEGER(KIND=JPIM)                 :: isubs2
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ilen
INTEGER(KIND=JPIM)                 :: ioffset
INTEGER(KIND=JPIM)                 :: jscatt_body
INTEGER(KIND=JPIM)                 :: jscatt_body_inc
REAL(KIND=JPRB), dimension(kvals)  :: value 
INTEGER(KIND=JPIM), dimension(jsec0):: sec0
INTEGER(KIND=JPIM), dimension(jsec1):: sec1
INTEGER(KIND=JPIM), dimension(jsec2):: sec2
INTEGER(KIND=JPIM), dimension(jsec3):: sec3
INTEGER(KIND=JPIM), dimension(jsec4):: sec4
INTEGER(KIND=JPIM), dimension(jsup ):: sup
character(len=80)        :: cval(kvals)
INTEGER(KIND=JPIM)                  :: qcv
INTEGER(KIND=JPIM)                  :: rdbtype
INTEGER(KIND=JPIM)                  :: ktdexl1
INTEGER(KIND=JPIM),dimension(kelem) :: ktdexp1

INTEGER(KIND=JPIM)                  :: subsets_to_pack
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

!-----------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('ODB2BUFR_SUMMARY',0,ZHOOK_HANDLE)
jbody       =  1
jbufr       =  0
bufr_offset = -1


!     Create content of section 2



!     Create content of section 3



if(subtype >=91 .and. subtype <=106 ) then
  kel=40000
  subsets_to_pack=1
elseif(subtype == 206) then
  kel=720
  subsets_to_pack=1
elseif(subtype == 137) then
  kel=720
  subsets_to_pack=125
elseif(subtype == 139) then
  kel=200
  subsets_to_pack=30
elseif(subtype == 57) then
  kel=1400
  subsets_to_pack=60
elseif(subtype == 250) then
  kel=20000
  subsets_to_pack=1
elseif(subtype == 240) then
  kel=16384
  subsets_to_pack=250
else
  kel=720
  subsets_to_pack=250
ENDIF

first=1
values=rvind
value =rvind
isubs=0
isubs2=0
icval=0

!     check if number of rows in scatt and scatt_body table are the same

if( subtype == 122 .or. subtype == 139 ) then
  if( 2*nrows_scatt /= nrows_scatt_body ) then
    print*,'Number of rows in scatt table and scatt_body table do not match.'
    print*,'nrows_scatt=',nrows_scatt, ' nrows_scatt_body=',nrows_scatt_body
    call exit(2)
  ENDIF
ENDIF


do jhdr=1,nrows_hdr


  isubs=isubs+1


  if (hdr(jhdr,1) /= bufr_offset) then ! Need next BUFR-message ?


    jbufr = jbufr + 1
    tmpbufr(1:bufrlen(jbufr)) = bufr(bufroff(jbufr)+1:bufroff(jbufr)+bufrlen(jbufr),1)
    bufr_offset = hdr(jhdr,1)

    if (jbufr > 0) then
      ilen=bufrlen(jbufr)*4
!            call pbwrite(iunit,tmpbufr,ilen,ierr)
!            print*,' record written----------------'
    ENDIF


    isubs2=0
!----------------------
!         Create bufr message containing analysis variables and departures



    ierr=0
!         ksec1(7)=0
    call bus012(bufrlen(jbufr),tmpbufr,ksup,ksec0,ksec1,ksec2,ierr)
    if(ierr /= 0) then
      print*,'bus012 : ierr=',ierr
      call bexit(2)
    ENDIF

    if(subtype == 206 ) then
       kel=kelem
       if(ksup(6) > 1) then
          kel=kvals/ksup(6)
          if(kel > kelem) kel=kelem
       ENDIF
    END IF

    ierr=0
!         kpmiss=0   ! paks value as missing value
!         kprus=1    ! calculate pointers
!         kokey=0
!         call buprq(kpmiss,kprus,kokey)

    call bufrex(bufrlen(jbufr),tmpbufr,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
     & ksec4,kel,cnames,cunits,kvals,values,cvals,ierr) 


    if(ierr /= 0)  then
      print*,'bufrex : error=',ierr
      call bexit(2)
    ENDIF

    if(subtype == 96) then
      if(values(21) == 0) then
        isubs=isubs-1
        cycle
      ENDIF
    ENDIF



    if( first == 1 ) then

      call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
      if(ierr /= 0) call bexit(2)

      sec0=ksec0
      sec1=ksec1
      sec2=ksec2
      sec3=ksec3 
      sec4=ksec4

      jj=0
      if(subtype == 54 .or. subtype == 55 .or. subtype == 57 .or.  &
         & subtype == 89 .or. subtype == 189) then 
!               Add predictors ( 16)
        jj=jj+1
        ktdlst(ktdlen+jj)= 008012
        jj=jj+1
        ktdlst(ktdlen+jj)= 010001
        jj=jj+1
        ktdlst(ktdlen+jj)= 012061
        jj=jj+1
        ktdlst(ktdlen+jj)= 013013
        jj=jj+1
        ktdlst(ktdlen+jj)= 013001
        jj=jj+1
        ktdlst(ktdlen+jj)= 012001
        jj=jj+1
        ktdlst(ktdlen+jj)= 025199
        jj=jj+1
        ktdlst(ktdlen+jj)= 011002
        jj=jj+1
        ktdlst(ktdlen+jj)= 010003
        jj=jj+1
        ktdlst(ktdlen+jj)= 010003
        jj=jj+1
        ktdlst(ktdlen+jj)= 012061
        jj=jj+1
        ktdlst(ktdlen+jj)= 013016
        jj=jj+1
        ktdlst(ktdlen+jj)= 012061
        jj=jj+1
        ktdlst(ktdlen+jj)= 012061
        jj=jj+1
        ktdlst(ktdlen+jj)= 010003
        jj=jj+1
        ktdlst(ktdlen+jj)= 010003
      ENDIF
      if(subtype == 122 .or.subtype == 139 ) then
        jj=jj+1
        ktdlst(ktdlen+jj)=001031
        jj=jj+1
        ktdlst(ktdlen+jj)=001032
        jj=jj+1
        ktdlst(ktdlen+jj)=021226
        jj=jj+1
        ktdlst(ktdlen+jj)=021226
        jj=jj+1
        ktdlst(ktdlen+jj)=021225
        jj=jj+1
        ktdlst(ktdlen+jj)=033215
      ENDIF
      jj=jj+1
      ktdlst(ktdlen+jj)=001031
      jj=jj+1
      ktdlst(ktdlen+jj)=001032
      jj=jj+1
      ktdlst(ktdlen+jj)=033220
      jj=jj+1
      ktdlst(ktdlen+jj)=033232
      jj=jj+1
      if(subtype >=91 .and. subtype <= 92) then
        ktdlst(ktdlen+jj)=033226
      elseif(subtype >=95 .and. subtype <= 96) then
        ktdlst(ktdlen+jj)=033226
      elseif(subtype >=101 .and. subtype <= 106) then
        ktdlst(ktdlen+jj)=033225
      elseif(subtype == 65 .or. subtype == 75 ) then
        ktdlst(ktdlen+jj)=033227
      elseif(subtype == 122 .or. subtype == 139) then
        ktdlst(ktdlen+jj)=033229
      elseif(subtype == 137 ) then
        ktdlst(ktdlen+jj)=033229
      elseif(subtype >=21 .and. subtype <=23 ) then
        ktdlst(ktdlen+jj)=033224
      elseif(subtype >= 142 .and. subtype <=145 ) then
        ktdlst(ktdlen+jj)=033222
      elseif(subtype >=82 .and. subtype <=83) then
        ktdlst(ktdlen+jj)=033223
      elseif(subtype == 87) then
        ktdlst(ktdlen+jj)=033223
      elseif(subtype == 164 ) then
        ktdlst(ktdlen+jj)=033228
      elseif(subtype == 206 ) then
        ktdlst(ktdlen+jj)=033227
      elseif(subtype >= 54 .and. subtype <= 57) then
        ktdlst(ktdlen+jj)=033227
      elseif(subtype == 89 ) then
        ktdlst(ktdlen+jj)=033227
      elseif(subtype == 189 ) then
        ktdlst(ktdlen+jj)=033227
      else
        ktdlst(ktdlen+jj)=033221
      ENDIF
      jj=jj+1
      ktdlst(ktdlen+jj)=033233

      ktdlen=ktdlen+jj

      kdleng=1
      jj=0
      do ii=1,ktdexl
        if(ktdexp(ii) == 031001 .or. ktdexp(ii) == 031002) then
          jj=jj+1
          kdata(jj)=values(ii)
          kdleng=jj
        ENDIF
      ENDDO

      first=0

    ENDIF
  ENDIF

  isubs2=isubs2+1          ! Current subset 
  iptsub=(isubs-1)*kel     ! Offset in value  array
  iptsub2=(isubs2-1)*kel   ! Offset in values array

  jj=iptsub
  jjj=0
  do j=iptsub2+1,iptsub2+ktdexl
    jjj=jjj+1
    value(iptsub+jjj)=values(j)
    if(cunits(jjj)(1:3) == 'CCI') then
      icval=icval+1
      idx=nint(values(j))/1000
      icl=nint(values(j))-idx*1000
      value(iptsub+jjj)=icval*1000+icl
      cval(icval)=cvals(idx)
    ENDIF
  ENDDO

!     value(iptsub+1:iptsub+ktdexl)=values(iptsub2+1:iptsub2+ktdexl)

  jjj=0
  if(subtype == 54 .or. subtype == 55 .or. subtype == 57 .or.  &
     & subtype == 89 .or. subtype == 189 ) then 
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_1)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_2)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_3)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_4)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_5)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_6)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_7)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_8)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_9)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_10)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_11)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_12)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_13)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_14)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_15)
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=atovs_pred(jhdr,i_predictor_16)
  ENDIF
  if(subtype == 122 .or. subtype == 139 ) then
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=98.0_JPRB
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=100.0_JPRB
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=scatt_body(2*jhdr-1,m_invresid)  ! first  backscatter distance
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=scatt_body(2*jhdr,m_invresid)    ! second backscatter distance
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=scatt(jhdr,l_prodflag)           ! prescat product confidence
    jjj=jjj+1
    value(ktdexl+jjj+iptsub)=scatt_body(2*jhdr,m_dirskill)    ! directional skill
  ENDIF

  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=98.0_JPRB
  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=64.0_JPRB  
  qcv=nint(hdr(jhdr,i_event1))
  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=ishft(qcv,1)  ! to make rightmost bit as in bufr
  qcv=nint(hdr(jhdr,i_blacklist))
  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=ishft(qcv,1)  ! to make rightmost bit as in bufr
  qcv=hdr(jhdr,i_event2)
  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=ishft(qcv,1)  ! to make rightmost bit as in bufr
  qcv=hdr(jhdr,i_status)
  jjj=jjj+1
  value(ktdexl+jjj+iptsub)=ishft(qcv,1)  ! to make rightmost bit as in bufr


  if(isubs == subsets_to_pack .or. jhdr == nrows_hdr) then


!        Back into BUFR format
!        ---------------------

    sec3(3)=isubs
    if(isubs > 1) then
      sec3(4)=192       !  compress
    else
      sec3(4)=128
    ENDIF

    sec1(5)=128          !  section 2 included in bufr message 


!        Create RDB key
!        --------------

!        k=0
!        call buxdes(k,sec1,ktdlen,ktdlst,kdleng,kdata,kel,ktdexl1,ktdexp1,cname,cunit,ierr) 
!        if(ierr /= 0) then
!           print*,'BUXDES : error. Aborting'
!           call bexit(2)
!        end if
 
    select case (sec1(6))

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
      if(sec1(7) >= 91 .and. sec1(7) <= 97) rdbtype=4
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
      print*,'Unknown bufr type ',sec1(6)
      call bexit(2)
    end select
       
    key(:)=0
    key(1)=52
    key(2)=rdbtype        ! RDB type
    key(3)=sec1(7)        ! bufr subtype


    call bucrkey(kel,ktdexp,sup,sec1,sec3,key,value,cval,ierr)
    if(ierr /= 0) then
      print*,'error in bucrekey.'
      call bexit(2)
    ENDIF
 
 
!        Pack new rdb key
!        ----------------
 
 
    call bupkey(key,sec1,sec2,ierr)
    if(ierr /= 0) call bexit(2)

    ierr=0
    kbufl=jbufl
    call bufren( sec0,sec1,sec2,sec3,sec4, &
     & ktdlen,ktdlst,kdleng,kdata,kel, &
     & kvals,value,cval,kbufl,kbufr,ierr) 
    if(ierr > 0) then
      print*,'bufren error ', ierr
      call bexit(2)
    elseif(ierr < 0) then
      print*,'Encoding return_code=',ierr
!           call bexit(2)
    ENDIF

!        Write data onto output file
!        ---------------------------

    ilen=kbufl*4
    call pbwrite(output_unit,kbufr,ilen,ierr)
     
    isubs=0
    icval=0 
    first=1
  ENDIF

enddo ! do jhdr=1,nrows_hdr

IF (LHOOK) CALL DR_HOOK('ODB2BUFR_SUMMARY',1,ZHOOK_HANDLE)

end subroutine odb2bufr_summary
