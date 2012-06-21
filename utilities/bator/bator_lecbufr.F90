!=============================================================
! liste des modules
!     bator_lbufr_airs
!=============================================================

!=============================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!  airs :  D. Puech
!    manque  L_AIRSBT_AMSUA , L_AIRSBT_AMSUA_ECH, L_AIRSBT_HSB
!=============================================================

SUBROUTINE bator_lbufr_airs

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE bufr_module
USE bator_module

implicit none

INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, jvals, isaut
INTEGER(KIND=JPIM) :: jobs, jw, jw0, nbchannels   
INTEGER(KIND=JPIM) :: ioffset, iflag, imiss, ifl, jf, icq
REAL(KIND=JPRB) :: cover

allocate ( ZENT(INBOBS,12) ) 
allocate ( ZENTSUP(INBOBS,11) )
allocate ( ZWAGON(INBOBS*324,5) )
allocate ( CLSID(INBOBS) ) 
INBOBS=0
jvals=200000
jw=0 ; jobs=0 ; isaut=0
ZENT(:,:)=0 ; ZENTSUP(:,:)=0 ; ZWAGON(:,:)=RABSI

! Read in bufr file 
!-----------------
iret=0
call pbopen(NULOBI,'BUFR','r',iret)
if (iret /= 0) then
  write(NULOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/4+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
  endif
  iret=0
  kel=jvals/ksup(6)
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jvals,values,cvals,iret)
  if (iret /= 0) go to 100

  subset : do j=1,ksup(6)

    nbchannels=values((j-1)*kel+38)
    ioffset = 39+4*nbchannels + 32
    cover=values((j-1)*kel+ioffset) ! cloud cover (total)

! rejet si  10% < nebulosite < 100%
    if (L_AIRSBT_VISNIR ) then
      if ( (cover > 5).and.(cover < 100) ) cycle subset
    endif

    jobs=jobs+1
    ZENT(jobs,NCIOTP)=7
    ZENT(jobs,NCIRFL)=11111
    ZENT(jobs,NCIOCH)=160210
    write(CLSID(jobs),'(i8)') int(values((j-1)*kel+1)) ! ident
    ZENT(jobs,NCIALT)=values((j-1)*kel+5) ! hauteur station
    ZENT(jobs,NCIDAT)=values((j-1)*kel+27)*10000+values((j-1)*kel+28)*100+values((j-1)*kel+29)
    ZENT(jobs,NCIETM)=values((j-1)*kel+30)*10000+values((j-1)*kel+31)*100+values((j-1)*kel+32)
    ZENT(jobs,NCILAT)=values((j-1)*kel+33) ! lat
    ZENT(jobs,NCILON)=values((j-1)*kel+34) ! lon
    ZENT(jobs,NCINLV)=nbchannels
    ZENTSUP(jobs,1)=cover
    ZENTSUP(jobs,2)=values((j-1)*kel+2) ! orbite
    ZENTSUP(jobs,3)=values((j-1)*kel+3) ! scan line
    ZENTSUP(jobs,4)=values((j-1)*kel+4) ! major frame count
    ZENTSUP(jobs,5)=values((j-1)*kel+5) ! hauteur station
    ZENTSUP(jobs,6)=values((j-1)*kel+6) ! solar zenith angle
    ZENTSUP(jobs,7)=values((j-1)*kel+7) ! solar azimuth
    ZENTSUP(jobs,8)=values((j-1)*kel+26)
    ZENTSUP(jobs,9)=values((j-1)*kel+35) ! satellite zenith angle
    ZENTSUP(jobs,10)=values((j-1)*kel+36) ! azimuth (bearing)
    ZENTSUP(jobs,11)=values((j-1)*kel+37) ! fov
    do jc=1,11
      if (ZENTSUP(jobs,jc) == RABSI) ZENTSUP(jobs,jc) = RABSO
    enddo
    jw0=jw
    do jc=1,nbchannels
      jw=jw+1
      ZWAGON(jw,1)=119
      ZWAGON(jw,2)=values((j-1)*kel+35+(jc*4))      ! numero de canal
      ZWAGON(jw,3)=values((j-1)*kel+36+(jc*4))      ! log-10 of temperature radiance central wavenumber
      ZWAGON(jw,4)=values((j-1)*kel+38+(jc*4))      ! temperatures de brillance
      iflag=nint(values((j-1)*kel+37+(jc*4)))       ! flag qualite
      imiss=ibits(iflag,22,1)
      ifl=0
      if (iflag == 0) then
        ifl=2
      elseif (imiss == 1) then
	ifl=1
      else
        do jf=16,22
          icq=ibits(iflag,jf-1,1)
          ifl=ior(ifl,ishft(jf-13,icq-1))
        enddo
        ifl=ior(ifl,ishft(11,19))
      endif
      ZWAGON(jw,5)=ifl
! rejet si  Tb(914) <= 270 K
      if (L_AIRSBT_WCH ) then
        if ( (nint(ZWAGON(jw,2)) == 914).and.(ZWAGON(jw,4) <= 270.) ) then
          jobs=jobs-1
          jw=jw0
          cycle subset
        endif
      endif
    enddo
! 1 donnee sur 8
    isaut=isaut+1
    if (isaut < 7) then
      jobs=jobs-1 ; jw=jw0
      cycle subset
    else
      isaut=0
    endif

  enddo subset

  go to 100

200 continue
INBOBS=jobs
write(NULOUT,*); write(NULOUT,*) 'INBOBS selection :',INBOBS
call pbclose(NULOBI, iret)

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_airs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_airs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_airs  Pb lecture bus012 ',/)
804 format(/,'Warning : lecbufr_airs - Pas de donnees ',/)

END SUBROUTINE bator_lbufr_airs

!========================================================================
subroutine buprtdebug
use bufr_module
implicit none
integer iret
call buprs0(ksec0)
call buprs1(ksec1)
call buukey(ksec1,ksec2,key,ksup,iret)
call buprs2(ksec2,key)
call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kelem,cnames)
return
end
!=========================================================================
