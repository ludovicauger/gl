MODULE BATOR_DECODBUFR_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE BATOR_MODULE
USE BATOR_UTIL_MOD

!========================================================================
! liste des modules
!     bator_lbufr_aqua nouvelle routine de decodage amsua-aqua
!     bator_lbufr_airs_amsua ancienne routine de decadage amsua-aqua
!     bator_lbufr_hirs
!     bator_lbufr_amsub
!     bator_lbufr_amsua
!     bator_lbufr_airs
!     bator_lbufr_geowind
!     bator_lbufr_sev
!     bator_lbufr_qscat
!     bator_lbufr_gpsro
!     bator_lbufr_ssmi
!     bator_lbufr_ersuwi
!     bator_lbufr_ascat
!     bator_lbufr_radar decodage des RADAR 
!     bator_lbufr_iasi
!========================================================================

CONTAINS

!=============================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!  amsua aqua:  F. Guillaume 05/2006
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!=============================================================
 
SUBROUTINE bator_lbufr_aqua(nomfic,kobs,kw)

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,isaut,nulbufr
INTEGER(KIND=JPIB)                :: kw0
INTEGER(KIND=JPIM)                :: nbchannels, iterr(6)
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AQUA',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 15
iobs0 = kobs
isaut = 1

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif

  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
            & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  
  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310009) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+12) /= RABSI ) then
      select case (ksec1(3))
      case (254)
        i_fov = nint(values((j-1)*kel+12)) + 1     ! si centre est EUMETSAT
      case default
        i_fov = nint(values((j-1)*kel+12))
      end select
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif  

! ----->> recuperation et test du ScanLine Number
    if (values((j-1)*kel+11) /= RABSI ) then
      i_scl = nint(values((j-1)*kel+11))
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test des Latitude et Longitude
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3) + 1
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+16:(j-1)*kel+21)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4) + 1
        cycle subset
      endif
    else
      iterr(4)=iterr(4) + 1
      cycle subset
    endif

! ----->> selection des observations (ancienne et nouvelle methode)
    select case (SIGN(1,AQUA_FOV_SAUT)+SIGN(1,AQUA_SCL_SAUT))
    case (-2)
    if (mod(i_scl,isaut+1) + mod(i_fov,isaut+1) == 1) then  ! on ne prend que :
      iterr(2) = iterr(2) + 1                               ! FOV + SCL pairs et
      cycle subset                                          ! FOV + SCL impairs
    endif
    case (2)
    if ((i_fov < AQUA_FOV_BEGI .or. i_fov > AQUA_FOV_END) .or. &
       &(mod(1+i_fov-AQUA_FOV_BEGI+AQUA_FOV_SAUT,AQUA_FOV_SAUT+1) /= 0) .or. &
       &(i_scl < AQUA_SCL_BEGI) .or. &
       &(mod(1+i_scl-AQUA_SCL_BEGI+AQUA_SCL_SAUT,AQUA_SCL_SAUT+1)/=0)) then
        iterr(2) = iterr(2) + 1
        cycle subset
    endif
    end select

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=ksec1(3)*1000+210
    CLSID(kobs) = '     222'    ! ident sat force a 222
    ZENT(kobs,NCIALT)=values((j-1)*kel+24) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+16)*10000+values((j-1)*kel+17)*100+values((j-1)*kel+18)
    ZENT(kobs,NCIETM)=values((j-1)*kel+19)*10000+values((j-1)*kel+20)*100+values((j-1)*kel+21)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)             ! type de codage bufr

    ZENTSUP(kobs,1)= 3                      ! type de capteur
    ZENTSUP(kobs,2)= i_scl                  ! scan line
    ZENTSUP(kobs,3)= i_fov                  ! fov
    ZENTSUP(kobs,5)=values((j-1)*kel+24)    ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+25)    ! sat. zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+26)    ! azimuth
    ZENTSUP(kobs,9)=values((j-1)*kel+27)    ! solar zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+28)   ! solar azimuth

    kw0 = 0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+37+(jc*6)) .NE. RABSI) then
        kw0=kw0 + 1
        ZWAGON((kw0+kw),1)=119
        ZWAGON((kw0+kw),2)=values((j-1)*kel+32+(jc*6))-27   ! numero de canal
        ZWAGON((kw0+kw),3)=values((j-1)*kel+33+(jc*6))      ! log-10 of temperature radiance central wavenumber
        ZWAGON((kw0+kw),4)=values((j-1)*kel+37+(jc*6))      ! temperatures de brillance
        ZWAGON((kw0+kw),5)=32783
      endif
    enddo wagons

! il faut au moins un niveau correct pour valider l'observation
    if (kw0 == 0) then
      kobs = kobs - 1
      iterr(5)=iterr(5)+1
    else
      kw = kw + kw0
      ZENT(kobs,NCINLV)=kw0
    endif

  enddo subset

  go to 100

200 continue

call pbclose(nulbufr, iret)
write(BATOUT,*)
write(BATOUT,'(a40,i8)') '*** AMSUA-AQUA Nb d''obs selectionnees : ',kobs-iobs0
if(iterr(2)>0) write(BATOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)
if(iterr(6)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de FOV/SCL : ', iterr(6)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AQUA',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_amsua  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_amsua  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_amsua  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_aqua

!=============================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!  airs_amsua :  F. Guillaume 05/2005
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!=============================================================
 
SUBROUTINE bator_lbufr_airs_amsua(nomfic,kobs,kw)
 
implicit none
 
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN)     :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, isaut, iobs0
INTEGER(KIND=JPIM)                :: inbsaut, nbchannels, iterr(6)
INTEGER(KIND=JPIB)                :: kw0
INTEGER(KIND=JPIM)                :: inbkw,nulbufr
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS_AMSUA',0,ZHOOK_HANDLE)
 
inbsaut = 1
isaut = 0
iterr(:) = 0
nbchannels = 15
iobs0 = kobs
 
! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif
 
iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif
 
  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310050) go to 100  ! controle du type de codage
  endif
 
  subset : do j=1,ksup(6)
 
! controle lat/lon
    vlat=values((j-1)*kel+1375)
    vlon=values((j-1)*kel+1376)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
      cycle subset
    endif
! controle date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+1369:(j-1)*kel+1374)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+1369:(j-1)*kel+1374)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 ; isaut=isaut+1
        cycle subset
      endif
    else
      iterr(1)=iterr(1) + 1
      cycle subset
    endif
 
    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=160210
    CLSID(kobs) = '     222'    ! ident sat force a 222
    ZENT(kobs,NCIALT)=values((j-1)*kel+5) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+1369)*10000+values((j-1)*kel+1370)*100+values((j-1)*kel+1371)
    ZENT(kobs,NCIETM)=values((j-1)*kel+1372)*10000+values((j-1)*kel+1373)*100+values((j-1)*kel+1374)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCINLV)=nbchannels
    ZENT(kobs,NCIRLN)=ktdlst(1)             ! type de codage bufr
    ZENTSUP(kobs,1)= 3                      ! type de capteur
    ZENTSUP(kobs,2)=values((j-1)*kel+3)     ! scan line
    ZENTSUP(kobs,3)=values((j-1)*kel+1379)  ! fov
    ZENTSUP(kobs,5)=values((j-1)*kel+5)     ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+1377)  ! sat. zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+1378)  ! azimuth
    ZENTSUP(kobs,9)=values((j-1)*kel+6)     ! solar zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+7)    ! solar azimuth
    kw0=kw
    inbkw=0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+1379+(jc*4)) .NE. RABSI) then
        inbkw=inbkw+1
        ZWAGON(kw0+inbkw,1)=119
        ZWAGON(kw0+inbkw,2)=values((j-1)*kel+1376+(jc*4))-27  ! numero de canal
        ZWAGON(kw0+inbkw,3)=values((j-1)*kel+1377+(jc*4))     ! log-10 of temperature radiance central wavenumber
        ZWAGON(kw0+inbkw,4)=values((j-1)*kel+1379+(jc*4))     ! temperatures de brillance
        ZWAGON(kw0+inbkw,5)=32783
      endif
    enddo wagons
! 1 donnee sur inbsaut
      if (isaut < inbsaut-1) then
        isaut=isaut+1
        kobs=kobs-1 ; kw=kw0
        cycle subset
      else
        if (inbkw == 0 ) then
          kobs=kobs-1 ; kw=kw0
        else
          kw = kw+inbkw
          ZENT(kobs,NCINLV)=inbkw
        endif
        isaut=0
      endif
 
  enddo subset
 
  go to 100
 
200 continue
write(BATOUT,*); write(NULOUT,*) '*** AMSUA-AQUA Nb d''obs selectionnees :',kobs-iobs0
if(iterr(1)>0) write(BATOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(nulbufr, iret)
IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS_AMSUA',1,ZHOOK_HANDLE)

RETURN
 
! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_airs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_airs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_airs  Pb lecture bus012 ',/)
 
END SUBROUTINE bator_lbufr_airs_amsua

!========================================================================
!  tovsamsub :  F. Guillaume 04/2006
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_hirs(nomfic,kobs,kw)

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,nulbufr
INTEGER(KIND=JPIM)                :: nbchannels, iterr(6)
INTEGER(KIND=JPIB)                :: kw0
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_HIRS',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 19
iobs0 = kobs

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif

  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
            & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)

  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310008) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+12) /= RABSI) then
      if (ksec1(3) /= 254 .or. nint(values((j-1)*kel+7)) == 4 ) then
        i_fov = nint(values((j-1)*kel+12))
      else
        i_fov = nint(values((j-1)*kel+12)) + 1
      endif
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test du ScanLine Number
    if (values((j-1)*kel+11) /= RABSI ) then
      i_scl = nint(values((j-1)*kel+11))
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test des Latitude et Longitude
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3) + 1
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+16:(j-1)*kel+21)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4) + 1
        cycle subset
      endif
    else
      iterr(4)=iterr(4) + 1
      cycle subset
    endif

! ----->> selection des observations
  if ((i_fov < HIRS_FOV_BEGI .or. i_fov > HIRS_FOV_END) .or. &
     &(mod(1+i_fov-HIRS_FOV_BEGI+HIRS_FOV_SAUT,HIRS_FOV_SAUT+1) /= 0) .or. &
     &(i_scl < HIRS_SCL_BEGI) .or. &
     &(mod(1+i_scl-HIRS_SCL_BEGI+HIRS_SCL_SAUT,HIRS_SCL_SAUT+1)/=0)) then
      iterr(2) = iterr(2) + 1
      cycle subset
  endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=ksec1(3)*1000+210
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+7)) ! identite satellite
    ZENT(kobs,NCIALT)=values((j-1)*kel+24) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+16)*10000+values((j-1)*kel+17)*100+values((j-1)*kel+18)
    ZENT(kobs,NCIETM)=values((j-1)*kel+19)*10000+values((j-1)*kel+20)*100+values((j-1)*kel+21)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)             ! type de codage bufr

    ZENTSUP(kobs,1)=values((j-1)*kel+8)     ! type de capteur
    ZENTSUP(kobs,2)=i_scl                   ! scan line
    ZENTSUP(kobs,3)=i_fov                   ! fov
    ZENTSUP(kobs,5)=values((j-1)*kel+24)    ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+25)    ! sat. zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+26)    ! azimuth
    ZENTSUP(kobs,9)=values((j-1)*kel+27)    ! solar zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+28)   ! solar azimuth

    kw0 = 0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+37+(jc*6)) .NE. RABSI) then
        kw0=kw0 + 1
        ZWAGON((kw0+kw),1)=119
        ZWAGON((kw0+kw),2)=values((j-1)*kel+32+(jc*6))       ! numero de canal
        ZWAGON((kw0+kw),4)=values((j-1)*kel+37+(jc*6))       ! temperatures de brillance
        ZWAGON((kw0+kw),5)=32783
      endif
    enddo wagons

! il faut au moins un niveau correct pour valider l'observation
    if (kw0 == 0) then
      kobs = kobs - 1
      iterr(5)=iterr(5)+1
    else
      kw = kw + kw0
      ZENT(kobs,NCINLV)=kw0
    endif

  enddo subset

  go to 100

200 continue

call pbclose(nulbufr, iret)
write(BATOUT,*)
write(BATOUT,'(a39,i8)') '*** TOVSHIRS Nb d''obs selectionnees :  ',kobs-iobs0
write(BATOUT,*)"Selection en Fov : 1/",HIRS_FOV_SAUT+1," et en Scl : 1/",HIRS_SCL_SAUT+1
write(BATOUT,*)"Intervalle en Fov [",HIRS_FOV_BEGI,HIRS_FOV_END,"], en Scl : [",HIRS_SCL_BEGI,HIRS_SCL_END,"]"
if(iterr(2)>0) write(BATOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)
if(iterr(6)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de FOV/SCL : ',iterr(6)


IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_HIRS',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_hirs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_hirs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_hirs  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_hirs

!========================================================================
!  tovsamsub :  F. Guillaume 04/2006
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_amsub(nomfic,kobs,kw)

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scn,nulbufr
INTEGER(KIND=JPIM)                :: nbchannels, iterr(6)
INTEGER(KIND=JPIB)                :: kw0
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUB',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 5
iobs0 = kobs

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif

  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
            & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)

  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310010) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+12) /= RABSI) then
      if (ksec1(3) /= 254 .or. nint(values((j-1)*kel+7)) == 4 ) then
        i_fov = nint(values((j-1)*kel+12))
      else
        i_fov = nint(values((j-1)*kel+12)) + 1
      endif
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test du ScanLine Number
    if (values((j-1)*kel+11) /= RABSI ) then
      i_scn = nint(values((j-1)*kel+11))
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test des Latitude et Longitude
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3) + 1
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+16:(j-1)*kel+21)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4) + 1
        cycle subset
      endif
    else
      iterr(4)=iterr(4) + 1
      cycle subset
    endif

! ----->> selection des observations 
  if(LMFBUFR) then
    if ((i_fov < AMSUB_FOV_BEGI .or. i_fov > AMSUB_FOV_END) .or. &
      &(mod(1+i_fov-AMSUB_FOV_BEGI+AMSUB_FOV_SAUT,AMSUB_FOV_SAUT+1) /= 0) .or. &
      &(i_scn < AMSUB_SCL_BEGI) .or. &
      &(mod(1+i_scn-AMSUB_SCL_BEGI+AMSUB_SCL_SAUT,AMSUB_SCL_SAUT+1)/=0)) then
       iterr(2) = iterr(2) + 1
       cycle subset
     endif
  endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=ksec1(3)*1000+210
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+7)) ! identite satellite
    ZENT(kobs,NCIALT)=values((j-1)*kel+24) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+16)*10000+values((j-1)*kel+17)*100+values((j-1)*kel+18)
    ZENT(kobs,NCIETM)=values((j-1)*kel+19)*10000+values((j-1)*kel+20)*100+values((j-1)*kel+21)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)             ! type de codage bufr

    ZENTSUP(kobs,1)=values((j-1)*kel+8)     ! type de capteur
    if (int(values((j-1)*kel+7)) == 4) ZENTSUP(kobs,1)=15
    ZENTSUP(kobs,2)=i_scn                   ! scan line
    ZENTSUP(kobs,3)=i_fov                   ! fov
    ZENTSUP(kobs,5)=values((j-1)*kel+24)    ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+25)    ! sat. zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+26)    ! azimuth
    ZENTSUP(kobs,9)=values((j-1)*kel+27)    ! solar zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+28)   ! solar azimuth

    kw0 = 0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+37+(jc*6)) .NE. RABSI) then
        kw0=kw0 + 1
        ZWAGON((kw0+kw),1)=119
        ZWAGON((kw0+kw),2)=values((j-1)*kel+32+(jc*6))-42    ! numero de canal
        ZWAGON((kw0+kw),4)=values((j-1)*kel+37+(jc*6))       ! temperatures de brillance
        ZWAGON((kw0+kw),5)=32783
      endif
    enddo wagons

! il faut au moins un niveau correct pour valider l'observation
    if (kw0 == 0) then
      kobs = kobs - 1
      iterr(5)=iterr(5)+1
    else
      kw = kw + kw0
      ZENT(kobs,NCINLV)=kw0
    endif

  enddo subset

  go to 100

200 continue

call pbclose(nulbufr, iret)
write(BATOUT,*)
write(BATOUT,'(a39,i8)') '*** TOVSAMSUB Nb d''obs selectionnees : ',kobs-iobs0
write(BATOUT,*)"Selection en Fov : 1/",AMSUB_FOV_SAUT+1," et en Scanline : 1/",AMSUB_SCL_SAUT+1
if(iterr(2)>0) write(BATOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)
if(iterr(6)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de FOV/SCL : ',iterr(6)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUB',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_amsub  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_amsub  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_amsub  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_amsub

!========================================================================
!  tovsamsua :  F. Guillaume 04/2006
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!========================================================================
 
SUBROUTINE bator_lbufr_amsua(nomfic,kobs,kw)

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scn,nulbufr
INTEGER(KIND=JPIM)                :: nbchannels, iterr(6)
INTEGER(KIND=JPIB)                :: kw0
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUA',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 15
iobs0 = kobs

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif

  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
            & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)

  if(LMFBUFR) then
      if (ktdlst(1) .ne. 310009) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+12) /= RABSI) then
      if (ksec1(3) /= 254 .or. nint(values((j-1)*kel+7)) == 4 ) then
        i_fov = nint(values((j-1)*kel+12))
      else
        i_fov = nint(values((j-1)*kel+12)) + 1
      endif
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test du ScanLine Number
    if (values((j-1)*kel+11) /= RABSI ) then
      i_scn = nint(values((j-1)*kel+11))
    else
      iterr(6) = iterr(6) + 1
      cycle subset
    endif

! ----->> recuperation et test des Latitude et Longitude
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3) + 1
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+16:(j-1)*kel+21)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4) + 1
        cycle subset
      endif
    else
      iterr(4)=iterr(4) + 1
      cycle subset
    endif

! ----->> selection des observations
  if(LMFBUFR) then
    if ((i_fov < AMSUA_FOV_BEGI .or. i_fov > AMSUA_FOV_END) .or. &
      &(mod(1+i_fov-AMSUA_FOV_BEGI+AMSUA_FOV_SAUT,AMSUA_FOV_SAUT+1) /= 0) .or. &
      &(i_scn < AMSUA_SCL_BEGI) .or. &
      &(mod(1+i_scn-AMSUA_SCL_BEGI+AMSUA_SCL_SAUT,AMSUA_SCL_SAUT+1)/=0)) then
       iterr(2) = iterr(2) + 1
       cycle subset
     endif
  endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=ksec1(3)*1000+210
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+7)) ! identite satellite
    ZENT(kobs,NCIALT)=values((j-1)*kel+24) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+16)*10000+values((j-1)*kel+17)*100+values((j-1)*kel+18)
    ZENT(kobs,NCIETM)=values((j-1)*kel+19)*10000+values((j-1)*kel+20)*100+values((j-1)*kel+21)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)             ! type de codage bufr

    ZENTSUP(kobs,1)= 3                      ! type de capteur
    ZENTSUP(kobs,2)= i_scn                  ! scan line
    ZENTSUP(kobs,3)= i_fov                  ! fov
    ZENTSUP(kobs,5)=values((j-1)*kel+24)    ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+25)    ! sat. zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+26)    ! azimuth
    ZENTSUP(kobs,9)=values((j-1)*kel+27)    ! solar zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+28)   ! solar azimuth

    kw0 = 0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+37+(jc*6)) .NE. RABSI) then
        kw0=kw0 + 1
        ZWAGON((kw0+kw),1)=119
        ZWAGON((kw0+kw),2)=values((j-1)*kel+32+(jc*6))-27    ! numero de canal
        ZWAGON((kw0+kw),4)=values((j-1)*kel+37+(jc*6))       ! temperatures de brillance
        ZWAGON((kw0+kw),5)=32783
      endif
    enddo wagons

! il faut au moins un niveau correct pour valider l'observation
    if (kw0 == 0) then
      kobs = kobs - 1
      iterr(5)=iterr(5)+1
    else
      kw = kw + kw0
      ZENT(kobs,NCINLV)=kw0
    endif

  enddo subset

  go to 100

200 continue

call pbclose(nulbufr, iret)
write(BATOUT,*)
write(BATOUT,'(a39,i8)') '*** TOVSAMSUA Nb d''obs selectionnees : ',kobs-iobs0
write(BATOUT,*)"Selection en Fov : 1/",AMSUA_FOV_SAUT+1," et en Scanline : 1/",AMSUA_SCL_SAUT+1
if(iterr(2)>0) write(BATOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)
if(iterr(6)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de FOV/SCL : ',iterr(6)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUA',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_amsua  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_amsua  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_amsua  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_amsua

!========================================================================
!  airs :  D. Puech
!  arguments : kobs, kw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_airs(nomfic,kobs,kw)

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc,  iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(6),nulbufr
INTEGER(KIND=JPIB) :: iw0
INTEGER(KIND=JPIM) :: iflag, imiss, ifl, jf, icq, ifov, iscn
REAL(KIND=JPRB) :: cover, vlat, vlon
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS',0,ZHOOK_HANDLE)

iterr(:)=0 
iobs0=kobs

! Read in bufr file 
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310050) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! controle nbchannels
    nbchannels=values((j-1)*kel+38)
    if (nbchannels /= 324) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

! controle lat/lon
    vlat=values((j-1)*kel+33)
    vlon=values((j-1)*kel+34)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+27:(j-1)*kel+32)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+27:(j-1)*kel+32)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! rejet si  5% < nebulosite < 100%
    cover=values((j-1)*kel+1367) ! cloud cover (total)
!   if ( (cover > 5).and.(cover < 100) ) then
!     iterr(3)=iterr(3)+1 
!     cycle subset
!   endif

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+37) /= RABSI ) then
      ifov = nint(values((j-1)*kel+37))
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! ----->> recuperation et test du ScanLine Number
    if (values((j-1)*kel+3) /= RABSI ) then
      iscn = nint(values((j-1)*kel+3))
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! Selection des observations en FOV et SCANLINE
  if ((ifov < AIRS_FOV_BEGI .or. ifov > AIRS_FOV_END) .or. &
     &(mod(2+((ifov-1)/3)-(AIRS_FOV_BEGI/3)+AIRS_FOV_SAUT,AIRS_FOV_SAUT+1) /= 0) .or. &
     &(iscn < AIRS_SCL_BEGI) .or. &
     &(mod(2+((iscn-1)/3)-(AIRS_SCL_BEGI/3)+AIRS_SCL_SAUT,AIRS_SCL_SAUT+1)/=0)) then
      iterr(4) = iterr(4) + 1
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=160210
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
    ZENT(kobs,NCIALT)=values((j-1)*kel+5) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+27)*10000+values((j-1)*kel+28)*100+values((j-1)*kel+29)
    ZENT(kobs,NCIETM)=values((j-1)*kel+30)*10000+values((j-1)*kel+31)*100+values((j-1)*kel+32)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCINLV)=nbchannels
    ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr
    ZENTSUP(kobs,1)=cover
    ZENTSUP(kobs,2)=values((j-1)*kel+2)  ! orbite
    ZENTSUP(kobs,3)=values((j-1)*kel+3)  ! scan line
    ZENTSUP(kobs,4)=values((j-1)*kel+4)  ! major frame count
    ZENTSUP(kobs,5)=values((j-1)*kel+5)  ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+6)  ! solar zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+7)  ! solar azimuth
    ZENTSUP(kobs,8)=values((j-1)*kel+26)
    ZENTSUP(kobs,9)=values((j-1)*kel+35)   ! satellite zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+36)  ! azimuth (bearing)
    ZENTSUP(kobs,11)=values((j-1)*kel+37)  ! fov
    iw0=kw
    wagons : do jc=1,nbchannels
      kw=kw+1
      ZWAGON(kw,1)=119
      ZWAGON(kw,2)=values((j-1)*kel+35+(jc*4))      ! numero de canal
      ZWAGON(kw,3)=values((j-1)*kel+36+(jc*4))      ! log-10 of temperature radiance central wavenumber
      ZWAGON(kw,4)=values((j-1)*kel+38+(jc*4))      ! temperatures de brillance
      if ((ZWAGON(kw,4) < 150.).or.(ZWAGON(kw,4) > 350.)) then
        iterr(5)=iterr(5)+1 
        kobs=kobs-1 ; kw=iw0
        cycle subset
      endif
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
      ZWAGON(kw,5)=ifl
! rejet si  Tb(914) <= 270 K
!     if ( (nint(ZWAGON(kw,2)) == 914).and.(ZWAGON(kw,4) <= 270.) ) then
!       iterr(6)=iterr(6)+1 
!       kobs=kobs-1 ; kw=iw0
!       cycle subset
!     endif
    enddo wagons

  enddo subset

  go to 100

200 continue
write(BATOUT,*); write(NULOUT,*) '*** AIRS Nb d''obs selectionnees :',kobs-iobs0
write(BATOUT,*)"Selection en Fov : 1/",AIRS_FOV_SAUT+1," et en Scanline : 1/",AIRS_SCL_SAUT+1
if(iterr(1)>0) write(BATOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(2)>0) write(BATOUT,'(a29,i8)') 'WARNING - num sat /= 784 :   ',iterr(2)
write(BATOUT,'(a29,i8)') 'Rejets cover >5 et <100 :    ',iterr(3)
write(BATOUT,'(a29,i8)') 'Rejets Tb <150K et >350K :   ',iterr(5)
write(BATOUT,'(a29,i8)') 'Rejets Tb(914) < 270K :      ',iterr(6)
write(BATOUT,'(a29,i8)') 'Rejets par selection  :      ',iterr(4)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_airs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_airs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_airs  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_airs

!========================================================================
! geowind :  F. GUILLAUME & C. PAYAN 03/2005
! arguments : kobs, kw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_geowind(nomfic,kobs,kw)

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(4), nulbufr
INTEGER(KIND=JPIM) :: isat, iprod, icanal, icanalcep, id_freq
LOGICAL            :: l_ir,l_vis,l_clvw,l_csvw,l_mvw
REAL(KIND=JPRB)    :: zlat, zlon
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GEOWIND',0,ZHOOK_HANDLE)
 
iterr=0
iret=0
l_ir=.true.
l_vis=.true.
l_clvw=.true.
l_csvw=.false.
l_mvw=.true.
nbchannels = 2
iobs0=kobs

! Read in bufr file 
!-----------------

call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  iret=0
  kel=jwork/ksup(6)
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310014) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)
    zlat  = values((j-1)*kel+12)
    zlon  = values((j-1)*kel+13)
    isat  = int(values((j-1)*kel+1))
    iprod = int(values((j-1)*kel+2))

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+6:(j-1)*kel+11)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+6:(j-1)*kel+11)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! rejet si latitude ou longitude hors sphere
    if (abs(zlat) > 90. .or. abs(zlon) > 180.) then 
      iterr(1) = iterr(1)+1
      cycle subset
    endif

! rejet si satellite incorrect
!   if (isat /= 52 .and. isat /= 54)           cycle subset

! rejet si producteur non prevu
    if (iprod /= 254 .and. iprod /= 160 .and. &
      & iprod /= 34 .and. iprod /= 173) then
      iterr(2) = iterr(2)+1
      cycle subset
    endif

! rejet si pression incorrecte
    if (values((j-1)*kel+16) == RABSI) then
      iterr(3) = iterr(3)+1
      cycle subset
    endif

! rejet si canal hors [1-3,5,7]
    icanal = int(values((j-1)*kel+15))

    if (icanal == 1) then 
       if ( .not. l_ir)         cycle subset
    else if (icanal == 2) then
       if ( .not. l_vis)        cycle subset
    else if (icanal == 3) then
       if ( .not. l_clvw)       cycle subset
    else if (icanal == 5) then
       if ( .not. l_csvw)       cycle subset
    else if (icanal == 7) then
       if ( .not. l_mvw)        cycle subset
    else
                                cycle subset
    endif

! rejet si le vent est incorrect
    if (int(values((j-1)*kel+17)) > 360 &
      & .or. values((j-1)*kel+18) == RABSI) then
       iterr(4) = iterr(4)+1
       cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=3
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=int(ksec1(7))*10000000+icanal*1000000+iprod*1000+90
    write(CLSID(kobs),'(5x,i3.3)') isat ! ident
    ZENT(kobs,NCIDAT)=values((j-1)*kel+6)*10000+values((j-1)*kel+7)*100+values((j-1)*kel+8)
    ZENT(kobs,NCIETM)=values((j-1)*kel+9)*10000+values((j-1)*kel+10)*100+values((j-1)*kel+11)
    ZENT(kobs,NCILAT)=zlat
    ZENT(kobs,NCILON)=zlon
    ZENT(kobs,NCINLV)=nbchannels
    ZENT(kobs,NCIRLN)=ktdlst(1) 

! for each centre the order of QI values is different, but should be harmonized here to put the following
! QI_1: MPEF FG-QI
! QI_2: rff
! QI_3: MPEF noFG-QI
    if (iprod == 254) then          ! EUMETSAT
        ZENTSUP(kobs,1)= values((j-1)*kel+211)
        ZENTSUP(kobs,2)= RABSO                 ! deja valeur par defaut 
        ZENTSUP(kobs,3)= values((j-1)*kel+235)
    else if (iprod == 160) then     ! NESDIS
        ZENTSUP(kobs,1)= values((j-1)*kel+239)
        ZENTSUP(kobs,2)= values((j-1)*kel+225)
        ZENTSUP(kobs,3)= values((j-1)*kel+211)
    else if (iprod ==  34) then     ! JMA
        ZENTSUP(kobs,1)= values((j-1)*kel+211)
        ZENTSUP(kobs,2)= values((j-1)*kel+259)
        ZENTSUP(kobs,3)= values((j-1)*kel+235)
    endif
    ZENTSUP(kobs,4)= iprod                    ! centre origine

! Computational Method as CEP
    if (icanal == 1 ) icanalcep = 1
    if (icanal == 2 ) icanalcep = 2
    if (icanal == 3 ) icanalcep = 0
    if (icanal == 5 ) icanalcep = 5
    if (icanal == 7 ) icanalcep = 3

! update of the computational Method for satellites with more than one channel per band (computational Method)
    CALL SATOBFREQ(isat,values((j-1)*kel+19),id_freq) ! satid, channel freq, cep id_freq 
    ZENTSUP(kobs,5) = icanalcep + 100 * id_freq  ! comp_method@satob
    ZENTSUP(kobs,6) = values((j-1)*kel+19)       ! chan_freq@satob
    ZENTSUP(kobs,7) = values((j-1)*kel+21)       ! tb@satob
    ZENTSUP(kobs,8) = values((j-1)*kel+25)       ! zenith@satob

    wagons : do jc=1,nbchannels
      kw=kw+1
      if (jc == 1) then
        ZWAGON(kw,1)=3
        ZWAGON(kw,2)=values((j-1)*kel+16)      ! pression
        ZWAGON(kw,3)=values((j-1)*kel+18)      ! ff
        ZWAGON(kw,4)=values((j-1)*kel+17)      ! dd
        ZWAGON(kw,5)= 2063                     ! iflg
      else if (jc == 2) then
        ZWAGON(kw,1)=2
        ZWAGON(kw,2)=values((j-1)*kel+16)      ! pression
        ZWAGON(kw,4)=values((j-1)*kel+21)      ! t
        ZWAGON(kw,5)= 2063                     ! iflg
      endif
    enddo wagons
  enddo subset

  go to 100

200 continue
write(BATOUT,*); write(NULOUT,*) '*** GEOWIND Nb d''obs selectionnees :',kobs-iobs0
call flush(BATOUT)
if(iterr(1)>0) write(BATOUT,'(a36,i8)') 'WARNING position ou date incorrecte ',iterr(1)
write(BATOUT,'(a32,i8)') 'Rejet producteur /= (34,254,160) ',iterr(2)
write(BATOUT,'(a32,i8)') 'Rejet pression incorrecte        ',iterr(3)
write(BATOUT,'(a32,i8)') 'Rejet donnees vent incorrectes   ',iterr(4)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GEOWIND',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_geowind  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_geowind  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_geowind  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_geowind

!========================================================================
!  T. Montmerle   CNRM/GMAP/OBS     02/2005
!  D. Puech  02/2005 adaptation au format standard de decodage
!                    adaptations odb
!  P. Moll   04/2007 ajout controle angle zenithal et tb
!
!  MSG/Seviri Clear Sky Radiances data Bufr to bator converter
!========================================================================

SUBROUTINE bator_lbufr_sev(nomfic,kobs,kw)

implicit none

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(1), nulbufr
REAL(KIND=JPRB) :: vlat, vlon
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SEV',0,ZHOOK_HANDLE)

iterr(:)=0 
nbchannels=8
iobs0=kobs

! Read in bufr file 
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
     if (ktdlst(1) .ne. 310023) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! controle lat/lon
    vlat=values((j-1)*kel+12)
    vlon=values((j-1)*kel+13)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1  
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+6:(j-1)*kel+11)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+6:(j-1)*kel+11)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! controle angle zenithal
    if (values((j-1)*kel+17) >= 75.) then
      iterr(1)=iterr(1)+1
      cycle subset
    endif
! controle Tb
    do jc=1,nbchannels
      if (values((j-1)*kel+121+((jc-1)*8)) < 150. .OR. values((j-1)*kel+121+((jc-1)*8)) > 350.) then
        iterr(1)=iterr(1)+1
        cycle subset
      endif
    enddo
    if (kobs.eq.1000) then
      write(BATOUT,*) "*** Exemple de donnees lues : "
      write(BATOUT,*) '*** Lon:',vlon,' Lat:',vlat
      write(BATOUT,*) '*** Canal 1: Tb:',values((j-1)*kel+121),' Cld free:',values((j-1)*kel+38), &
        &  ' Freq:',values((j-1)*kel+117)
      write(BATOUT,*) '*** Canal 2: Tb:',values((j-1)*kel+129),' Cld free:',values((j-1)*kel+43), &
        &  ' Freq:',values((j-1)*kel+125)
      write(BATOUT,*) '*** Canal 3: Tb:',values((j-1)*kel+137),' Cld free:',values((j-1)*kel+48), &
        &  ' Freq:',values((j-1)*kel+133)
      write(BATOUT,*) '*** Canal 4: Tb:',values((j-1)*kel+145),' Cld free:',values((j-1)*kel+53), &
        &  ' Freq:',values((j-1)*kel+141)
      write(BATOUT,*) '*** Canal 5: Tb:',values((j-1)*kel+153),' Cld free:',values((j-1)*kel+58), &
        &  ' Freq:',values((j-1)*kel+149)
      write(BATOUT,*) '*** Canal 6: Tb:',values((j-1)*kel+161),' Cld free:',values((j-1)*kel+63), &
        &  ' Freq:',values((j-1)*kel+157)
      write(BATOUT,*) '*** Canal 7: Tb:',values((j-1)*kel+169),' Cld free:',values((j-1)*kel+68), &
        &  ' Freq:',values((j-1)*kel+165)
      write(BATOUT,*) '*** Canal 8: Tb:',values((j-1)*kel+177),' Cld free:',values((j-1)*kel+73), &
        &  ' Freq:',values((j-1)*kel+173)
    endif

    kobs=kobs+1

!* Sat Id
!---------
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident

!* En-tete
!----------
    ZENT(kobs,NCIOTP) = 7
    ZENT(kobs,NCIRFL) = 111111
    ZENT(kobs,NCIOCH) = 211210
    ZENT(kobs,NCIALT) = values((j-1)*kel+19) ! hauteur station
    ZENT(kobs,NCIDAT) = values((j-1)*kel+6)*10000+values((j-1)*kel+7)*100+values((j-1)*kel+8)
    ZENT(kobs,NCIETM) = values((j-1)*kel+9)*10000+values((j-1)*kel+10)*100+values((j-1)*kel+11)
    ZENT(kobs,NCINLV) = nbchannels
    ZENT(kobs,NCILAT) = vlat               ! Latitude
    ZENT(kobs,NCILON) = vlon               ! Longitude

!* En-tete supplementaire (former 200 lines)
!--------------------------------------------
    ZENTSUP(kobs,1) = 21                   ! sensor
    ZENTSUP(kobs,5) = values((j-1)*kel+19) ! hauteur station
    ZENTSUP(kobs,6) = values((j-1)*kel+17) ! satellite zenith angle
    ZENTSUP(kobs,9) = values((j-1)*kel+18) ! solar zenith angle

!* Wagons
!--------
    wagons : do jc=1,nbchannels
      kw=kw+1
      ZWAGON(kw,1) = 119
      ZWAGON(kw,2) = jc      ! numero de canal
      ZWAGON(kw,3) = values((j-1)*kel+33+(jc*5))      ! Amount of cloud free
      ZWAGON(kw,4) = values((j-1)*kel+113+(jc*8))     ! temperatures de brillance
      ZWAGON(kw,5) = 0
    enddo wagons

  enddo subset

  go to 100

200 continue
write(BATOUT,*); write(NULOUT,*) '*** Seviri Nb d''obs selectionnees :',kobs-iobs0
if(iterr(1)>0) write(BATOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SEV',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_seviri  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_seviri  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_seviri  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_sev

!========================================================================
! qscat :  D. Puech - C. Payan
! arguments : kobs, kw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_qscat(nomfic,kobs,kw)

USE YOMCOCTP  ,ONLY : NSCATT ,NSCAT5 ,NSCATTSQ ,NSCAT5SQ
USE YOMOBS    ,ONLY : LMKCMARPL

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, nmxwind ,inc
INTEGER(KIND=JPIM) :: iterr(1), ilev, iflag, iobs0, iprod, nulbufr
INTEGER(KIND=JPIB) :: iw0
REAL(KIND=JPRB) :: vlat, vlon, zff, zdd, zu, zv
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL         :: llmkcmarpl

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_QSCAT',0,ZHOOK_HANDLE)

iprod = 85    ! producteur LFPW
iterr(:)=0 
nmxwind=4  ! nb max de vents par obs 
iflag=15   ! flag qualite wagon (3 en 1) et (3 en 3)
iobs0=kobs
llmkcmarpl=LMKCMARPL(NSCAT5SQ,NSCATTSQ) !Qscat

! Read in bufr file 
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
    if (ktdlst(1) .ne. 312211) then  ! controle du type de codage
      iterr(1)=iterr(1)+1 
      go to 100  
     endif
  endif

  subset : do j=1,ksup(6)

! controle lat/lon
    vlat=values((j-1)*kel+15)
    vlon=values((j-1)*kel+16)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

! ----->> recuperation et controle de la date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+9:(j-1)*kel+14)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+9:(j-1)*kel+14)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=NSCATT
    ZENT(kobs,NCIRFL)=11111
!   ZENT(kobs,NCIOCH)=NSCAT5
    ZENT(kobs,NCIOCH)=iprod*1000+NSCAT5   ! iprod=85 (LFPW)
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
    ZENT(kobs,NCIDAT)=values((j-1)*kel+9)*10000+values((j-1)*kel+10)*100+values((j-1)*kel+11)
    ZENT(kobs,NCIETM)=values((j-1)*kel+12)*10000+values((j-1)*kel+13)*100+values((j-1)*kel+14)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr
    ZENTSUP(kobs,3)=values((j-1)*kel+18)  ! cell number
    ZENTSUP(kobs,4)=values((j-1)*kel+19)  ! cell quality flag
    ZENTSUP(kobs,5)=values((j-1)*kel+22)  ! number of vector ambiguities
    iw0=kw
    ilev=0
!Qscat bodies, in short:
!(ddamb,ffamb)=(111,112) ,(uamb,vamb)=(125,124)
!   if(llmkcmarpl), we need exactly 4*((111,112),(125,124))
!   else at the maximum 4*(125,124)
    inc=5
    wagons : do jc=1,nmxwind
      zu=RABSI ;zv=RABSI             ! reste a RABSI si llmkcmarpl ;initialisation dans screening
      zff=values((j-1)*kel+20+(jc*inc))
      zdd=values((j-1)*kel+22+(jc*inc))
      if(.not.llmkcmarpl) then
         if((zff<0._jprb).or.(zff>200._jprb)) cycle wagons
         if((zdd<0._jprb).or.(zdd>360._jprb)) cycle wagons
         call uvcom(zdd,zff,zu,zv)
      endif
      if(llmkcmarpl) then
         kw=kw+1 ; ilev=ilev+2
         ZWAGON(kw,1)=111
         ZWAGON(kw,2)=values((j-1)*kel+24+(jc*inc))   ! likelihood
         ZWAGON(kw,4)=zdd                           ! dd en deg dans llmkcmarpl                
         ZWAGON(kw,5)=iflag
         kw=kw+1
         ZWAGON(kw,1)=112
         ZWAGON(kw,2)=values((j-1)*kel+24+(jc*inc))   ! likelihood
         ZWAGON(kw,4)=zff                           ! ff
         ZWAGON(kw,5)=iflag
      endif
      kw=kw+1 ; ilev=ilev+2
      ZWAGON(kw,1)=125
      ZWAGON(kw,2)=values((j-1)*kel+24+(jc*inc))   ! likelihood
      ZWAGON(kw,4)=zu                            ! vent zonal                 
      if(zu/=RABSI) ZWAGON(kw,5)=iflag
      kw=kw+1
      ZWAGON(kw,1)=124
      ZWAGON(kw,2)=values((j-1)*kel+24+(jc*inc))   ! likelihood
      ZWAGON(kw,4)=zv                            ! vent meridien              
      if(zv/=RABSI) ZWAGON(kw,5)=iflag
    enddo wagons

    if( ilev == 0 ) then
      iterr(1)=iterr(1)+1 
      kobs=kobs-1 ; kw=iw0
    else     
      ZENT(kobs,NCINLV)=ilev
    endif

  enddo subset

  go to 100

200 continue
if(kobs-iobs0 == 0) then
  write(BATOUT,*) 'WARNING - QSCAT pas de donnees'
else
  write(BATOUT,*); write(NULOUT,*) '*** QSCAT Nb d''obs selectionnees :',kobs-iobs0
endif
if(iterr(1)>0) write(BATOUT,'(a35,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_QSCAT',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_qscat  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_qscat  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_qscat  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_qscat

!========================================================================
! gpsro :  D. Puech / P. Poli    04/2006
! arguments : kobs, kw = derniere obs et dernier wagon remplis
! Modifications:
! Poli. Modified on 24/08/2006. Added gross QC checks on all variables,
!                               each level = one observation with one body
! Poli. Modified on 07/09/2006. Added reading of refractivity and height,
!                               geoid undulation, and QC flag
! Poli. Modified on 27/10/2006. Added option to deactivate tangent point drift
! Poli. Modified on 09/11/2006. Added options to screen out suspicious data
! Poli. Modified on 06/03/2007. Changed where impact parameter and altitude
!                               are stored. Add geoid undulation.
! Poli. Modified on 12/03/2007. For lat/lon profile, use either lowest level
!                               or profile report
! Poli. Modified on 14/03/2007. Added temperature vs geop. hght.
! Poli. Modified on 15/03/2007. Added QC checks on ref, hght, temp, geop hght
! Poli. Modified on 18/04/2007. Remove bending angle observations equal to 0.
! Poli. Modified on 18/04/2007. Removed print * instructions
! Poli. Modified on 11/12/2007. Throw out profiles with confidence < 100%
! Poli. Modified on 05/06/2008. Adaptations for METOP GRAS
!========================================================================

SUBROUTINE bator_lbufr_gpsro(nomfic,kobs,kw)

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, jg, jf, jd, je, &
                    & nblevels, nblevels_bending, nblevels_refrac, nbfreqs, &
                    & nblevels_temperature, satid, satid_METOP=4
INTEGER(KIND=JPIM), PARAMETER :: nmxlevels=300 ! nb max de niveaux par obs
INTEGER(KIND=JPIM) :: j0, j1, jinc, iobs0, iobs00, iterr(29), &
                    & isoundingid, j2, nulbufr
INTEGER(KIND=JPIB) :: iw0, iw00, jw, jw0, nw0
INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE:: jc_pointer_obs,jc_pointer_wagon
REAL(KIND=JPRB) :: vlat_prof, vlon_prof, vlat, vlon, fmean, &
                    & zprofile_qc, zprofile_confidence
LOGICAL         :: llignore_tpd,ll_applyqc1,ll_applyqc2,ll_applyqc3
LOGICAL         :: ll_bad_confidence, ll_bad_product, ll_bad_exph_proc, &
                 & ll_bad_bend_proc, ll_bkg_product
! ll_applyqc1: if set, retains only data with z_start < 10 km
! ll_applyqc2: if set, retains only data with dn/dz_minabove > -50 km-1
!                              and dn/dz < -0.001 and dn/dz/=0
! ll_applyqc3: if set, retains only data with d2n/dz2_minabove >= -100. km-2
!                              and d2n/dz2_maxabove <= +100. km-2
INTEGER(KIND=JPIM) :: IQC1,IQC2,IQC3
LOGICAL,DIMENSION(1:nmxlevels) :: lqc2, lqc3
REAL(KIND=JPRB) :: dndz(nmxlevels), d2ndz2(nmxlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GPSRO',0,ZHOOK_HANDLE)

! default is to account for TPD (variable below=.FALSE.)
llignore_tpd=.FALSE.
ll_applyqc1=.TRUE.
ll_applyqc2=.TRUE.
ll_applyqc3=.TRUE.
iterr(:)=0
iobs0=kobs
isoundingid=0

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
      if (ktdlst(1) .ne. 310026) go to 100 ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

    ! get satid and profile QC
    satid=int(values((j-1)*kel+1))
    zprofile_qc=values((j-1)*kel+13)
    zprofile_confidence=values((j-1)*kel+14)

    ! QC: remove the following:
    ! - profiles with per cent confidence < 100%
    ! - profiles marked as bad (either at top level, or during 
    !   bending angle processing, or during excess phase processing)
    ! - profiles which are in fact "background"
    ll_bad_confidence=zprofile_confidence <= 99.9
    ll_bad_product   =ibits(int(zprofile_qc),15,1) == 1
    ll_bad_exph_proc =ibits(int(zprofile_qc),12,1) == 1
    ll_bad_bend_proc =ibits(int(zprofile_qc),11,1) == 1
    ll_bkg_product   =ibits(int(zprofile_qc), 1,1) == 1
    IF (ll_bad_confidence) iterr(23)=iterr(23)+1
    IF (ll_bad_product   ) iterr(24)=iterr(24)+1
    IF (ll_bad_exph_proc ) iterr(25)=iterr(25)+1
    IF (ll_bad_bend_proc ) iterr(26)=iterr(26)+1
    IF (ll_bkg_product   ) iterr(27)=iterr(27)+1
    IF ((ll_bad_confidence .or. ll_bad_product .or. ll_bad_exph_proc .or. &
      &  ll_bad_bend_proc  .or. ll_bkg_product) .and. &
      & (satid/=satid_METOP)) THEN
       cycle subset
    ENDIF

    ! get and QC nblevels_bending
    nblevels_bending=INT(values((j-1)*kel+38))
    nblevels=MIN(nblevels_bending,nmxlevels)
    if (nblevels == nmxlevels) &
     & iterr(3)=iterr(3)+(nblevels_bending-nmxlevels)
    if (nblevels < 1) then
       iterr(10)=iterr(10)+1
       cycle subset
    endif

    ! QC lat/lon : use lowest level report
    vlat_prof=values((j-1)*kel+39)
    vlon_prof=values((j-1)*kel+40)
    ! if missing, use profile report
    if ((abs(vlat_prof) > 90.).or.(abs(vlon_prof) > 180.)) then
      vlat_prof=values((j-1)*kel+30)
      vlon_prof=values((j-1)*kel+31)
    endif
    if ((abs(vlat_prof) > 90.).or.(abs(vlon_prof) > 180.)) then
      iterr(4)=iterr(4)+1
      cycle subset
    endif

    ! QC date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+7:(j-1)*kel+12)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+7:(j-1)*kel+12)),iret)
      if (iret /= 0) then
        iterr(2)=iterr(2)+1
        cycle subset
      endif
    else
      iterr(2) = iterr(2) + 1
      cycle subset
    endif

    j0=0
    iobs00=kobs
    iw00=kw

    ! new sounding
    isoundingid = isoundingid + 1

    if (allocated(jc_pointer_obs)) deallocate(jc_pointer_obs)
    if (allocated(jc_pointer_wagon)) deallocate(jc_pointer_wagon)
    allocate(jc_pointer_obs(nblevels_bending), &
           & jc_pointer_wagon(nblevels_bending))
    levels : do jc=1,nblevels_bending

      nbfreqs=INT(values((j-1)*kel+j0+42))
      jinc=nbfreqs*6+5

      if (jc > nblevels) then
         j0=j0+jinc
         cycle levels
      endif

      kobs=kobs+1

      ! save level number associated with obs number kobs
      jc_pointer_obs(kobs-iobs00)=jc

      ! save isoundingid and quality flag
      ZENTSUP(kobs,3)=real(isoundingid,JPRB)
      ZENTSUP(kobs,4)=zprofile_qc

      ! save satid, date, time
      ZENT(kobs,NCIOTP)=10
      ZENT(kobs,NCIRFL)=11111
      ZENT(kobs,NCIOCH)=250
      write(CLSID(kobs),'(5x,i3.3)') satid ! ident
      ZENT(kobs,NCIDAT)= &
    & values((j-1)*kel+7)*10000+values((j-1)*kel+8)*100+values((j-1)*kel+9)
      ZENT(kobs,NCIETM)= &
    & values((j-1)*kel+10)*10000+values((j-1)*kel+11)*100+values((j-1)*kel+12)
      ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr

      ! save and QC Earth local curvature radius and geoid undulation
      ZENTSUP(kobs,1)=values((j-1)*kel+35)  ! rayon de courbure
      ZENTSUP(kobs,5)=values((j-1)*kel+37)  ! geoid height above
                                            ! WGS-84 ellipsoid
      if (ZENTSUP(kobs,1) < 6250.E3_JPRB .or. &
        & ZENTSUP(kobs,1) > 6450.E3_JPRB .or. &
        & ZENTSUP(kobs,5) < -200._JPRB .or. &
        & ZENTSUP(kobs,5) >  200._JPRB) then
        iterr(6)=iterr(6)+1
        kobs=kobs-1
        j0=j0+jinc
        cycle levels
      endif

      ! save and QC lat, lon
      vlat=values((j-1)*kel+39+j0)
      vlon=values((j-1)*kel+40+j0)
      if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
        iterr(5)=iterr(5)+1
        kobs=kobs-1
        j0=j0+jinc
        cycle levels
      endif
      IF (.not.(llignore_tpd)) THEN
        ! default case: tangent point drift is accounted for
        ZENT(kobs,NCILAT)=vlat
        ZENT(kobs,NCILON)=vlon
      ELSE
        ZENT(kobs,NCILAT)=vlat_prof
        ZENT(kobs,NCILON)=vlon_prof
      ENDIF

      ! save azimuth
      ZENTSUP(kobs,2)=values((j-1)*kel+41+j0)  ! azimuth

      ! QC nbfreqs
      if (nbfreqs < 1) then
         iterr(11)=iterr(11)+1
         kobs=kobs-1
         j0=j0+jinc
         cycle levels
      endif

      iw0=kw

      freq : do jf=1,nbfreqs
        fmean=values((j-1)*kel+j0+43+((jf-1)*6))
        if (fmean == 0.) then ! retain ionospheric-corrected frequency
                              ! (other frequencies are L1 and L2)
          kw=kw+1

         ! save level number associated with wagon number kw
         jc_pointer_wagon(kw-iw00)=jc

          ZWAGON(kw,1)=162

          ! save and QC impact parameter
          ZWAGON(kw,2)= values((j-1)*kel+j0+44+((jf-1)*6)) ! impact parameter
          if (ZWAGON(kw,2) < 6200.e3_JPRB .or. ZWAGON(kw,2) > 6600.e3_JPRB) then
             iterr(7)=iterr(7)+1
             kw=kw-1
             cycle freq
          endif

          ! save and QC bending angle
          ZWAGON(kw,4)= values((j-1)*kel+j0+45+((jf-1)*6)) ! bending angle
          if (ZWAGON(kw,4) <= 0._JPRB .or. ZWAGON(kw,4) > 6.e-2_JPRB) then
             iterr(8)=iterr(8)+1
             kw=kw-1
             cycle freq
          endif
        endif
      enddo freq

      j0=j0+jinc

      ! save number of wagons (should equal one)
      ZENT(kobs,NCINLV)=kw-iw0

      ! QC no good data found
      if (kw == iw0) then
         iterr(9)=iterr(9)+1
         kobs=kobs-1
      endif

    enddo levels

    ! get refractivity and height profiles
    if (kw > iw00) then

       j1=38+j0

       ! get and QC nblevels_refrac
       nblevels_refrac=INT(values((j-1)*kel+j1+1))
       if (nblevels_refrac < 1 .or. nblevels_refrac /= nblevels_bending) then
          if (nblevels_refrac < 1) iterr(12)=iterr(12)+1
          if (nblevels_refrac /= nblevels_bending) iterr(13)=iterr(13)+1
          ! If refractivity is missing, Force fail qc2 and qc3
          loop_failqc : do jw = iw00+1,kw
             jg=iobs00+(jw-iw00)
             ! apply qc2
             if (ll_applyqc2) then
                IQC2=INT(ZENTSUP(jg,4),JPIM)
                IQC2=IBSET(IQC2,17)
                ZENTSUP(jg,4) = REAL(IQC2,JPRB)
                iterr(28)=iterr(28)+1
             endif
             ! apply qc3
             if (ll_applyqc3) then
                IQC3=INT(ZENTSUP(jg,4),JPIM)
                IQC3=IBSET(IQC3,18)
                ZENTSUP(jg,4) = REAL(IQC3,JPRB)
                iterr(29)=iterr(29)+1
             endif
          enddo loop_failqc
          cycle subset
       endif

       ! loop on wagons: get refractivity
       loop_calcref : do jw = iw00+1,kw

          ! find level number for wagon number kw
          jd=jc_pointer_obs(jw-iw00)
          je=jc_pointer_wagon(jw-iw00)
          if (jd /= je) then
             write (BATOUT,806) 'jc_pointer_obs and jc_pointer_wagon do not match -- check BUFR data'
             !print *,'jc_pointer_obs',jd
             !print *,'jc_pointer_wagon',je
             !print *,'iw00, jw',iw00,jw
          endif

          ! save and QC refractivity and height
          ZWAGON(jw,7)=values((j-1)*kel+j1+3+(jd-1)*6) ! refractivity
          ZWAGON(jw,3)=MAX(1.0_JPRB,values((j-1)*kel+j1+2+(jd-1)*6))
                       ! height above geoid
          IF (ZWAGON(jw,7) < 0._JPRB .or. ZWAGON(jw,7) > 500._JPRB .or. &
            & ZWAGON(jw,3) < 0._JPRB .or. ZWAGON(jw,3) > 1.e5_JPRB) THEN
             ZWAGON(jw,7) = RABSO
             ZWAGON(jw,3) = RABSO
             iterr(20) = iterr(20) + 1
          ENDIF

          ! apply qc1
          if (ll_applyqc1.and.jw==iw00+1) then
            if (.not.(ZWAGON(jw,3)<10.0E3_JPRB)) then
              do jg=iobs00+1,kobs
                 IQC1=INT(ZENTSUP(jg,4),JPIM)
                 IQC1=IBSET(IQC1,16)
                 ZENTSUP(jg,4) = REAL(IQC1,JPRB)
              enddo
              !print *,'QC1 out ROID ZENTSUP(',iobs00+1,':',kobs,',4):', &
              !      & minval(ZENTSUP(iobs00+1:kobs,4)), &
              !      & maxval(ZENTSUP(iobs00+1:kobs,4))
              iterr(15)=iterr(15)+1
            endif
          endif

       enddo loop_calcref

       ! loop on wagons: calculate dn/dz and d2n/dz2
       dndz(:)   = 0._JPRB
       d2ndz2(:) = 0._JPRB

       loop_calcdndz : do jw = iw00+1,kw-1
          jw0=jw-iw00
          IF (ZWAGON(jw+1,7) /= RABSO .and. ZWAGON(jw,7) /= RABSO .and. &
            & ZWAGON(jw+1,3) /= RABSO .and. ZWAGON(jw,3) /= RABSO) THEN
             dndz(jw0) = (ZWAGON(jw+1,7)-ZWAGON(jw,7))/ &
                       & MAX(1.0E-3_JPRB,(ZWAGON(jw+1,3)-ZWAGON(jw,3))*1.E-3)
             ZWAGON(jw,6)=dndz(jw0)*1.E-3_JPRB ! dN/dz observation in m-1
          ELSE
             dndz(jw0) = RABSO
             ZWAGON(jw,6)=RABSO
          ENDIF
       enddo loop_calcdndz
       nw0=kw-iw00
       dndz(nw0) = dndz(nw0-1)
       IF (dndz(nw0) /= RABSO) THEN
          ZWAGON(kw,6)=dndz(nw0)*1.E-3_JPRB ! top-most dN/dz observation in m-1
       ELSE
          ZWAGON(kw,6)=RABSO
       ENDIF
       !print *,'dndz(1:',nw0,'):',dndz(1:nw0)

       loop_calcd2ndz2 : do jw = iw00+1,kw-1
          jw0=jw-iw00
          IF (dndz(jw0+1)    /= RABSO .and. dndz(jw0)    /= RABSO .and. &
            & ZWAGON(jw+1,3) /= RABSO .and. ZWAGON(jw,3) /= RABSO) THEN
             d2ndz2(jw0) = (dndz(jw0+1)-dndz(jw0))/ &
                       & MAX(1.0E-3_JPRB,(ZWAGON(jw+1,3)-ZWAGON(jw,3))*1.E-3)
          ELSE
             d2ndz2(jw0) = RABSO
          ENDIF
       enddo loop_calcd2ndz2
       d2ndz2(nw0) = d2ndz2(nw0-1)
       !print *,'d2ndz2(1:',nw0,'):',d2ndz2(1:nw0)

       ! get qc2, and qc3
       lqc2(:) = .TRUE.
       lqc3(:) = .TRUE.
       loop_getqc : do jw0 = 1, nw0
          lqc2(jw0) = lqc2(jw0) .and. &
              & (minval(dndz(jw0:nw0))>-50._JPRB) .and. &
              & (dndz(jw0)<-0.001_JPRB) .and. &
              & (dndz(jw0)/=0._JPRB) .and. (dndz(jw0)/=RABSO)
          lqc3(jw0) = lqc3(jw0) .and. &
              & (minval(d2ndz2(jw0:nw0))>=-100._JPRB) .and. &
              & (maxval(d2ndz2(jw0:nw0))<=100._JPRB)
       enddo loop_getqc

       ! Apply qc2 and qc3
       loop_applyqc : do jw = iw00+1,kw

          ! apply qc2
          if (ll_applyqc2.and.(.not.lqc2(jw-iw00))) then
             jg=iobs00+(jw-iw00)
             IQC2=INT(ZENTSUP(jg,4),JPIM)
             IQC2=IBSET(IQC2,17)
             ZENTSUP(jg,4) = REAL(IQC2,JPRB)
             !print *,'QC2 out ',jw-iw00,' obs # ',iobs00+jw-iw00, &
             !      & ' wagon # ',jw, ' ROID # ',ZENTSUP(iobs00+(jw-iw00),3)
             iterr(16)=iterr(16)+1
          endif

          ! apply qc3
          if (ll_applyqc3.and.(.not.lqc3(jw-iw00))) then
             jg=iobs00+(jw-iw00)
             IQC3=INT(ZENTSUP(jg,4),JPIM)
             IQC3=IBSET(IQC3,18)
             ZENTSUP(jg,4) = REAL(IQC3,JPRB)
             !print *,'QC3 out ',jw-iw00,' obs # ',iobs00+jw-iw00, &
             !      & ' wagon # ',jw, ' ROID # ',ZENTSUP(iobs00+(jw-iw00),3)
             iterr(17)=iterr(17)+1
          endif

       enddo loop_applyqc

       ! get temperature
       j2=j1+1+nblevels_refrac*6

       ! get and QC nblevels_temperature
       nblevels_temperature=INT(values((j-1)*kel+j2+1))
       if (nblevels_temperature < 1) then
          iterr(18)=iterr(18)+1
          cycle subset
       endif
       if (nblevels_temperature > nblevels_bending) then
          iterr(19)=iterr(19)+1
          cycle subset
       endif

       ! loop on wagons: get temperature
       loop_calctemp : do jw = iw00+1,kw

          ! find level number for wagon number kw
          jd=jc_pointer_obs(jw-iw00)

          ! save and QC temperature
          ZWAGON(jw,8)=values((j-1)*kel+j2+4+(jd-1)*10) ! temperature
          IF (ZWAGON(jw,8) < 150._JPRB .or. ZWAGON(jw,8) > 350._JPRB) THEN
             ZWAGON(jw,8) = RABSO
             iterr(21) = iterr(21) + 1
          ENDIF

          ! save and QC geopotential height at which temperature is reported
          ZWAGON(jw,9)=values((j-1)*kel+j2+2+(jd-1)*10) ! geopot. height
          IF (ZWAGON(jw,9) < 0. .or. ZWAGON(jw,9) > 8.e4) THEN
             ZWAGON(jw,9) = RABSO
             iterr(22) = iterr(22) + 1
          ENDIF

       enddo loop_calctemp

    endif
    deallocate(jc_pointer_obs,jc_pointer_wagon)

  enddo subset

  go to 100

200 continue
if(kobs-iobs0 == 0) then
  write(BATOUT,*) 'WARNING - GPSRO pas de donnees'
else
  write(BATOUT,*); write(NULOUT,*) &
  & '*** GPSRO Nb d''obs selectionnees :',kobs-iobs0
endif

if (iterr(1)>0)  write(BATOUT,804) &
 & 'Pb de bases sur BUFR         : ', iterr(1)
if (iterr(2)>0)  write(BATOUT,804) &
 & 'Profiles with invalid date   : ', iterr(2)
if (iterr(3)>0)  write(BATOUT,804) &
 & 'Levels not read(>nmxlevels)  : ', iterr(3)
if (iterr(4)>0)  write(BATOUT,804) &
 & 'Profiles with invalid lat/lon: ', iterr(4)
if (iterr(5)>0)  write(BATOUT,804) &
 & 'Levels with invalid lat/lon  : ', iterr(5)
if (iterr(6)>0)  write(BATOUT,804) &
 & 'Levels with invalid radcurv  : ', iterr(6)
if (iterr(7)>0)  write(BATOUT,804) &
 & 'Levels with invalid imp par  : ', iterr(7)
if (iterr(8)>0)  write(BATOUT,804) &
 & 'Levels with invalid ben ang  : ', iterr(8)
if (iterr(9)>0)  write(BATOUT,804) &
 & 'Levels with no good data     : ', iterr(9)
if (iterr(10)>0) write(BATOUT,804) &
 & 'Profiles with nblevels_bend<1: ', iterr(10)
if (iterr(11)>0) write(BATOUT,804) &
 & 'Levels with nbfreqs<1        : ', iterr(11)
if (iterr(12)>0) write(BATOUT,804) &
 & 'Profiles with nblevels_refr<1: ', iterr(12)
if (iterr(13)>0) write(BATOUT,804) &
 & 'Profiles with nlev_b /= nlevr: ', iterr(13)
if (iterr(14)>0) write(BATOUT,804) &
 & 'Profiles completely QCed out : ', iterr(14)
if (iterr(15)>0) write(BATOUT,805) &
 & 'Profiles with zstart<10km    : ', iterr(15)
if (iterr(16)>0) write(BATOUT,805) &
 & 'Level with dN/dZ suspicious  : ', iterr(16)
if (iterr(17)>0) write(BATOUT,805) &
 & 'Level with d2N/dZ2 suspicious: ', iterr(17)
if (iterr(18)>0) write(BATOUT,804) &
 & 'Profiles with nblevels_temp<1: ', iterr(18)
if (iterr(19)>0) write(BATOUT,804) &
 & 'Profiles with nlev_b <  nlevt: ', iterr(19)
if (iterr(20)>0) write(BATOUT,805) &
 & 'Level with missing ref or hgt: ', iterr(20)
if (iterr(21)>0) write(BATOUT,805) &
 & 'Level with missing temperatur: ', iterr(21)
if (iterr(22)>0) write(BATOUT,805) &
 & 'Level with missing geopot hgt: ', iterr(22)
if (iterr(23)>0) write(BATOUT,805) &
 & 'Profiles with confiden<=99.9%: ', iterr(23)
if (iterr(24)>0) write(BATOUT,805) &
 & 'Profiles marked as bad produc: ', iterr(24)
if (iterr(25)>0) write(BATOUT,805) &
 & 'Profiles with bad excess proc: ', iterr(25)
if (iterr(26)>0) write(BATOUT,805) &
 & 'Profiles with bad bend a proc: ', iterr(26)
if (iterr(27)>0) write(BATOUT,805) &
 & 'Profiles are bkground product: ', iterr(27)
if (iterr(28)>0) write(BATOUT,805) &
 & 'Levels failed QC2 b/c miss N : ', iterr(28)
if (iterr(29)>0) write(BATOUT,805) &
 & 'Levels failed QC3 b/c miss N : ', iterr(29)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GPSRO',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_gpsro  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_gpsro  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_gpsro  Pb lecture bus012 ',/)
804 format('WARNING: lecbufr_gpsro : ',A41,I8)
805 format('INFO   : lecbufr_gpsro : ',A41,I8)
806 format('ERROR  : lecbufr_gpsro : ',A70)

END SUBROUTINE bator_lbufr_gpsro


!========================================================================
!  ssmi      :  F. Guillaume 03/2007
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!========================================================================
 
SUBROUTINE bator_lbufr_ssmi(nomfic,kobs,kw)

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scn,num_sat, nulbufr
INTEGER(KIND=JPIM)                :: nbchannels, iterr(8)
INTEGER(KIND=JPIB)                :: kw0
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SSMI',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 7
iobs0 = kobs

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif

  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif

  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
            & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100

  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)

  if(LMFBUFR) then
      if (ktdlst(1) .ne. 001007) go to 100  ! controle du type de codage
  endif

  subset : do j=1,ksup(6)

! ----->> recuperation et test du Field Of View
    if (values((j-1)*kel+4) /= RABSI ) then
      select case (ksec1(3))
      case (254)
        i_fov = nint(values((j-1)*kel+4)) + 1     ! si centre est EUMETSAT
      case default
        i_fov = nint(values((j-1)*kel+4))
      end select
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! recuperation du scanline number
  if ( values((j-1)*kel+3) .eq. RABSI ) then
    iterr(8) = iterr(8) + 1
    cycle subset
  else
    i_scn = nint(values((j-1)*kel+3))
  endif

! selection des observations en FOV et SCANLINE
  if ((i_fov < SSMI_FOV_BEGI .or. i_fov > SSMI_FOV_END) .or. &
     &(mod(1+i_fov-SSMI_FOV_BEGI+SSMI_FOV_SAUT,SSMI_FOV_SAUT+1) /= 0) .or. &
     &(i_scn < SSMI_SCL_BEGI) .or. &
     &(mod(1+i_scn-SSMI_SCL_BEGI+SSMI_SCL_SAUT,SSMI_SCL_SAUT+1)/=0)) then
    iterr(2) = iterr(2) + 1
    cycle subset
  endif

! controle lat/lon
  vlat=values((j-1)*kel+11)
  vlon=values((j-1)*kel+12)
  if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
    iterr(3)=iterr(3)+1
    cycle subset
  endif

! ----->> recuperation et controle de la date
  if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+5:(j-1)*kel+10)) == 0) then
    call bator_verifdate(int(values((j-1)*kel+5:(j-1)*kel+10)),iret)
    if (iret /= 0) then
      iterr(4)=iterr(4)+1
      cycle subset
    endif
  else
    iterr(4) = iterr(4) + 1
    cycle subset
  endif

! controle du type de surface
  if (values((j-1)*kel+13) == RABSI .or. nint(values((j-1)*kel+13)) /= 5) then
     iterr(7)=iterr(7)+1
     cycle subset
  endif

! controle du SID
  if (values((j-1)*kel+1) /= RABSI) then
    select case (nint(values((j-1)*kel+1)))
    case (13)
       num_sat = 246
    case (14)
       num_sat = 247
    case (15)
       num_sat = 248
    case default
       iterr(5)=iterr(5)+1
       cycle subset
    end select
  else
    iterr(5)=iterr(5)+1
    cycle subset
  endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=210
    write(CLSID(kobs),'(5x,i3.3)') num_sat ! identite satellite
    ZENT(kobs,NCIDAT)=values((j-1)*kel+5)*10000+values((j-1)*kel+6)*100+values((j-1)*kel+7)
    ZENT(kobs,NCIETM)=values((j-1)*kel+8)*10000+values((j-1)*kel+9)*100+values((j-1)*kel+10)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCISTD)=ksec1(5)                  ! numero d'amendement
    ZENT(kobs,NCIRLN)=ktdlst(1)                 ! type de codage bufr

    ZENTSUP(kobs,1)= 6                          ! type de capteur
    ZENTSUP(kobs,2)= i_scn                      ! scan line
    ZENTSUP(kobs,3)= i_fov                      ! fov
    ZENTSUP(kobs,4)= nint(values((j-1)*kel+13)) ! type de surface
    ZENTSUP(kobs,5)= nint(values((j-1)*kel+14)) ! signification verticale

    kw0 = 0
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+14+jc) .NE. RABSI) then
        kw0=kw0 + 1
        ZWAGON((kw0+kw),1)=119
        ZWAGON((kw0+kw),2)= jc                               ! numero de canal
        ZWAGON((kw0+kw),4)=values((j-1)*kel+14+jc)           ! temperatures de brillance
        ZWAGON((kw0+kw),5)=2063
      endif
    enddo wagons

! il faut au moins un niveau correct pour valider l'observation
    if (kw0 == 0) then
      kobs = kobs - 1
      iterr(6)=iterr(6)+1
    else
      kw = kw + kw0
      ZENT(kobs,NCINLV)=kw0
    endif

  enddo subset

  go to 100

200 continue

call pbclose(nulbufr, iret)
write(BATOUT,*)
write(BATOUT,'(a39,i8)') '*** SSMI Nb d''obs selectionnees : ',kobs-iobs0
write(BATOUT,*)"Selection en Fov : 1/",SSMI_FOV_SAUT+1," et en Scanline : 1/",SSMI_SCL_SAUT+1
if(iterr(2)>0) write(BATOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a33,i8)') 'WARNING - Satid incorrect : ',iterr(5)
if(iterr(7)>0) write(BATOUT,'(a33,i8)') 'WARNING - type surf. <> 5 : ',iterr(7)
if(iterr(6)>0) write(BATOUT,'(a33,i8)') 'WARNING - Nbre levels = 0 : ',iterr(6)
if(iterr(8)>0) write(BATOUT,'(a33,i8)') 'WARNING - Fov/Scl errones : ',iterr(8)
IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SSMI',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_ssmi   Pb ouverture ',/)
802 format(/,'ERR : lecbufr_ssmi   Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_ssmi   Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_ssmi

!========================================================================
! ersuwi :  C. Payan
! arguments : kobs, kw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_ersuwi(nomfic,kobs,kw)

USE PARERSCA  ,ONLY : JPANT ,JPCELL
USE YOMCOCTP  ,ONLY : NSCATT ,NSCATTSQ ,NSCAT2SQ
USE YOMERSCA  ,ONLY : VALTT
USE YOMOBS    ,ONLY : LMKCMARPL

implicit none

INTEGER(KIND=JPIM),PARAMETER :: jptdlst(5)=(/312021,102002,011012,011011,021225/)
INTEGER(KIND=JPIM),PARAMETER :: jpmxbeam=JPANT ,jpmxwind=2 ,jpmxinvwind=2 
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: isatid ,nbwsol ,inc, nulbufr
INTEGER(KIND=JPIM) :: iret ,iword ,kel ,j ,j1 ,j2 ,jc ,jmxwind
INTEGER(KIND=JPIM) :: iterr(1), ilev, iflag, iobs0 ,ICELL(JPANT)
INTEGER(KIND=JPIB) :: iw0
INTEGER(KIND=JPIM) :: NULL
REAL(KIND=JPRB) :: vlat, vlon, zff, zdd, zu, zv ,zinc(jpmxbeam)
REAL(KIND=JPRB) :: ZVALTT(2,JPCELL) ,ZHOOK_HANDLE
LOGICAL         :: llmkcmarpl

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_ERSUWI',0,ZHOOK_HANDLE)

NULL=0
iterr(:)= 0 
nbwsol = 0  ! valeur min de solutions vents par defaut
iflag   = 15 ! flag qualite wagon (3 en 1) et (3 en 3)
iobs0   = kobs
llmkcmarpl=LMKCMARPL(NSCAT2SQ,NSCATTSQ) !ERS2

if(.not.llmkcmarpl) then
!***FIND CELL NUMBER AND CHECK CONSISTENCY (adaptation de iniersca + ers1if) 
! 5. THEORETICAL VALUES FOR INCIDENCE ANGLE (iniersca part)
     ZVALTT(1,1)=24.7000_JPRB
     ZVALTT(2,1)=17.9000_JPRB
     ZVALTT(1,2)=27.2000_JPRB
     ZVALTT(2,2)=19.8000_JPRB
     ZVALTT(1,3)=29.5000_JPRB
     ZVALTT(2,3)=21.7000_JPRB
     ZVALTT(1,4)=31.8000_JPRB
     ZVALTT(2,4)=23.500_JPRB
     ZVALTT(1,5)=34.0000_JPRB
     ZVALTT(2,5)=25.2000_JPRB
     ZVALTT(1,6)=36.1000_JPRB
     ZVALTT(2,6)=26.9000_JPRB
     ZVALTT(1,7)=38.1000_JPRB
     ZVALTT(2,7)=28.600_JPRB
     ZVALTT(1,8)=40.0000_JPRB
     ZVALTT(2,8)=30.3000_JPRB
     ZVALTT(1,9)=41.9000_JPRB
     ZVALTT(2,9)=31.8000_JPRB
     ZVALTT(1,10)=43.700_JPRB
     ZVALTT(2,10)=33.4000_JPRB
     ZVALTT(1,11)=45.4000_JPRB
     ZVALTT(2,11)=34.9000_JPRB
     ZVALTT(1,12)=47.0000_JPRB
     ZVALTT(2,12)=36.4000_JPRB
     ZVALTT(1,13)=48.6000_JPRB
     ZVALTT(2,13)=37.8000_JPRB
     ZVALTT(1,14)=50.1000_JPRB
     ZVALTT(2,14)=39.2000_JPRB
     ZVALTT(1,15)=51.5000_JPRB
     ZVALTT(2,15)=40.6000_JPRB
     ZVALTT(1,16)=52.9000_JPRB
     ZVALTT(2,16)=41.9000_JPRB
     ZVALTT(1,17)=54.3000_JPRB
     ZVALTT(2,17)=43.1000_JPRB
     ZVALTT(1,18)=55.5000_JPRB
     ZVALTT(2,18)=44.4000_JPRB
     ZVALTT(1,19)=56.8000_JPRB
     ZVALTT(2,19)=45.6000_JPRB
     DO j2=2,JPCELL
       VALTT(1,j2)=(ZVALTT(1,j2) + ZVALTT(1,j2-1))/2.0_JPRB
       VALTT(2,j2)=(ZVALTT(2,J2) +ZVALTT(2,j2-1))/2.0_JPRB
       VALTT(3,j2)=VALTT(1,j2)
     ENDDO
     VALTT(1,1) =(3._JPRB*ZVALTT(1,1)-ZVALTT(1,2))/2.0_JPRB
     VALTT(2,1) = (3._JPRB*ZVALTT(2,1)-ZVALTT(2,2))/2.0_JPRB
     VALTT(3,1) =VALTT(1,1)
     VALTT(1,JPCELL+1)=(3._JPRB*ZVALTT(1,JPCELL)-ZVALTT(1,JPCELL-1))/2.0_JPRB
     VALTT(2,JPCELL+1)=(3._JPRB*ZVALTT(2,JPCELL)-ZVALTT(2,JPCELL-1))/2.0_JPRB
     VALTT(3,JPCELL+1)=VALTT(1,JPCELL+1)
endif

! Read in bufr file 
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if (iret /= 0) go to 100 !VOIR iret non traite dans autre decod_bufr
  call bator_ctrltab(jptdlst,ktdlst,iret)
  if (iret /= 0) then
          iterr(1)=iterr(1)+1
          go to 100
  endif

  subset : do j=0,ksup(6)-1

! controle lat/lon
    vlat=values(j*kel+25)
    vlon=values(j*kel+26)
    if ((abs(vlat) > 90._jprb).or.(abs(vlon) > 180._jprb)) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif
! controle date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values(j*kel+19:j*kel+24)) == 0) then
      call bator_verifdate(int(values(j*kel+19:j*kel+24)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

    ICELL(:)=NABSO
    if(.not.llmkcmarpl) then
            !***FIND CELL NUMBER AND CHECK CONSISTENCY (adaptation de iniersca + ers1if) 
            ! ers1if part
            inc=5
            do j1=1,jpmxbeam  !attention indices pour etre coherent avec valtt  
               zinc(j1)=values(j*kel+27+((j1-1)*inc))
               do j2=1,JPCELL
                  IF(ZINC(j1) /= NULL.AND.ZINC(j1) >= VALTT(j1,j2)&
                   & .AND.ZINC(j1) < VALTT(j1,j2+1))ICELL(j1)=j2
               enddo
            enddo
            if(ICELL(1) /= ICELL(2).OR.ICELL(1) /= ICELL(3)&
             & .OR. ICELL(1) == NABSO.OR.ICELL(2) == NABSO &
             & .OR.ICELL(3) == NABSO) cycle subset  ! pas de consistance entre les angles incidents
    endif
    kobs=kobs+1
    ZENT(kobs,NCIOTP)=NSCATT
    ZENT(kobs,NCIRFL)=11111
    isatid=int(values(j*kel+1))                     ! ident (ERS1,ERS2)=(/1,2/)
    ZENT(kobs,NCIOCH)=values(j*kel+3)*1000+ksec1(7) ! code producteur (ESA=210) + ODB codetype == ERSUWI BUFR subtype
    write(CLSID(kobs),'(5x,i3.3)') isatid 
    ZENT(kobs,NCIDAT)=values(j*kel+19)*10000+values(j*kel+20)*100+values(j*kel+21)
    ZENT(kobs,NCIETM)=values(j*kel+22)*10000+values(j*kel+23)*100+values(j*kel+24)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)       ! type de codage bufr
    ZENTSUP(kobs,2)=values(j*kel+44)  ! ESA wind solution flag
    if (.not.llmkcmarpl) ZENTSUP(kobs,3)=ICELL(2)          ! cell number
    if (.not.llmkcmarpl) ZENTSUP(kobs,4)=values(j*kel+49)  ! flag pretraitement bdm
    ZENTSUP(kobs,5)=RABSI             ! nb amb vectors not informed

!ERS bodies ,in short:
!(uamb,vamb)=(125,124) ,sigma0=122 ,(ddESA,ffESA)=(111,112), (uESA,vESA)=(41,42)
!   if(llmkcmarpl), we need exactly 2*(125,124),3*122,(111,112),(41,42)
!   else 2*(125,124) for assimilation and in option(?) (41,42) for monitoring/assimilation
!Respect the order for a good screening run and some complete prints
    iw0=kw
    ilev=0
 
    nbwsol=max(nbwsol,jpmxwind)    ! number of vector ambiguities
    if (nbwsol >= 1 .or. llmkcmarpl) then
      if (llmkcmarpl) then ;jmxwind=jpmxinvwind ;else ;jmxwind=nbwsol ;endif
      inc=2
      wagons_ambwinds : do jc=0,jmxwind-1  ! on initialise les bodies des vents ambigus
        zu=RABSI ;zv=RABSI           ! reste a RABSI si llmkcmarpl ;initialisation dans screening
        if(.not.llmkcmarpl) then           ! on prend les vents du pretraitement bdm (CMOD4)
           zff=values(j*kel+45+(jc*inc))
           if(zff<0._jprb.or.zff>200._jprb) cycle wagons_ambwinds
           zdd=values(j*kel+46+(jc*inc))     ! dd en deg
           if(zdd<0._jprb.or.zdd>360._jprb) cycle wagons_ambwinds
           call uvcom(zdd,zff,zu,zv)
        endif
        kw=kw+1 ; ilev=ilev+2
        ZWAGON(kw,1)=125
        ZWAGON(kw,4)=zu
        if(zu/=RABSI) ZWAGON(kw,5)=iflag
        kw=kw+1
        ZWAGON(kw,1)=124
        ZWAGON(kw,4)=zv
        if(zv/=RABSI) ZWAGON(kw,5)=iflag
      enddo wagons_ambwinds
    endif 

    if(llmkcmarpl) then
      inc=5
      wagons_sigma0s : do jc=0,jpmxbeam-1
        kw=kw+1 ; ilev=ilev+1
        ZWAGON(kw,1)=122
        ZWAGON(kw,3)=values(j*kel+31+(jc*inc))   ! missing packet counter
        ZWAGON(kw,4)=values(j*kel+29+(jc*inc))   ! backscatter value (dB)
        ZWAGON(kw,5)=iflag
        ZWAGON(kw,6)=values(j*kel+28+(jc*inc))   ! angle azimuth (deg)
        ZWAGON(kw,7)=values(j*kel+27+(jc*inc))   ! angle incidence (deg)
        ZWAGON(kw,8)=values(j*kel+30+(jc*inc))   ! noise value
      enddo wagons_sigma0s
    endif

    inc=4
    wagons_prodsol : do jc=0,0  ! solution producteur (dd,ff) + (u,v)
      zu=RABSI; zv=RABSI
      zff=values(j*kel+42)
      zdd=values(j*kel+43)     ! dd (deg)
      if(.not.llmkcmarpl) then
        if(zff<0.or.zff>200) cycle wagons_prodsol
        if(zdd<0.or.zdd>360) cycle wagons_prodsol
        call uvcom(zdd,zff,zu,zv) 
        zdd=zdd*RADIANS                 ! if not lmkcmrarpl deg--->rad
      endif
      kw=kw+1 ; ilev=ilev+2
      ZWAGON(kw,1)=111
      ZWAGON(kw,4)=zdd                  ! direction (deg|rad) vent solution producteur
      if(zdd/=RABSI) ZWAGON(kw,5)=iflag
      kw=kw+1
      ZWAGON(kw,1)=112
      ZWAGON(kw,4)=zff                           ! force vent solution producteur
      if(zff/=RABSI) ZWAGON(kw,5)=iflag
      kw=kw+1 ; ilev=ilev+2
      ZWAGON(kw,1)=41
      ZWAGON(kw,4)=zu                            ! composante u solution producteur
      if(zu/=RABSI) ZWAGON(kw,5)=iflag
      kw=kw+1
      ZWAGON(kw,1)=42
      ZWAGON(kw,4)=zv                            ! composante v solution producteur
      if(zv/=RABSI) ZWAGON(kw,5)=iflag
    enddo wagons_prodsol

    if( ilev == 0 ) then
      iterr(1)=iterr(1)+1 
      kobs=kobs-1 ; kw=iw0
    else     
      ZENT(kobs,NCINLV)=ilev
    endif

  enddo subset

  go to 100 

200 continue
if(kobs-iobs0 == 0) then
  write(BATOUT,*) 'WARNING - ERSUWI format pas de donnees'
else
  write(BATOUT,*); write(NULOUT,*) '*** ERSUWI format Nb d''obs selectionnees :',kobs-iobs0
endif
if(iterr(1)>0) write(BATOUT,'(a35,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_ERSUWI',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_ersuwi  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_ersuwi  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_ersuwi  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_ersuwi

!========================================================================
! ascat :  C. Payan
! arguments : kobs, kw = derniere obs et dernier wagon remplis
!
! forcage prod et llmkcmarpl:
!     - prod=Eumetsat (L1 Ascat) ---> llmkcmarpl=.T.
!     - prod=KNMI (L2 Ascat) et llmkcmarpl=.T. ---> prod=LFPW
!========================================================================

SUBROUTINE bator_lbufr_ascat(nomfic,kobs,kw)

USE PARERSCA  ,ONLY : JPANT    ,JPACELL ,JPACELL_HR
USE YOMCOCTP  ,ONLY : NSCATT ,NSCATTSQ &
                    &,NSCAT2 ,NSCAT2SQ ,NSCAT3 ,NSCAT3SQ
USE YOMERSCA  ,ONLY : SIGMAX ,XLFRMAX ,ASCAT_RESOL                    
USE YOMOBS    ,ONLY : LMKCMARPL

implicit none

INTEGER(KIND=JPIM),PARAMETER :: jptdlst(1)=(/312061/)
INTEGER(KIND=JPIM),PARAMETER :: jpmxbeam=JPANT ,jpmxwind=2 ,jpmxinvwind=2 ,jpmxwbodies=144 
REAL(KIND=JPRB),PARAMETER    :: ppdpi=180._jprb

CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw

INTEGER(KIND=JPIM) :: isatid ,kflag ,nbwsolbufr ,nbwsol ,icellmx
INTEGER(KIND=JPIM) :: inc ,inbwbodies ,inbidx ,idxprob ,idxopp
INTEGER(KIND=JPIM) :: iret, iword, kel, j ,jj ,jc ,jdx ,jmxwind, nulbufr
INTEGER(KIND=JPIM) :: iterr(4), ilev, iflag, iobs0, iprod, icodmes, icell
INTEGER(KIND=JPIB) :: iw0
INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE :: idxord ,idxvalid

REAL(KIND=JPRB) :: vlat, vlon, zff, zdd, zwmle, zu, zv ,zdirprob ,zdif ,zdifmx
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL         :: llmkcmarpl, llfirst

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_ASCAT',0,ZHOOK_HANDLE)

iterr(:)= 0 
nbwsol = 0  ! valeur min de solutions vents par defaut, info actualisee par jpmxwind versus bufr 
inbwbodies = 0 ! idem, init nb bodies vent bufr
iflag   = 15 ! flag qualite wagon (3 en 1) et (3 en 3)
iobs0   = kobs
llmkcmarpl=.false.

! Read in bufr file 
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if (iret /= 0) go to 100 !VOIR iret non traite dans autre decod_bufr
  call bator_ctrltab(jptdlst,ktdlst,iret)
  if (iret /= 0) then
          iterr(1)=iterr(1)+1
          go to 100
  endif

  subset : do j=0,ksup(6)-1

! controle lat/lon
    vlat=values(j*kel+13)
    vlon=values(j*kel+14)
    if ((abs(vlat) > 90._jprb).or.(abs(vlon) > 180._jprb)) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif
! controle date
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values(j*kel+7:j*kel+12)) == 0) then
      call bator_verifdate(int(values(j*kel+7:j*kel+12)),iret)
      if (iret /= 0) then
        iterr(1)=iterr(1)+1 
        cycle subset
      endif
    else
      iterr(1) = iterr(1) + 1
      cycle subset
    endif

! controle cell resolution
    if (values(j*kel+15) /= ASCAT_RESOL) then
      iterr(2)=iterr(2)+1 
      cycle subset
    endif
! controle icell integer et 1<= icell <=icellmx(42|82)
    icell=NABSO
    icellmx=0
    if (ASCAT_RESOL==25000._jprb) icellmx=JPACELL
    if (ASCAT_RESOL==12500._jprb) icellmx=JPACELL_HR
    if (int(values(j*kel+17),JPIM) == values(j*kel+17) ) icell=int(values(j*kel+17),JPIM)
    if (icell==NABSO .or. icell<1 .or. icell>icellmx ) then
      if(icellmx==0) then ;iterr(1)=iterr(1)+1 ;else ;iterr(3)=iterr(3)+1 ;endif
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=NSCATT
    ZENT(kobs,NCIRFL)=11111
    iprod =values(j*kel+1)                ! producteurs (Eumetsat|KNMI)=(254|99)
    isatid=int(values(j*kel+4))           ! ident (ERS|METOP-A)=(2|4)
    write(CLSID(kobs),'(5x,i3.3)') isatid 
    if (isatid==2) then                   
            icodmes=NSCAT2                !ERS      
            llmkcmarpl=LMKCMARPL(NSCAT2SQ,NSCATTSQ)
    else
            icodmes=NSCAT3                !ASCAT sur Metop
            llmkcmarpl=LMKCMARPL(NSCAT3SQ,NSCATTSQ)
    endif
    if (iprod==254) llmkcmarpl=.true.     !producteur Eumetsat (vent a inverser dans screening)
    if (llmkcmarpl .and. iprod==99) iprod=85 !inversion vent partir flux KNMI, producteur MF
    ZENT(kobs,NCIOCH)=iprod*1000+icodmes  !ASCAT sur Metop
    ZENT(kobs,NCIDAT)=values(j*kel+7)*10000+values(j*kel+8)*100+values(j*kel+9)
    ZENT(kobs,NCIETM)=values(j*kel+10)*10000+values(j*kel+11)*100+values(j*kel+12)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1)       ! type de codage bufr
    ZENTSUP(kobs,3)=values(j*kel+17)  ! cell number

    if (.not.llmkcmarpl) then         ! partie vent KNMI
      ZENTSUP(kobs,2)=values(j*kel+89)                               ! wind vector cell quality flag
      if (int(values(j*kel+90),JPIM) == values(j*kel+90) ) then      ! value is an integer
        nbwsolbufr=int(values(j*kel+90),JPIM)
        nbwsol=max(nbwsol,min(jpmxwind,nbwsolbufr))  ! nb amb vectors we keep
        ZENTSUP(kobs,5)=nbwsol 
      endif
      if (int(values(j*kel+92),JPIM) == values(j*kel+92) ) then      ! value is an integer
        inbwbodies=max(inbwbodies,min(jpmxwbodies,int(values(j*kel+92),JPIM))) ! nb bodies vent bufr (entre 1 et 144 !)
      endif
!Flag maison pour scaqc (adaptation de iniersca + ascatif)
!    OUTPUT:  KFLAG         FLAG ( 32 BIT; USE BIT 0-12 )                             
!                           BIT 0        : NO WIND SOLUTION
!                           BIT I+  JPANT: MISSING VALUE FOR ANTENNA I 
!                           BIT I+1*JPANT: LAND FRACTION EXCEEDED 
!                           BIT I+2*JPANT: KP QUALITY LOW
!                           BIT I+3*JPANT: SIGMA0  UNUSABLE
      inc=14
      kflag=0_jpim                    ! init flag de production "home-made" prodflag 
      SIGMAX=20._jprb
      XLFRMAX=0._jprb
      prodflag : do jc=0,jpmxbeam-1
        if ( values(j*kel+24+(jc*inc))==RABSI &  ! backscatter value (dB) 
        &.or.values(j*kel+25+(jc*inc))==RABSI &  ! Kp noise value (%)
        &.or.values(j*kel+24+(jc*inc))>SIGMAX &  ! backscatter value limit
        &.or.values(j*kel+22+(jc*inc))==RABSI &  ! angle incidence (deg)
        &.or.values(j*kel+23+(jc*inc))==RABSI &  ! angle azimuth (deg)
        &.or.values(j*kel+34+(jc*inc))>XLFRMAX)& ! land fraction limit
        &  kflag=IBSET(kflag,jc)
      enddo prodflag
      ZENTSUP(kobs,4)=kflag                      ! prodflag
    endif

!ASCAT bodies, in short:
!(uamb,vamb)=(125,124) ,sigma0=122 ,soil_moisture=179
!   if(llmkcmarpl), we need exactly 2*(125,124),3*122,1*179
!   else 2*(125,124) for assimilation ,3*122 for QC ,to define 179 (if we use soil_moisture)
    iw0=kw
    ilev=0

    if ( (nbwsol >= 1 .and. inbwbodies >= nbwsol) .or. llmkcmarpl) then
      if (llmkcmarpl) then ;jmxwind=jpmxinvwind ;else ;jmxwind=nbwsol ;endif      
      if (jmxwind>=2) then ;allocate(idxord(0:jmxwind-1)) ;else ;allocate(idxord(0)) ;endif
      inc=4
      if (inbwbodies>2 .and. .not.llmkcmarpl) then 
      !si nb body vent>2 dans bufr, on cherche le + probable, l'oppose puis le reste (si jpmxwind>2)
        allocate(idxvalid(0:inbwbodies-1))
        idxvalid(:)=NABSO
        inbidx =0
        wagons_mostprob : do jc=0,inbwbodies-1
          zwmle=values(j*kel+96+(jc*inc))        ! likelihood
          if(zwmle==RABSI) cycle wagons_mostprob 
          zdd  =values(j*kel+94+(jc*inc))        ! dd en deg
          if(zdd<0._jprb.or.zdd>360._jprb) cycle wagons_mostprob
          if(inbidx==0) idxprob=jc
          idxvalid(inbidx)=jc
          if(zwmle>values(j*kel+96+(idxprob*inc))) idxprob=jc
          inbidx=inbidx+1                        ! nbre de (likelihood,dd) valides
        enddo wagons_mostprob
        if (inbidx/=nbwsolbufr) then             ! incoherence nbvent/info(likelihood,dd)
          write(BATOUT,804) ;STOP 1           
        endif
        idxord(0)=idxprob                        ! vent le + probable
        if (jmxwind>=2) then                     ! recherche sol dd oppose
          zdirprob=values(j*kel+94+(idxord(0)*inc))
          zdifmx=0._jprb
          wagons_mostopp : do jc=0,inbidx-1
            zdd =values(j*kel+94+(idxvalid(jc)*inc)) ! dd en deg
            zdif=ppdpi - abs( ppdpi - abs( zdirprob - zdd ) )
            if(zdif>zdifmx) then
                zdifmx=zdif
                idxopp=idxvalid(jc)
            endif
          enddo wagons_mostopp
          idxord(1)=idxopp                       ! vent opp au + probable
        endif
        jdx=2
        do while (jdx<=jmxwind)
          llfirst=.true.
          wagons_fillidx : do jc=0,inbidx-1
              do jj=0,jdx-1
                if(idxvalid(jc)==idxord(jj)) cycle wagons_fillidx
              enddo
              zwmle=values(j*kel+96+(idxvalid(jc)*inc)) ! likelihood
              if (llfirst) then
                idxprob=idxvalid(jc)
                llfirst=.false.
              endif
              if (zwmle>values(j*kel+96+(idxprob*inc))) idxprob=idxvalid(jc)
          enddo wagons_fillidx
          idxord(jdx)=idxprob                    ! vent de - en - probable
          jdx=jdx+1
        enddo
      else
      !au plus 2 vents        
        idxord(0)=0
        if (size(idxord)>1) idxord(1)=1
      endif
      wagons_ambwinds : do jc=0,jmxwind-1 ! on initialise les bodies pour inv vent ds screening
        zu=RABSI ;zv=RABSI           ! reste a RABSI si llmkcmarpl ;initialisation dans screening
        if(.not.llmkcmarpl) then     ! on prend les vents producteur (KNMI)
           zff=values(j*kel+93+(idxord(jc)*inc))
           if(zff<0._jprb.or.zff>50._jprb) cycle wagons_ambwinds
           zdd=values(j*kel+94+(idxord(jc)*inc))     ! dd en deg
           if(zdd<0._jprb.or.zdd>360._jprb) cycle wagons_ambwinds
           call uvcom(zdd,zff,zu,zv)
        endif
        kw=kw+1 ; ilev=ilev+2
        ZWAGON(kw,1)=125
        if (zu/=RABSI) ZWAGON(kw,2)=values(j*kel+96+(idxord(jc)*inc)) ! likelihood producteur
        ZWAGON(kw,4)=zu                        ! vent zonal                 
        if (zu/=RABSI) ZWAGON(kw,5)=iflag
        kw=kw+1
        ZWAGON(kw,1)=124
        if (zv/=RABSI) ZWAGON(kw,2)=values(j*kel+96+(idxord(jc)*inc)) ! likelihood producteur 
        ZWAGON(kw,4)=zv                        ! vent meridien              
        if (zv/=RABSI) ZWAGON(kw,5)=iflag
      enddo wagons_ambwinds
      if (allocated(idxord)) deallocate(idxord)
      if (allocated(idxvalid)) deallocate(idxvalid)
    endif

    if(llmkcmarpl) then
      inc=14
      wagons_sigma0s : do jc=0,jpmxbeam-1
        kw=kw+1 ; ilev=ilev+1
        ZWAGON(kw,1)=122
        ZWAGON(kw,4)=values(j*kel+24+(jc*inc))     ! backscatter value (dB)
        ZWAGON(kw,5)=iflag
        ZWAGON(kw,6)=values(j*kel+23+(jc*inc))     ! angle azimuth (deg)
        ZWAGON(kw,7)=values(j*kel+22+(jc*inc))     ! angle incidence (deg)
        ZWAGON(kw,8)=values(j*kel+25+(jc*inc))     ! Kp noise value (%)
        ZWAGON(kw,9)=values(j*kel+26+(jc*inc))     ! Kp estimate quality flag
        ZWAGON(kw,10)=values(j*kel+27+(jc*inc))    ! sigma0 usability flag
        ZWAGON(kw,11)=values(j*kel+34+(jc*inc))    ! land fraction 
      enddo wagons_sigma0s
    endif

!wagon normalized soil moisture
    if (llmkcmarpl .or. values(j*kel+65)/=RABSI) then
      kw=kw+1 ; ilev=ilev+1
      ZWAGON(kw,1)=179
      ZWAGON(kw,4)=values(j*kel+65)            ! normalized soil moisture (%)
      ZWAGON(kw,5)=iflag
      ZWAGON(kw,12)=values(j*kel+66)           ! soilmoisture std
!     ZWAGON(kw,??)=values(j*kel+73)           ! sigma0 sm (wet backscatter)
      ZWAGON(kw,13)=values(j*kel+76)           ! sm correction flag
      ZWAGON(kw,14)=values(j*kel+77)           ! sm processing flag
    endif
!end wagon 

    if( ilev == 0 ) then
      iterr(4)=iterr(4)+1 
      ZENT(kobs,:)=RABSI ;ZENTSUP(kobs,:)=RABSI
      kobs=kobs-1 ; kw=iw0
    else     
      ZENT(kobs,NCINLV)=ilev
    endif

  enddo subset

  go to 100 

200 continue
if(kobs-iobs0 == 0) then
  write(BATOUT,*) 'WARNING - ASCAT format pas de donnees'
else
  write(BATOUT,*); write(NULOUT,*) '*** ASCAT format Nb d''obs selectionnees :',kobs-iobs0
endif
if(iterr(1)>0) write(BATOUT,'(a35,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(2)>0) write(BATOUT,'(a26,f6.0,a3,i8)') &
                              &'*** ASCAT cells resol /= ',ASCAT_RESOL,' : ',iterr(2)
if(iterr(3)>0) write(BATOUT,'(a35,i8)') 'WARNING - Cell index out range : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a43,i8)') 'WARNING - Locos sans Wagons (rejetees) : ',iterr(4)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_ASCAT',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_ascat  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_ascat  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_ascat  Pb lecture bus012 ',/)
804 format(/,'ERR : lecbufr_ascat  Pb coherence nb vent/infos (likelihood,dd) ',/)

END SUBROUTINE bator_lbufr_ascat

!========================================================================
!  radar     :  F. Guillaume 09/2006
!               T. Montmerle 02/2007
!   reecrit  05/2007 : D. Puech 
!   correctif 07/2007 : F.Guillaume
!   correctif 10/2007 : F.Guillaume prise en compte des nouvelles tables DSO
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!     02/2008 : C. Faccani  Ajout de l'azimuth dans dans ztwag
!=============================================================

SUBROUTINE bator_lbufr_radar(nomfic,kobs,kw,kfic)

USE YOMCST, ONLY : RPI, RA

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, i, j, nb_obs, nb_elev, nulbufr
INTEGER(KIND=JPIM)                :: i_elev,ifreq, i0, i1, ilw, kobs0
INTEGER(KIND=JPIB)                :: kw0, nbw, iw
INTEGER(KIND=JPIM)                :: i_indic, il_date, il_heure, il_heure_elev
INTEGER(KIND=JPIM)                :: iterr(6),ioffset1,ioffset2,ioffset3
INTEGER(KIND=JPIM)                :: dimhpix, hauteursta, hauteurant, iobs, ioff
INTEGER(KIND=JPIM)                :: nx, ny, no_col, no_raw, jlev, jpac, inlv, nblev
LOGICAL                           :: empty    ! .FALSE. = doppler radar --> wind available
REAL(KIND=JPRB)                   :: vlat0, vlon0, vt ,vf, zlat, zlon, rae, zdoppler
REAL(KIND=JPRB)                   :: zdistX, zdistY, zalpha, zalt
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
REAL(KIND=JPRB), allocatable :: ztent(:,:),ztwag(:,:),xelev(:),zdist(:)
REAL(KIND=JPRB), allocatable :: zazim(:)    ! claudia 20/11/07

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_RADAR',0,ZHOOK_HANDLE)
write(BATOUT,*) "====>> BATOR_LBUFR_RADAR"

ifreq = 5                                      ! 1 profil/ifreq copie dans les bases
iterr(:) = 0
i_elev   = 0                                   ! compteur d'elevation
rae=RA*4./3.

! Read in bufr file
!-----------------
iret=0

call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(BATOUT,801); STOP 1
endif

nb_obs=TREF_FICOBS(kfic)%coobs
nb_elev=TREF_FICOBS(kfic)%nbsubset
ilw=TREF_FICOBS(kfic)%ilwag
nbw=TREF_FICOBS(kfic)%nbwag

allocate ( ztent(nb_obs,NCILET) )
allocate ( ztwag(nbw,ilw) )
allocate ( xelev(nb_elev) )
allocate ( zdist(nb_obs) )
allocate ( zazim(nb_obs) )
ztent(:,:)=RABSO ; ztent(:,NCINLV)=0 
ztwag(:,:)=RABSO ; xelev(:) = RABSO
zazim(:)=RABSO

100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if (iret == -1) go to 200
  if(iret < -1) then
    write(BATOUT,802); STOP 1
  endif

  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if (iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if (ksup(6) /= 1) then  ! test == 0 
    iterr(1)=iterr(1)+1
    go to 100
  endif
  kel=jwork/ksup(6)
  if (kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
      if (ktdlst(6) .ne. 002205) go to 100      ! controle du type de codage
  endif

  ioffset1 = 60 + nint(values(60)) * 3
  if (ksec1(8) >= 12) then
    ioffset2 = ioffset1 + 24 + nint(values(ioffset1+24)) * 1
  else
    ioffset2 = ioffset1 + 26 + nint(values(ioffset1+26)) * 1
  endif
  ioffset3 = ioffset2 + 10 + nint(values(ioffset2+10)) * 3

  ! get if this is a Doppler radar or not
  ! -------------------------------------

  if (ksec1(8) >= 12) then
    zdoppler = values(ioffset1+23)
  else
    zdoppler = values(ioffset1+24)
  endif
  if (zdoppler == RABSI) goto 100
  if (i_elev == 0) then
    i_indic=floor(values(10))*1000+floor(values(11))! recomposition de l'indicatif
    select case (nint(zdoppler))
    case(1)
      write(BATOUT,*) '++++++++++++++++++++++++++++++++++++++++'
      write(BATOUT,*) '====>>   ',i_indic,' :     DOPPLER RADAR'
      write(BATOUT,*) ' '
    case(0)
      write(BATOUT,*) '++++++++++++++++++++++++++++++++++++++++'
      write(BATOUT,*) '====>>   ',i_indic,' :     NOT A DOPPLER RADAR !!!'
      write(BATOUT,*) ' '
    case default
      write(BATOUT,*) '++++++++++++++++++++++++++++++++++++++++'
      write(BATOUT,*) ' RADAR TYPE ', nint(zdoppler), ' UNKNOWN. SKIPPING ELEV.'
      write(BATOUT,*) ' '
      goto 100
    end select
  endif

! reject elevation larger than 80 deg or negative
! -----------------------------------------------
  if (values(ioffset2+11) > 80. .or. values(ioffset2+11) < 0.) goto 100

  i_elev=i_elev+1

! Check for multiple defined elevations.
  do i = 1, i_elev - 1
     if ( values(ioffset2+11) == xelev(i) ) then
       i_elev = i_elev - 1
       write(BATOUT,*) '*** ELEVATION ',xelev(i),' already processed. Go to the next one'
       goto 100
     endif
  enddo
  xelev(i_elev)=values(ioffset2+11)

! check for the elevation date
  if (count((/RABSI,RABSI/) .eq. values(ioffset2+12:ioffset2+13)) > 0) then
    iterr(4)=iterr(4)+1
    i_elev = i_elev-1
    go to 100
  endif

  if (i_elev == 1) then
    i_indic=floor(values(10))*1000+floor(values(11))! recomposition de l'indicatif
    dimhpix = floor(values(ioffset1+1)) 
    hauteursta = floor(values(18))
    hauteurant = floor(values(19))
    nx = floor(values(ioffset1+3))
    ny = floor(values(ioffset1+4))
    vlat0 = values(12)
    vlon0 = values(13)
    if ((abs(vlat0) > 90.).or.(abs(vlon0) > 180.)) then
      iterr(3)=iterr(3)+1
      i_elev = i_elev-1
      go to 100
    endif

! Controle et recuperation de la date generale de l'osbervation
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values(4:9)) == 0) then
      call bator_verifdate(int(values(4:9)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4)+1
        i_elev = i_elev-1
        go to 100
      endif
    else
      iterr(4)=iterr(4) + 1
      i_elev = i_elev-1
      goto 100
    endif

    il_date  = int(values(4))*10000+int(values(5))*100+int(values(6))
    il_heure = int(values(7))*10000+int(values(8))*100+int(values(9))

    JPXRADS = JPXRADS + 1   ! pas d'unicite - voir bator_saisieradsta
    TREF_RADAR(JPXRADS)%ident = i_indic
    write(TREF_RADAR(JPXRADS)%type,'(3x,i5.5)') floor(values(14))
    TREF_RADAR(JPXRADS)%lat       = vlat0
    TREF_RADAR(JPXRADS)%lon       = vlon0
    TREF_RADAR(JPXRADS)%stalt     = hauteursta
    TREF_RADAR(JPXRADS)%antenht   = hauteurant
    TREF_RADAR(JPXRADS)%beamwidth = values(23)
    TREF_RADAR(JPXRADS)%frequency = values(32)
  endif

  il_heure_elev = int(values(7))*10000+int(values(ioffset2+12))*100+int(values(ioffset2+13))

  write(BATOUT,*) '  '
  write(BATOUT,*) '**** ELEVATION :  ', values(ioffset2+11)

  iobs=0 ; iw=0
  ioff=ioffset3+2 

  do jpac=1,int(values(ioffset3+1)) 
  nblev=int(values(ioffset3+2)) 
  do jlev=1,nblev
    iobs=iobs+1 ; inlv=0
    if (i_elev == 1) then
      no_col = modulo((iobs-1),nx)+1                                   ! numero de colonne
      no_raw = ((iobs-1) - no_col + 1)/nx+1                            ! numero de rangee
      zdistX = dimhpix * (no_col + 0.5 - (0.5 * nx))                    ! distance sur X en m
      zdistY = dimhpix * (no_raw + 0.5 - (0.5 * nx))                    ! distance sur Y en m
      zdist(iobs) = zdistX**2 + zdistY**2
      zalt = RA + sqrt(zdist(iobs)) * values(ioffset2+11) * RADIANS + zdist(iobs)/2./rae ! alt. du centre Terre
      zalpha = acos((RA**2 + zalt**2 - zdist(iobs)) / (2. * RA * zalt)) ! angle vis. du centre Terre
      zlat = 180./RPI * asin(sin(vlat0 * RADIANS) * cos(zalpha) - &
        & cos(vlat0 * RADIANS) * sin(zalpha) * zdistY / sqrt(zdist(iobs)))
      zlon = vlon0  + 180./RPI * asin((sin(zalpha) * &
        & (zdistX / sqrt(zdist(iobs)))) / cos(zlat * RADIANS))

      ztent(iobs,NCILAT)= zlat          ! latitude du point (calcule 1 fois)
      ztent(iobs,NCILON)= zlon          ! longitude du point (calcule 1 fois)
      ztent(iobs,NCIOTP)= 13
      ztent(iobs,NCIRFL)= 11111
      ztent(iobs,NCIOCH)= 2
      ztent(iobs,NCIALT)= hauteursta    ! hauteur station
      ztent(iobs,NCIDAT)= il_date       ! date observation
      ztent(iobs,NCIETM)= il_heure      ! heure observation
      ztent(iobs,NCIRLN)= ktdlst(1)     ! type de codage bufr

      IF (zdist(iobs) > 0. ) THEN
          IF((zlat-vlat0) >= 0.) zazim(iobs)=ASIN(zdistX/sqrt(zdist(iobs)))
          IF((zlat-vlat0) < 0.)  zazim(iobs)=RPI-ASIN(zdistX/sqrt(zdist(iobs)))
          IF(zazim(iobs)  < 0.) zazim(iobs)=zazim(iobs)+2.*RPI
          IF(zazim(iobs)  >= 2.*RPI ) zazim(iobs)=zazim(iobs)-2.*RPI
      ENDIF

      i0=3 * (nb_elev * (iobs-1)) + 1
      i1=3 * nb_elev * iobs
      ztwag(i0:i1,5) = zazim(iobs)*180./RPI ! azimuth in deg
      ztwag(i0:i1,9) = sqrt(zdist(iobs))    ! distance horizontale du point
      ztwag(i0:i1,10)= values(21)           ! polarisation
      ztwag(i0:i1,11)= values(ioffset1+21)  ! anaprop
    else
      zalt = RA + sqrt(zdist(iobs)) * values(ioffset2+11) * RADIANS + zdist(iobs)/2./rae ! alt. du centre Terre
    endif

! reflectivite
    vt=values(ioff+1+(jlev-1)*3) 
    vf=values(ioff+2+(jlev-1)*3) 
    iw=3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
    if (((vt >= 9.5).and.(vt < 100.)).and.((vf < 1.).or.(vf > 5.))) then
      ztwag(iw,4) = vt - 9.5
      inlv=inlv+1
    endif
    ztwag(iw,8) = vf
    ztwag(iw,1) = 192
    ztwag(iw,2) = values(ioffset2+11)                  ! elevation du point
    ztwag(iw,3) = zalt - RA + hauteursta + hauteurant  ! hauteur pixel
    ztwag(iw,12)= il_heure_elev                        ! heure pour l'elevation
! adding of relative humidity wagon ewb for each reflectivity wagon
    if (((vt >= 9.5).and.(vt < 100.)).and.((vf < 1.).or.(vf > 5.))) then
       iw=3 * ((i_elev-1) + nb_elev * (iobs-1)) + 2
       ztwag(iw,4) = 0.
       ztwag(iw,1) = 29
       ztwag(iw,3) = 100000
       ztwag(iw,8) = vf
       ztwag(iw,2) = values(ioffset2+11)                  ! elevation du point
       ztwag(iw,12)= il_heure_elev                        ! heure pour l'elevation
       inlv = inlv + 1
    endif
! Vitesse Doppler
    vt=values(ioff+3+(jlev-1)*3) 
    iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 3
    if (nint(zdoppler) == 1 .and. ((vt >= 14.) .and. (vt <= 185.)) .and. &
     & ((vf < 1.) .or. (vf > 5.)) .and. (sqrt(zdist(iobs))<150000.)) then
      ztwag(iw,4) = vt * 0.7 - 69.65
      inlv=inlv+1
    endif
    ztwag(iw,8) = vf
    ztwag(iw,1) = 195
    ztwag(iw,2) = values(ioffset2+11)                  ! elevation du point
    ztwag(iw,3) = zalt - RA + hauteursta + hauteurant  ! hauteur pixel
    ztwag(iw,12)= il_heure_elev                        ! heure pour l'elevation

    ztent(iobs,NCINLV)=ztent(iobs,NCINLV)+inlv

  enddo
  ioff=ioff+nblev*3+1
  enddo

!* Filtrage des vitesses radiales par elevation si radar Doppler seulement
!-------------------------------------------------------------------------
  if (nint(zdoppler) == 1 ) then
    call bator_radar_wind_cleaner('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,nx,ny,.TRUE.,empty) ! initialiser empty
    if (.not.empty) then
      call bator_filter_radar('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,nx,ny)
      call bator_radar_wind_cleaner('DOPW',ztent,ztwag,nbw,ilw,i_elev,nb_elev,nx,ny,.FALSE.,empty)
    else
      write(BATOUT,*) 'Wind data not avalaible. ELEVATION REJECTED'
    endif
  endif

!* Sous echantillonnage des donnees radar
!----------------------------------------
   do i=1,nx
   do j=1,ny
     iobs=i + (j-1)*nx
     if ((mod(j,ifreq) /= 0).or.(mod(i,ifreq) /= 0)) ztent(iobs,NCINLV) = 0
   enddo
   enddo

go to 100  ! Next elevation
200 continue

!* Compactage
!-------------
kobs0 = kobs; kw0=kw
do i= 1, nb_obs
   if ( ztent(i,NCINLV) > 0) then
     kobs=kobs+1
     ZENT(kobs,:) = ztent(i,:)
     write(CLSID(kobs),'(3x,i5.5)') i_indic ! idicatif WMO

     inlv = 0
     do j=1,nb_elev*3
       iw = (j-1)+3*(nb_elev*(i-1))+1
       if ( ztwag(iw,4) /= RABSO ) then
         kw=kw+1
         ZWAGON(kw,:) = ztwag(iw,:)
         inlv = inlv+1
       endif
     enddo
     if (ztent(i,NCINLV) /= inlv) &
     &  WRITE(BATOUT,*) "!!!!!! iobs:",i," NCINLV:",ztent(i,NCINLV)," inb:",inlv
  endif
enddo
! decompte final des obs et des wagons

write(BATOUT,*) " "
write(BATOUT,*) "-  DECOMPTE FINAL:"
write(BATOUT,*) "nb_obs/elevation       = ",nb_obs
write(BATOUT,*) "nombre de wagons       = ",kw - kw0
write(BATOUT,*) "nombre de wagons total = ",kw
write(BATOUT,*) "nbre d'obs             = ",kobs-kobs0
write(BATOUT,*) "nbre d'obs total       = ",kobs
write(BATOUT,*) "nbre de radars total   = ",JPXRADS

call pbclose(nulbufr, iret)
if (allocated(ztent)) deallocate (ztent)
if (allocated(ztwag)) deallocate (ztwag)

write(BATOUT,*)
if(iterr(2)>0) write(BATOUT,'(a34,i8,"\n")') 'nombre pixels non conforme : ',iterr(2)
if(iterr(1)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_RADAR',1,ZHOOK_HANDLE)

RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_radar  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_radar  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_radar  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_radar

!========================================================================
!  iasi :  V. Guidard (after bator_lbufr_airs from D. Puech)
!  arguments : kobs, kw = derniere obs et dernier wagon remplis
! Guidard. Modified on 26/02/2008. Fix out of range data
! Guidard. Modified on 04/03/2008. Fix sensor id
!  Modified by Randriamampianina to handle full IASI
!             spectra and choose only few of them.
!
!========================================================================

SUBROUTINE bator_lbufr_iasi(nomfic,kobs,kw)

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, isaut, iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(8), nulbufr
INTEGER(KIND=JPIB) :: iw0
INTEGER(KIND=JPIM) :: ifov, iscn, icurfov,icurscanline
REAL(KIND=JPRB) :: cover, vlat, vlon
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! PLANCK
! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
REAL(KIND=JPRB), PARAMETER         :: plcon1 = 1.1910659E-10_JPRB
! second plank constant K/cm^-1
REAL(Kind=jprb), PARAMETER         :: plcon2 = 1.438833_JPRB
!
!========================================
INTEGER(KIND=JPIM), PARAMETER :: MaxChans=8461
!========================================
INTEGER(KIND=JPIM) :: Itruc
REAL(KIND=JPRB)                    :: Wavenumber
REAL(KIND=JPRB)                    :: Planck_Coeffs_1(MaxChans)
REAL(KIND=JPRB)                    :: Planck_Coeffs_2(MaxChans)
REAL(KIND=JPRB)                    :: Radiance, USRadiance
!
REAL(KIND=JPRB)                    ::Channel_Scale_Factor(3,10)
REAL(KIND=JPRB)                    ::ScaleFactor, Denominateur
!========================================
INTEGER(KIND=JPIM) :: I__channels(MaxChans)
INTEGER(KIND=JPIM) :: I__number_of_channels, IChan, ich
INTEGER(KIND=JPIM) :: ierr
REAL(KIND=JPRB)    ::  Z_select_chan,Z__channels(MaxChans)

#include "bator_iasi_namelist.h"
!========================================

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_IASI',0,ZHOOK_HANDLE)

DO Itruc = 1,MaxChans
   Wavenumber = 645. + 0.25*(Itruc-1)
   Planck_Coeffs_1(Itruc) = plcon1 * Wavenumber**3
   Planck_Coeffs_2(Itruc) = plcon2 * Wavenumber
END DO

isaut=1
iterr(:)=0
iobs0=kobs

IF(LIASILOC) THEN
! Read in required channels

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  DO IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
     Z__channels(IChan) = REAL(IChan)
  END DO

  open(unit=88,file='iasichannels',status='old')
  read(88,NML=CHANNELS2LOAD,IOSTAT=ierr)
  IF (ierr /= 0) THEN
       WRITE(0,*)'Corrupt iasichans namelist file?'
       call bexit(2)
  ENDIF
  write(NULOUT,*) 'Processing ',I__number_of_channels,' channels :'
  write(NULOUT,*) I__channels(1:I__number_of_channels)
  close(88)
  Z__channels(1:I__number_of_channels)=REAL(I__channels(1:I__number_of_channels)) 
  
ENDIF

! Read in bufr file
!-----------------
iret=0
call pbopen(nulbufr,trim(nomfic),'r',iret)
if (iret /= 0) then
  print*,iret
  write(BATOUT,801); STOP 1
endif

iret=0
100  continue
  call pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    print*,iret
    write(BATOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(BATOUT,803); STOP 1
  endif
  if(ksup(6) == 0) then
    iterr(1)=iterr(1)+1
    go to 100
  endif
  iret=0
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if(LMFBUFR) then
      if (ktdlst(1) .ne. 340001) go to 100  ! controle du type de codage
  endif


  subset : do j=1,ksup(6)

! controle nbchannels
  if(LIASILOC) then 
    nbchannels=I__number_of_channels
  else
    nbchannels=values((j-1)*kel+58)
    if (nbchannels /= 314) then
      iterr(2)=iterr(2)+1
      cycle subset
    endif
  endif
! controle lat/lon
    vlat=values((j-1)*kel+11)
    vlon=values((j-1)*kel+12)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3)+1
      cycle subset
    endif
! controle dat
    if (count((/RABSI,RABSI,RABSI,RABSI,RABSI,RABSI/) == values((j-1)*kel+5:(j-1)*kel+10)) == 0) then
      call bator_verifdate(int(values((j-1)*kel+5:(j-1)*kel+10)),iret)
      if (iret /= 0) then
        iterr(4)=iterr(4)+1
        cycle subset
      endif
    else
      iterr(4)=iterr(4) + 1
      cycle subset
    endif

! rejet si  5% < nebulosite < 100%
!    cover=values((j-1)*kel+1367) ! cloud cover (total)
    ifov=values((j-1)*kel+17)
    iscn=values((j-1)*kel+19)

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=254210 ! should be fixed later to be dynamically build from BUFR
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
    ZENT(kobs,NCIALT)=values((j-1)*kel+21) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+5)*10000+values((j-1)*kel+6)*100+values((j-1)*kel+7)
    ZENT(kobs,NCIETM)=values((j-1)*kel+8)*10000+values((j-1)*kel+9)*100+values((j-1)*kel+10)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCINLV)=nbchannels
    ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr
    ZENTSUP(kobs,1)=16                    ! sensor ID
    ZENTSUP(kobs,2)=values((j-1)*kel+18)  ! orbite
    ZENTSUP(kobs,3)=values((j-1)*kel+19)  ! scan line
    ZENTSUP(kobs,4)=values((j-1)*kel+20)  ! major frame count
    ZENTSUP(kobs,5)=values((j-1)*kel+21)  ! hauteur station
    ZENTSUP(kobs,6)=values((j-1)*kel+15)  ! solar zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+16)  ! solar azimuth
    ZENTSUP(kobs,8)=values((j-1)*kel+26)
    ZENTSUP(kobs,9)=values((j-1)*kel+13)   ! satellite zenith angle
    ZENTSUP(kobs,10)=values((j-1)*kel+14)  ! azimuth (bearing)
    ZENTSUP(kobs,11)=values((j-1)*kel+17)+1  ! fov
    icurfov=NINT(ZENTSUP(kobs,11))
    icurscanline=NINT(ZENTSUP(kobs,3))
    if(LIASILOC) then
      SELECT CASE (icurfov)
         CASE (1,5,9,13,17,21,25,29,33,37,41,45,49,53,57,61,65,69,73, &
           & 77,81,85,89,93,97,101,105,109,113,117)
        ! we only select data from detector #1, 1 fov AMSU-A 
         CASE DEFAULT
            kobs=kobs-1
            iterr(6)=iterr(6)+1
            cycle subset
         END SELECT
    else
         SELECT CASE (icurfov)
         CASE (1,9,17,25,33,41,49,57,65,73,81,89,97,105,113)
         ! we only select data from detector #1, 1 fov AMSU-A / 2
         CASE DEFAULT
           kobs=kobs-1
           iterr(6)=iterr(6)+1
           cycle subset
         END SELECT
         IF ((icurscanline/2)*2 /= icurscanline) THEN
         ! we only select 1 scanline / 2 
           kobs=kobs-1
           iterr(6)=iterr(6)+1
           cycle subset
         ENDIF
    endif
    DO Itruc=1,10
      Channel_Scale_Factor(1,Itruc)=values((j-1)*kel+28+(Itruc-1)*3)
      Channel_Scale_Factor(2,Itruc)=values((j-1)*kel+29+(Itruc-1)*3)
      Channel_Scale_Factor(3,Itruc)=values((j-1)*kel+30+(Itruc-1)*3)
    ENDDO
    iw0=kw
    if(LIASILOC) then
     ich=0
     locwagons : do jc=1,MaxChans
      Z_select_chan=values((j-1)*kel+58+((jc-1)*2))
      IF ( ANY((Z__channels(1:I__number_of_channels)) == Z_select_chan) ) THEN
        kw=kw+1
        ich=ich+1
        ZWAGON(kw,1)=119
        ZWAGON(kw,2)=values((j-1)*kel+58+((jc-1)*2))  ! numero de canal 
        ScaleFactor=-9
        DO Itruc=1,10
          IF ((ZWAGON(kw,2) >= Channel_Scale_Factor(1,Itruc)).AND. &
            & (ZWAGON(kw,2) <= Channel_Scale_Factor(2,Itruc))) THEN
            ScaleFactor = Channel_Scale_Factor(3,Itruc)
            EXIT
          ENDIF
        ENDDO
        USRadiance=values((j-1)*kel+59+((jc-1)*2)) !60
        ! Sometime USRadiance has missing value 0.169999999999999998E+39
        ! and batodb crases (RR)
        IF ((ScaleFactor > 0).AND.(USRadiance > 0) .AND.(USRadiance < 1.0E+6 )) THEN
          Radiance = USRadiance/(10**ScaleFactor)
          ZWAGON(kw,4)=Planck_Coeffs_2(FLOOR(ZWAGON(kw,2)+0.5)) / &
            & (LOG(Planck_Coeffs_1(FLOOR(ZWAGON(kw,2)+0.5))/Radiance + 1._JPRB))
          if ((ZWAGON(kw,4) < 150.).or.(ZWAGON(kw,4) > 350.)) then
            iterr(5)=iterr(5)+1
            kobs=kobs-1 ; kw=iw0
            cycle subset
          endif
        ELSE
          kw=iw0
          kobs=kobs-1
          iterr(7)=iterr(7)+1
          cycle subset
        ENDIF
      ENDIF
     enddo locwagons
     if( ich > I__number_of_channels ) then
       write(NULOUT,*) ' too much channels treated, exit !', 'nb_chan = ',ich
       stop 1
     end if
    else !LIASILOC
      wagons : do jc=1,nbchannels
      kw=kw+1
      ZWAGON(kw,1)=119
      ZWAGON(kw,2)=values((j-1)*kel+59+((jc-1)*2))  ! numero de canal
      ScaleFactor=-9
      DO Itruc=1,10
        IF ((ZWAGON(kw,2) >= Channel_Scale_Factor(1,Itruc)).AND. &
          & (ZWAGON(kw,2) <= Channel_Scale_Factor(2,Itruc))) THEN
          ScaleFactor = Channel_Scale_Factor(3,Itruc)
          EXIT
        ENDIF
      ENDDO
      USRadiance=values((j-1)*kel+60+((jc-1)*2))
      IF ((ScaleFactor > 0).AND.(USRadiance > 0)) THEN
        Radiance = USRadiance/(10**ScaleFactor)
        Denominateur = LOG(Planck_Coeffs_1(FLOOR(ZWAGON(kw,2)+0.5))/Radiance + 1._JPRB)
        IF ((Denominateur > -0.00001).AND.(Denominateur < 0.00001)) THEN
          ! Avoid floating point exception
          kobs=kobs-1
          kw=iw0
          iterr(8)=iterr(8)+1
          cycle subset
        ENDIF
        ZWAGON(kw,4)=Planck_Coeffs_2(FLOOR(ZWAGON(kw,2)+0.5_JPRB)) / &
            & (LOG(Planck_Coeffs_1(FLOOR(ZWAGON(kw,2)+0.5_JPRB))/Radiance + 1._JPRB))
        if ((ZWAGON(kw,4) < 150.).or.(ZWAGON(kw,4) > 350.)) then
          iterr(5)=iterr(5)+1
          kobs=kobs-1 ; kw=iw0
          cycle subset
        endif
      ELSE
        kw=iw0
        kobs=kobs-1
        iterr(7)=iterr(7)+1
        cycle subset
      ENDIF
     enddo wagons
    endif !LIASILOC
  enddo subset

  go to 100

200 continue

write(BATOUT,*); write(NULOUT,*) '*** IASI Nb d''obs selectionnees :',kobs-iobs0,'  Saut = ',isaut
write(BATOUT,*) '*** kobs,iobs0=',kobs,iobs0
if(iterr(1)>0) write(BATOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(2)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb nb-canal /= 314 : ',iterr(2)
if(iterr(3)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(BATOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(BATOUT,'(a29,i8)') 'Rejets valeurs <150 ou >350 : ',iterr(5)
if(iterr(6)>0) write(BATOUT,'(a29,i8)') 'INFO - Pre Thinning : ',iterr(6)
if(iterr(7)>0) write(BATOUT,'(a29,i8)') 'err7 : ',iterr(7)
if(iterr(8)>0) write(BATOUT,'(a29,i8)') 'WARNING - Pb mesure aberrante : ',iterr(8)
call pbclose(nulbufr, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_IASI',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_iasi  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_iasi  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_iasi  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_iasi

END MODULE BATOR_DECODBUFR_MOD
