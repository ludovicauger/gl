!========================================================================
! liste des modules
!     bator_lbufr_aqua nouvelle routine de decodage amsua-aqua
!     bator_lbufr_airs_amsua ancienne routine de decadage amsua-aqua
!     bator_lbufr_hirs pas encore finalisee
!     bator_lbufr_amsub
!     bator_lbufr_amsua
!     bator_lbufr_airs
!     bator_lbufr_geowind
!     bator_lbufr_sev
!     bator_lbufr_qscat
!     bator_lbufr_gpsro
!========================================================================


!=============================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!  amsua aqua:  F. Guillaume 05/2006
!  arguments : jobs, jw = derniere obs et dernier wagon remplis
!=============================================================
 
SUBROUTINE bator_lbufr_aqua(nomfic,kobs,kw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,isaut
INTEGER(KIND=JPIM)                :: kw0, nbchannels, iterr(6)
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
call pbopen(NULOBI,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(NULOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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

  if (ktdlst(1) .ne. 310009) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)

! si le centre d'origine est EUMETSAT alors fov=fov+1
    select case (ksec1(3))
    case (254)
      i_fov = values((j-1)*kel+12)+1
    case default
      i_fov = values((j-1)*kel+12)
    end select

! recuperation du scanline number
    i_scl = values((j-1)*kel+11)

! on ne prend que : FOV + SCL pairs et 
!                   FOV + SCL impairs
    if (mod(i_scl,isaut+1)+mod(i_fov,isaut+1) == 1) then 
      iterr(2) = iterr(2) + 1
      cycle subset
    endif

! controle lat/lon
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3)+1
      cycle subset
    endif

! controle date
    call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
    if (iret /= 0) then
      iterr(4)=iterr(4)+1
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=ksec1(3)*1000+210
    CLSID(kobs) = '     222'    ! ident sat force a 222
!   write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+7)) ! identite satellite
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

call pbclose(NULOBI, iret)
write(NULOUT,*)
write(NULOUT,'(a40,i8)') '*** AMSUA-AQUA Nb d''obs selectionnees : ',kobs-iobs0
if(iterr(2)>0) write(NULOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)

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
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module
 
implicit none
 
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN)     :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, isaut, iobs0
INTEGER(KIND=JPIM)                :: kw0, inbsaut, nbchannels, iterr(6)
INTEGER(KIND=JPIM)                :: inbkw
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
call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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
  if (ktdlst(1) .ne. 310050) go to 100  ! controle du type de codage
 
  subset : do j=1,ksup(6)
 
! controle lat/lon
    vlat=values((j-1)*kel+1375)
    vlon=values((j-1)*kel+1376)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
      cycle subset
    endif
! controle date
    call bator_verifdate(int(values((j-1)*kel+1369:(j-1)*kel+1374)),iret)
    if (iret /= 0) then
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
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
write(NULOUT,*); write(NULOUT,*) '*** AMSUA-AQUA Nb d''obs selectionnees :',kobs-iobs0
if(iterr(1)>0) write(NULOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(NULOBI, iret)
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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,isaut
INTEGER(KIND=JPIM)                :: kw0, nbchannels, iterr(6)
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_HIRS',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 19
iobs0 = kobs
isaut = 0

! Read in bufr file
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(NULOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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

  if (ktdlst(1) .ne. 310008) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)

! si le centre d'origine est EUMETSAT alors fov=fov+1
    select case (ksec1(3))
    case (254)
      i_fov = values((j-1)*kel+12)+1
    case default
      i_fov = values((j-1)*kel+12)
    end select

! recuperation du scanline number
    i_scl = values((j-1)*kel+11)

! echantillonage possible -- en commentaire --
!    if (mod(i_scl+isaut,isaut+1)) /= 0 .or. mod(i_fov+isaut,isaut+1) /= 0) then
!      iterr(2) = iterr(2) + 1
!      cycle subset
!    endif

! controle lat/lon
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3)+1
      cycle subset
    endif

! controle date
    call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
    if (iret /= 0) then
      iterr(4)=iterr(4)+1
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

call pbclose(NULOBI, iret)
write(NULOUT,*)
write(NULOUT,'(a39,i8)') '*** TOVSHIRS Nb d''obs selectionnees :  ',kobs-iobs0
if(iterr(2)>0) write(NULOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,isaut
INTEGER(KIND=JPIM)                :: kw0, nbchannels, iterr(6)
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUB',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 5
isaut = 5
iobs0 = kobs

! Read in bufr file
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(NULOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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

  if (ktdlst(1) .ne. 310010) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)

! si le centre d'origine est EUMETSAT alors fov=fov+1
    select case (ksec1(3))
    case (254)
      i_fov = values((j-1)*kel+12)+1
    case default
      i_fov = values((j-1)*kel+12)
    end select

! recuperation du scanline number
    i_scl = values((j-1)*kel+11)

! echantillonage de 1 sur 6 en scanline et en fov (depart fov=1) 
    if (mod(i_scl+isaut,isaut+1) /= 0 .or. mod(i_fov+isaut,isaut+1) /= 0) then
      iterr(2) = iterr(2) + 1
      cycle subset
    endif

! controle lat/lon
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3)+1
      cycle subset
    endif

! controle date
    call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
    if (iret /= 0) then
      iterr(4)=iterr(4)+1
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

call pbclose(NULOBI, iret)
write(NULOUT,*)
write(NULOUT,'(a39,i8)') '*** TOVSAMSUB Nb d''obs selectionnees : ',kobs-iobs0
if(iterr(2)>0) write(NULOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13),  INTENT(IN)    :: nomfic
INTEGER(KIND=JPIM)                :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM)                :: i_fov,i_scl,isaut
INTEGER(KIND=JPIM)                :: kw0, nbchannels, iterr(6)
REAL(KIND=JPRB)                   :: vlat, vlon
REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AMSUA',0,ZHOOK_HANDLE)

iterr(:) = 0
nbchannels = 15
iobs0 = kobs
isaut = 1

! Read in bufr file
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
if (iret /= 0) then
  write(NULOUT,801); STOP 1
endif

100  continue

  iret=0
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif

  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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

  if (ktdlst(1) .ne. 310009) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)

! si le centre d'origine est EUMETSAT alors fov=fov+1
    select case (ksec1(3))
    case (254)
      i_fov = values((j-1)*kel+12)+1
    case default
      i_fov = values((j-1)*kel+12)
    end select

! recuperation du scanline number
    i_scl = values((j-1)*kel+11)

! on ne prend que les FOV impairs et 1 scanline sur 2
    if (mod(i_scl+isaut,isaut+1) == 0 .or. mod(i_fov+isaut,isaut+1) /= 0) then
      iterr(2) = iterr(2) + 1
      cycle subset
    endif

! controle lat/lon
    vlat=values((j-1)*kel+22)
    vlon=values((j-1)*kel+23)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(3)=iterr(3)+1
      cycle subset
    endif

! controle date
    call bator_verifdate(int(values((j-1)*kel+16:(j-1)*kel+21)),iret)
    if (iret /= 0) then
      iterr(4)=iterr(4)+1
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

call pbclose(NULOBI, iret)
write(NULOUT,*)
write(NULOUT,'(a39,i8)') '*** TOVSAMSUA Nb d''obs selectionnees : ',kobs-iobs0
if(iterr(2)>0) write(NULOUT,'(a39,i8,"\n")') 'obs rejetees par echantillonage : ',iterr(2)
if(iterr(1)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(3)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de lat/lon : ',iterr(3)
if(iterr(4)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de date : ',iterr(4)
if(iterr(5)>0) write(NULOUT,'(a33,i8)') 'WARNING - Pb de canal : ',iterr(5)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, isaut, iobs0
INTEGER(KIND=JPIM) :: iw0, nbchannels, iterr(7)
INTEGER(KIND=JPIM) :: iflag, imiss, ifl, jf, icq, ifov, iscn
REAL(KIND=JPRB) :: cover, vlat, vlon
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS',0,ZHOOK_HANDLE)

isaut=1
iterr(:)=0 
iobs0=kobs

! Read in bufr file 
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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
  if (ktdlst(1) .ne. 310050) go to 100  ! controle du type de codage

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
! controle date
    call bator_verifdate(int(values((j-1)*kel+27:(j-1)*kel+32)),iret)
    if (iret /= 0) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

! rejet si  5% < nebulosite < 100%
    cover=values((j-1)*kel+1367) ! cloud cover (total)
    if ( (cover > 5).and.(cover < 100) ) then
      iterr(3)=iterr(3)+1 
      cycle subset
    endif
! rejet si champs-de-vision hors  [ 10 - 80 ]
    ifov=values((j-1)*kel+37)
    iscn=values((j-1)*kel+3)
    if ((ifov < 10).or.(ifov > 80)) then
      iterr(4)=iterr(4)+1 
      cycle subset
    endif
    if (mod(((iscn-1)/3)+1,isaut+1) /= 0 .or. mod(((ifov-1)/3)+1,isaut+1) == 0) then
      iterr(7) = iterr(7) + 1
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
      if ( (nint(ZWAGON(kw,2)) == 914).and.(ZWAGON(kw,4) <= 270.) ) then
        iterr(6)=iterr(6)+1 
        kobs=kobs-1 ; kw=iw0
        cycle subset
      endif
    enddo wagons

  enddo subset

  go to 100

200 continue
write(NULOUT,*); write(NULOUT,*) '*** AIRS Nb d''obs selectionnees :',kobs-iobs0,'  Saut = ',isaut
if(iterr(1)>0) write(NULOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(2)>0) write(NULOUT,'(a29,i8)') 'WARNING - num sat /= 784 :   ',iterr(2)
write(NULOUT,'(a29,i8)') 'Rejets cover >5 et <100 :    ',iterr(3)
write(NULOUT,'(a29,i8)') 'Rejets fov <10 et >80 :      ',iterr(4)
write(NULOUT,'(a29,i8)') 'Rejets Tb <150K et >350K :   ',iterr(5)
write(NULOUT,'(a29,i8)') 'Rejets Tb(914) < 270K :      ',iterr(6)
call pbclose(NULOBI, iret)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE bufr_module
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(4)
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

call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
  endif
  iret=0
  kel=jwork/ksup(6)
  call bufrex(kbufl,kbuff,ksup,ksec0,ksec1,ksec2,ksec3,ksec4, &
      & kel,cnames,cunits,jwork,values,cvals,iret)
  if (iret /= 0) go to 100
  call busel(ktdlen,ktdlst,ktdexl,ktdexp,iret)
  if (ktdlst(1) .ne. 310014) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)
    zlat  = values((j-1)*kel+12)
    zlon  = values((j-1)*kel+13)
    isat  = int(values((j-1)*kel+1))
    iprod = int(values((j-1)*kel+2))

! controle date 
   call bator_verifdate(int(values((j-1)*kel+6:(j-1)*kel+11)),iret)
   if (iret /= 0) then
     iterr(1)=iterr(1)+1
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
      & iprod /= 34) then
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
write(NULOUT,*); write(NULOUT,*) '*** GEOWIND Nb d''obs selectionnees :',kobs-iobs0
call flush(NULOUT)
if(iterr(1)>0) write(NULOUT,'(a36,i8)') 'WARNING position ou date incorrecte ',iterr(1)
write(NULOUT,'(a32,i8)') 'Rejet producteur /= (34,254,160) ',iterr(2)
write(NULOUT,'(a32,i8)') 'Rejet pression incorrecte        ',iterr(3)
write(NULOUT,'(a32,i8)') 'Rejet donnees vent incorrectes   ',iterr(4)
call pbclose(NULOBI, iret)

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
!
!  MSG/Seviri Clear Sky Radiances data Bufr to bator converter
!========================================================================

SUBROUTINE bator_lbufr_sev(nomfic,kobs,kw)

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE bator_module
USE BUFR_MODULE

implicit none

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, iobs0
INTEGER(KIND=JPIM) :: nbchannels, iterr(1)
REAL(KIND=JPRB) :: vlat, vlon
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SEV',0,ZHOOK_HANDLE)

iterr(:)=0 
nbchannels=8
iobs0=kobs

! Read in bufr file 
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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
  if (ktdlst(1) .ne. 310023) go to 100  ! controle du type de codage

  subset : do j=1,ksup(6)

! controle lat/lon
    vlat=values((j-1)*kel+12)
    vlon=values((j-1)*kel+13)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1  
      cycle subset
    endif
! controle date
    call bator_verifdate(int(values((j-1)*kel+6:(j-1)*kel+11)),iret)
    if (iret /= 0) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=7
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=211210
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
    ZENT(kobs,NCIALT)=values((j-1)*kel+19) ! hauteur station
    ZENT(kobs,NCIDAT)=values((j-1)*kel+6)*10000+values((j-1)*kel+7)*100+values((j-1)*kel+8)
    ZENT(kobs,NCIETM)=values((j-1)*kel+9)*10000+values((j-1)*kel+10)*100+values((j-1)*kel+11)
    ZENT(kobs,NCINLV)=nbchannels
    ZENTSUP(kobs,1)=21                   ! sensor
    ZENTSUP(kobs,4)=values((j-1)*kel+19) ! hauteur station
    ZENTSUP(kobs,5)=values((j-1)*kel+17) ! satellite zenith angle
    ZENTSUP(kobs,7)=values((j-1)*kel+18) ! solar zenith angle
    wagons : do jc=1,nbchannels
      kw=kw+1
      ZWAGON(kw,1)=119
      ZWAGON(kw,2)=jc      ! numero de canal
      ZWAGON(kw,2)=values((j-1)*kel+43+(jc*5))      ! cloud amount in segment
      ZWAGON(kw,4)=values((j-1)*kel+121+(jc*8))     ! temperatures de brillance
      ZWAGON(kw,5)=0
    enddo wagons

  enddo subset

  go to 100

200 continue
write(NULOUT,*); write(NULOUT,*) '*** Seviri Nb d''obs selectionnees :',kobs-iobs0
if(iterr(1)>0) write(NULOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(NULOBI, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_SEV',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_seviri  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_seviri  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_seviri  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_sev

!========================================================================
! qscatt :  D. Puech - C. Payan
! arguments : kobs, kw = derniere obs et dernier wagon remplis
!========================================================================

SUBROUTINE bator_lbufr_qscat(nomfic,kobs,kw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, nmxwind
INTEGER(KIND=JPIM) :: iw0, iterr(1), ilev, iflag, iobs0
REAL(KIND=JPRB) :: vlat, vlon, zff, zdd, zu, zv
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_QSCAT',0,ZHOOK_HANDLE)

iterr(:)=0 
nmxwind=4  ! nb max de vents par obs 
iflag=15   ! flag qualite wagon (3 en 1) et (3 en 3)
iobs0=kobs

! Read in bufr file 
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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
  if (ktdlst(1) .ne. 312211) then  ! controle du type de codage
    iterr(1)=iterr(1)+1 
    go to 100  
  endif

  subset : do j=1,ksup(6)

! controle lat/lon
    vlat=values((j-1)*kel+15)
    vlon=values((j-1)*kel+16)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif
! controle date
    call bator_verifdate(int(values((j-1)*kel+9:(j-1)*kel+14)),iret)
    if (iret /= 0) then
      iterr(1)=iterr(1)+1 
      cycle subset
    endif

    kobs=kobs+1
    ZENT(kobs,NCIOTP)=9
    ZENT(kobs,NCIRFL)=11111
    ZENT(kobs,NCIOCH)=301
    write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
    ZENT(kobs,NCIDAT)=values((j-1)*kel+9)*10000+values((j-1)*kel+10)*100+values((j-1)*kel+11)
    ZENT(kobs,NCIETM)=values((j-1)*kel+12)*10000+values((j-1)*kel+13)*100+values((j-1)*kel+14)
    ZENT(kobs,NCILAT)=vlat
    ZENT(kobs,NCILON)=vlon
    ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr
    ZENTSUP(kobs,3)=values((j-1)*kel+18)  ! cell number
    ZENTSUP(kobs,4)=values((j-1)*kel+19)  ! cell quality flag
    iw0=kw
    ilev=0
    wagons : do jc=1,nmxwind
      zff=values((j-1)*kel+20+(jc*5))
      if((zff<0).or.(zff>200)) cycle wagons
      zdd=values((j-1)*kel+22+(jc*5))
      if((zdd<0).or.(zdd>360)) cycle wagons
      zu=-zff*sin(zdd*RADIANS) ; zv=-zff*cos(zdd*RADIANS)
      kw=kw+1 ; ilev=ilev+2
      ZWAGON(kw,1)=125
      ZWAGON(kw,2)=values((j-1)*kel+24+(jc*5))   ! likelihood
      ZWAGON(kw,3)=values((j-1)*kel+22)          ! number of vector ambiguities
      ZWAGON(kw,4)=zu                            ! vent zonal                 
      ZWAGON(kw,5)=iflag
      kw=kw+1
      ZWAGON(kw,1)=124
      ZWAGON(kw,2)=values((j-1)*kel+24+(jc*5))   ! likelihood
      ZWAGON(kw,3)=values((j-1)*kel+22)          ! number of vector ambiguities
      ZWAGON(kw,4)=zv                            ! vent meridien              
      ZWAGON(kw,5)=iflag
    enddo wagons
    if( ilev == 1 ) then
      iterr(1)=iterr(1)+1 
      kobs=kobs-1 ; kw=iw0
    else     
      ZENT(kobs,NCINLV)=ilev
    endif

  enddo subset

  go to 100

200 continue
if(kobs-iobs0 == 0) then
  write(NULOUT,*) 'WARNING - QSCATT pas de donnees'
else
  write(NULOUT,*); write(NULOUT,*) '*** QSCATT Nb d''obs selectionnees :',kobs-iobs0
endif
if(iterr(1)>0) write(NULOUT,'(a35,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(NULOBI, iret)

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
!========================================================================

SUBROUTINE bator_lbufr_gpsro(nomfic,kobs,kw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BUFR_MODULE
USE bator_module

implicit none

INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
CHARACTER(len=13), INTENT(IN) :: nomfic
INTEGER(KIND=JPIM) :: iret, iword, kel, j, jc, jf, jd, je, nmxlevels, &
                    & nblevels, nblevels_bending, nblevels_refrac, nbfreqs
INTEGER(KIND=JPIM) :: iw0, iw00, jw, j0, j1, jinc, iobs0, iobs00, iterr(13), isoundingid
INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE :: jc_pointer_obs, &
                                               & jc_pointer_wagon
REAL(KIND=JPRB) :: vlat, vlon, fmean, zgeoid_undulation
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GPSRO',0,ZHOOK_HANDLE)

iterr(:)=0
nmxlevels=300 ! nb max de niveaux par obs
iobs0=kobs
isoundingid=0

! Read in bufr file
!-----------------
iret=0
call pbopen(NULOBI,trim(nomfic),'r',iret)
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
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if(iret /= 0) then
    write(NULOUT,803); STOP 1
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
  if (ktdlst(1) .ne. 310026) go to 100 ! controle du type de codage

  subset : do j=1,ksup(6)

    ! get and QC nblevels_bending
    nblevels_bending=INT(values((j-1)*kel+38))
    nblevels=MIN(nblevels_bending,nmxlevels)
    if (nblevels .eq. nmxlevels) &
     & iterr(3)=iterr(3)+(nblevels_bending-nmxlevels)
    if (nblevels .lt. 1) then
       iterr(10)=iterr(10)+1
       cycle subset
    endif

    ! QC lat/lon
    vlat=values((j-1)*kel+39)
    vlon=values((j-1)*kel+40)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(4)=iterr(4)+1
      cycle subset
    endif

    ! QC date
    call bator_verifdate(int(values((j-1)*kel+7:(j-1)*kel+12)),iret)
    if (iret /= 0) then
      iterr(2)=iterr(2)+1
      cycle subset
    endif

    j0=0
    iobs00=kobs
    iw00=kw

    ! new sounding
    isoundingid = isoundingid + 1

    allocate(jc_pointer_obs(nblevels_bending), &
           & jc_pointer_wagon(nblevels_bending))
    levels : do jc=1,nblevels_bending

      nbfreqs=INT(values((j-1)*kel+j0+42))
      jinc=nbfreqs*7+4

      if (jc.gt.nblevels) then
         j0=j0+jinc
         cycle levels
      endif

      kobs=kobs+1

      ! save level number associated with obs number kobs
      jc_pointer_obs(kobs-iobs00)=jc

      ! save isoundingid and quality flag
      ZENTSUP(kobs,3)=real(isoundingid,JPRB)
      ZENTSUP(kobs,4)=values((j-1)*kel+13)

      ! save satid, date, time
      ZENT(kobs,NCIOTP)=10
      ZENT(kobs,NCIRFL)=11111
      ZENT(kobs,NCIOCH)=250
      write(CLSID(kobs),'(5x,i3.3)') int(values((j-1)*kel+1)) ! ident
      ZENT(kobs,NCIDAT)= &
    & values((j-1)*kel+7)*10000+values((j-1)*kel+8)*100+values((j-1)*kel+9)
      ZENT(kobs,NCIETM)= &
    & values((j-1)*kel+10)*10000+values((j-1)*kel+11)*100+values((j-1)*kel+12)
      ZENT(kobs,NCIRLN)=ktdlst(1) ! type de codage bufr

      ! save and QC Earth local curvature radius and geoid undulation
      ZENTSUP(kobs,1)=values((j-1)*kel+35)  ! rayon de courbure
      zgeoid_undulation=values((j-1)*kel+37)  ! geoid height above
                                              ! WGS-84 ellipsoid
      if (ZENTSUP(kobs,1) .lt. 6250.e3 .or. ZENTSUP(kobs,1) .gt. 6450.e3 .or. &
        & zgeoid_undulation .lt. -200. .or. zgeoid_undulation .gt. 200.) then
        iterr(6)=iterr(6)+1
        kobs=kobs-1
        j0=j0+jinc
        cycle levels
      endif
      ZENTSUP(kobs,1)=ZENTSUP(kobs,1)+zgeoid_undulation

      ! save and QC lat, lon
      vlat=values((j-1)*kel+39+j0)
      vlon=values((j-1)*kel+40+j0)
      if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
        iterr(5)=iterr(5)+1
        kobs=kobs-1
        j0=j0+jinc
        cycle levels
      endif
      ZENT(kobs,NCILAT)=vlat
      ZENT(kobs,NCILON)=vlon

      ! save azimuth
      ZENTSUP(kobs,2)=values((j-1)*kel+41+j0)  ! azimuth

      ! QC nbfreqs
      if (nbfreqs .lt. 1) then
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
          ZWAGON(kw,6)= values((j-1)*kel+j0+44+((jf-1)*6)) ! impact parameter
          if (ZWAGON(kw,6) .lt. 6200.e3 .or. ZWAGON(kw,6) .gt. 6600.e3) then
             iterr(7)=iterr(7)+1
             kw=kw-1
             cycle freq
          endif
          ZWAGON(kw,3)=zgeoid_undulation

          ! save and QC bending angle
          ZWAGON(kw,4)= values((j-1)*kel+j0+45+((jf-1)*6)) ! bending angle
          if (ZWAGON(kw,4) .le. 0. .or. ZWAGON(kw,4) .gt. 6.e-2) then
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
    if (kw .gt. iw00) then

       j1=38+j0

       ! get and QC nblevels_refrac
       nblevels_refrac=INT(values((j-1)*kel+j1+1))
       if (nblevels_refrac .lt. 1) then
          iterr(12)=iterr(12)+1
          cycle subset
       endif
       if (nblevels_refrac .ne. nblevels_bending) then
          iterr(13)=iterr(13)+1
          cycle subset
      endif

      ! loop on wagons
      do jw = iw00+1,kw

         ! find level number for wagon number kw
         jd=jc_pointer_obs(jw-iw00)
         je=jc_pointer_wagon(jw-iw00)
         if (jd .ne. je) then
            print *,'error: jc_pointer_obs and jc_pointer_wagon do not match'
            print *,'jc_pointer_obs',jd
            print *,'jc_pointer_wagon',je
            print *,'iw00, jw',iw00,jw
         endif

         ZWAGON(jw,7)=values((j-1)*kel+j1+3+(jd-1)*6) ! refractivity
         ZWAGON(jw,2)=values((j-1)*kel+j1+2+(jd-1)*6) ! height above geoid

      enddo

    endif
    deallocate(jc_pointer_obs,jc_pointer_wagon)

  enddo subset

  go to 100

200 continue
if(kobs-iobs0 == 0) then
  write(NULOUT,*) 'WARNING - GPSRO pas de donnees'
else
  write(NULOUT,*); write(NULOUT,*) &
  & '*** GPSRO Nb d''obs selectionnees :',kobs-iobs0
endif

if (iterr(1)>0)  write(NULOUT,804) &
 & 'Pb de bases sur BUFR         : ', iterr(1)
if (iterr(2)>0)  write(NULOUT,804) &
 & 'Profiles with invalid date   : ', iterr(2)
if (iterr(3)>0)  write(NULOUT,804) &
 & 'Levels not read(>nmxlevels)  : ', iterr(3)
if (iterr(4)>0)  write(NULOUT,804) &
 & 'Profiles with invalid lat/lon: ', iterr(4)
if (iterr(5)>0)  write(NULOUT,804) &
 & 'Levels with invalid lat/lon  : ', iterr(5)
if (iterr(6)>0)  write(NULOUT,804) &
 & 'Levels with invalid radcurv  : ', iterr(6)
if (iterr(7)>0)  write(NULOUT,804) &
 & 'Levels with invalid imp par  : ', iterr(7)
if (iterr(8)>0)  write(NULOUT,804) &
 & 'Levels with invalid ben ang  : ', iterr(8)
if (iterr(9)>0)  write(NULOUT,804) &
 & 'Levels with no good data     : ', iterr(9)
if (iterr(10)>0) write(NULOUT,804) &
 & 'Profiles with nblevels_bend<1: ', iterr(10)
if (iterr(11)>0) write(NULOUT,804) &
 & 'Levels with nbfreqs<1        : ', iterr(11)
if (iterr(12)>0) write(NULOUT,804) &
 & 'Profiles with nblevels_refr<1: ', iterr(12)
if (iterr(13)>0) write(NULOUT,804) &
 & 'Profiles with nlev_b /= nlevr: ', iterr(13)
call pbclose(NULOBI, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GPSRO',1,ZHOOK_HANDLE)
RETURN

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_gpsro  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_gpsro  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_gpsro  Pb lecture bus012 ',/)
804 format('WARNING: lecbufr_gpsro : ',A41,I8)

END SUBROUTINE bator_lbufr_gpsro

!========================================================================
