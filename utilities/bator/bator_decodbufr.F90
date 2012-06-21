!========================================================================
! liste des modules
!     bator_lbufr_airs_amsua
!     bator_lbufr_airs
!     bator_lbufr_geowind
!     bator_lbufr_sev
!     bator_lbufr_qscat
!========================================================================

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
    wagons : do jc=1,nbchannels
      if (values((j-1)*kel+1379+(jc*4)) .NE. RABSI) then
        kw=kw+1
        ZWAGON(kw,1)=119
        ZWAGON(kw,2)=values((j-1)*kel+1376+(jc*4))-27  ! numero de canal
        ZWAGON(kw,3)=values((j-1)*kel+1377+(jc*4))     ! log-10 of temperature radiance central wavenumber
        ZWAGON(kw,4)=values((j-1)*kel+1379+(jc*4))     ! temperatures de brillance
        ZWAGON(kw,5)=32783
      endif
    enddo wagons
! 1 donnee sur inbsaut
      if (isaut < inbsaut-1) then
        isaut=isaut+1
        kobs=kobs-1 ; kw=kw0
        cycle subset
      else
        isaut=0
      endif
 
  enddo subset
 
  go to 100
 
200 continue
write(NULOUT,*); write(NULOUT,*) '*** AMSUA-AQUA Nb d''obs selectionnees :',kobs-iobs0
if(iterr(1)>0) write(NULOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(NULOBI, iret)
 
! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_airs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_airs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_airs  Pb lecture bus012 ',/)
 
END SUBROUTINE bator_lbufr_airs_amsua


!========================================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!  airs :  D. Puech
!    arguments : kobs, kw = derniere obs et dernier wagon remplis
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
INTEGER(KIND=JPIM) :: iw0, nbchannels, iterr(6)
INTEGER(KIND=JPIM) :: iflag, imiss, ifl, jf, icq
INTEGER(KIND=JPIM), DIMENSION(93) :: LISTE_LOC_AIRS,LISTE_LOC_TEST
REAL(KIND=JPRB) :: cover, fov, vlat, vlon
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS',0,ZHOOK_HANDLE)

LISTE_LOC_AIRS=&
&(/   7,  15,  20,  21,  22,  27,  28,  40,  52,  69, &
&    92,  93,  98,  99, 104, 105, 110, 111, 116, 117, &
&   123, 128, 129, 144, 145, 150, 151, 156, 157, 162, &
&   168, 169, 173, 174, 175, 179, 180, 185, 186, 190, &
&   192, 193, 198, 201, 204, 216, 224, 250, 253, 272, &
&   295, 299, 308, 309, 310, 355, &
!PP: added the following four channels because they are expected
! in blacksat
&   791, 914,1285,1301, &
&                                1471,1477,1479,1488, &
&  1500,1519,1520,1538,1545,1565,1583,1593,1627,1652, &
&  1756,1766,1777,1783,1794,1800,1806,1826,1865,1869, &
&  1872,1873,1876,1877,1881,1882,1897,1901,1911/)

isaut=0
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
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
      cycle subset
    endif
! controle lat/lon
    vlat=values((j-1)*kel+33)
    vlon=values((j-1)*kel+34)
    if ((abs(vlat) > 90.).or.(abs(vlon) > 180.)) then
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
      cycle subset
    endif
! controle date
    call bator_verifdate(int(values((j-1)*kel+27:(j-1)*kel+32)),iret)
    if (iret /= 0) then
      iterr(1)=iterr(1)+1 ; isaut=isaut+1
      cycle subset
    endif

! rejet si  5% < nebulosite < 100%
    cover=values((j-1)*kel+1367) ! cloud cover (total)
    if ( (cover > 5).and.(cover < 100) ) then
      iterr(3)=iterr(3)+1 ; isaut=isaut+1
      cycle subset
    endif
! rejet si champs-de-vision hors  [ 10 - 80 ]
    fov=values((j-1)*kel+37)
    if ((fov < 10).or.(fov > 80)) then
      iterr(4)=iterr(4)+1 ; isaut=isaut+1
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
        iterr(5)=iterr(5)+1 ; isaut=isaut+1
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
        iterr(6)=iterr(6)+1 ; isaut=isaut+1
        kobs=kobs-1 ; kw=iw0
        cycle subset
      endif
! elimination par LISTE_LOC_AIRS
      LISTE_LOC_TEST(:)=nint(ZWAGON(kw,2))
      IF (COUNT(LISTE_LOC_AIRS.eq.LISTE_LOC_TEST).eq.0) THEN ! elimination
	  kw=kw-1 ; ZENT(kobs,NCINLV)=ZENT(kobs,NCINLV)-1
	  cycle wagons
      ENDIF
    enddo wagons
! 1 donnee sur inbsaut
      if (isaut < ITNBSAUT(11)-1) then
	isaut=isaut+1
        kobs=kobs-1 ; kw=iw0
        cycle subset
      else
        isaut=0
      endif

  enddo subset

  go to 100

200 continue
write(NULOUT,*); write(NULOUT,*) '*** AIRS Nb d''obs selectionnees :',kobs-iobs0,'  Saut = ',ITNBSAUT(11)
if(iterr(1)>0) write(NULOUT,'(a29,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
if(iterr(2)>0) write(NULOUT,'(a29,i8)') 'WARNING - num sat /= 784 :   ',iterr(2)
write(NULOUT,'(a29,i8)') 'Rejets cover >5 et <100 :    ',iterr(3)
write(NULOUT,'(a29,i8)') 'Rejets fov <10 et >80 :      ',iterr(4)
write(NULOUT,'(a29,i8)') 'Rejets Tb <150K et >350K :   ',iterr(5)
write(NULOUT,'(a29,i8)') 'Rejets Tb(914) < 270K :      ',iterr(6)
call pbclose(NULOBI, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_AIRS',1,ZHOOK_HANDLE)

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_airs  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_airs  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_airs  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_airs

!========================================================================
!  D. Puech   CNRM/GMAP/OBS     06/2004
!
!    geowind :  F. GUILLAUME & C. PAYAN 03/2005
!    arguments : kobs, kw = derniere obs et dernier wagon remplis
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
write(NULOUT,*); write(NULOUT,*) '*** GEOWIND Nb d''obs selectionnes :',kobs-iobs0
call flush(NULOUT)
if(iterr(1)>0) write(NULOUT,'(a36,i8)') 'WARNING position ou date incorrecte ',iterr(1)
write(NULOUT,'(a32,i8)') 'Rejet producteur /= (34,254,160) ',iterr(2)
write(NULOUT,'(a32,i8)') 'Rejet pression incorrecte        ',iterr(3)
write(NULOUT,'(a32,i8)') 'Rejet donnees vent incorrectes   ',iterr(4)
call pbclose(NULOBI, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_GEOWIND',1,ZHOOK_HANDLE)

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
    iterr(1)=iterr(1)+ksup(6)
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

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_seviri  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_seviri  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_seviri  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_sev

!========================================================================
!  D. Puech   CNRM/GMAP/OBS     03/2005
!
!  qscatt :  D. Puech - C. Payan
!    arguments : kobs, kw = derniere obs et dernier wagon remplis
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
    iterr(1)=iterr(1)+ksup(6)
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
      ZWAGON(kw,4)=zv                            ! vent méridien              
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
  write(NULOUT,*) 'WARNING - QSCATT pas de données'
else
  write(NULOUT,*); write(NULOUT,*) '*** QSCATT Nb d''obs selectionnees :',kobs-iobs0
endif
if(iterr(1)>0) write(NULOUT,'(a35,i8)') 'WARNING - Pb de bases sur BUFR : ',iterr(1)
call pbclose(NULOBI, iret)

IF (LHOOK) CALL DR_HOOK('BATOR_LBUFR_QSCAT',1,ZHOOK_HANDLE)

! - 7 - formats
!---------------------------------
801 format(/,'ERR : lecbufr_qscat  Pb ouverture ',/)
802 format(/,'ERR : lecbufr_qscat  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr_qscat  Pb lecture bus012 ',/)

END SUBROUTINE bator_lbufr_qscat

!========================================================================
