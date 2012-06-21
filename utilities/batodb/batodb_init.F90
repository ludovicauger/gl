!------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!-------------------------------------------------------------
!   batodb_initloc : initialisation des variables bator
!   batodb_initarp : initialisation des variables arpege
!   batodb_initdim : calcul des dimensions de tableaux
!   batodb_initslot : initialisation des valeurs de slot
!=============================================================

SUBROUTINE batodb_initloc

!-------------------------------------------------------------
!  Modifications
!
!  20/05/1999 : Puech D. : CY20 : NO1DVLV=43 (40)  NO1DVVA=7 (5)
!  20/07/1999 : Puech D. : mise a jour partie opt. loco pour tovs
!  29/07/1999 : Puech D. : init NCD1SOH   NCD1IS -> NCD1NIS
!  04/08/1999 : Puech D. : init NCD1NAT (atovs)
!      introduction LATPASS, LAT1DVA, LAT1DSL, LAT1DUL, LATBICO
!  27/10/1999 : Ph. Caille  util. TEMPDROPs, EUROPROFILs et PROFILERs
!  07/12/1999 : Ph. Caille  util. PILOTMOBILs
!  22/02/1999 : Puech D. : modif init ECTERO airep/tempe  temp/tempe
!-------------------------------------------------------------
! Modifications  ODB
!  18/01/2000 : Puech D. : utilisation des yom arpege
!         -> batodb_init, batodb_initarp
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMCST, ONLY : RPI, RD, RG
USE YOMCOCTP, ONLY : NSYNOP, NDRIBU, NSATOB, NAIREP, NTEMP, NPILOT, NPAOB
USE YOMCMA, ONLY : NRESUPD, NO1DVLV, NO1DVVA, NO1DVSLV, NO1DVLVS, NO1DVVAS, NO1DSLVS
USE YOMVNMB, ONLY : NVNUMB

implicit none
  REAL_B val
  INTEGER_M ij,jb,jh
  REAL_B v99
  REAL_B FSIGDZ  ! fonction

#include "batodb_namelist.h"

! - 0 -  declarations et initialisations
!--------------------------------------------

! unites logiques
   NULOUT   = 6     
   NULOBI   = 11
   NULFLN   = 13
   NULNAM   = 14

!--------NAMELIST ----------------------------------
! initialisation namelist
   LLPRINT=.false.

! lecture des namelist
   open (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED',ERR=901)
   read (NULNAM,NADIRS,ERR=902,END=903)
901 close (NULNAM)

!--------PASSIF/ACTIF-------------------------------
   IPACTIF(:) = 0 
   IPPASSIF(:) = 0
   IPPASSIF(NVNUMB( 6)) = 1   ! eau precipitable
   IPPASSIF(NVNUMB(34)) = 1   ! RR
   IPPASSIF(NVNUMB(45)) = 1   ! nebulosite totale
   IPPASSIF(NVNUMB(46)) = 1   ! quantite de neige

! valeurs manquantes
   NABSI    = 999999           !  input
   RABSI    = 1.7000E+38_JPRB  !  input
   NABSO    =  2147483647      ! output = nmdi
   RABSO    = -2147483647_JPRB ! output = rmdi

! constantes yomnumc
   RADIANS = RPI / 180.

! init yomdirs
   NRESUPD = 3
   NO1DVLV = 43; NO1DVVA = 7 ; NO1DVSLV = 16   ! tovs pre-processes
   NO1DVLVS = 40; NO1DVVAS = 7 ; NO1DSLVS = 15 ! ssmi

! constante interne liee a yomcst
   RCOEF = RD * LOG(10._JPRB) / RG

! tableaux et constantes atmosphere standard
! RATMSZ : altitude du changement de gradient vertical de temperature
! RATMSP : pression a cette altitude
! RATMST : temperature a cette meme altitude
! RDTDZ  : gradient vertical de temperature au-dessus de cette altitude
!-------------------------------------------------------------------
! calcul ratmst, ratmsp
!    ratmst(1)    = 288.15
!    ratmsp(1)    = 101325.
!    do j=1,JPNVAS-1
!     zzdt=rdtdz(j)
!     zzdz=ratmsz(j+1)-ratmsz(j)
!     if (zzdt.ne.0.) then
!       ratmst(j+1)=ratmst(j)+zzdt*zzdz
!       ratmsp(j+1)=ratmsp(j)*(1.+zzdt*zzdz/ratmst(j))**(-rg/rd/zzdt)
!     else
!       ratmst(j+1)=ratmst(j)
!       ratmsp(j+1)=ratmsp(j)*exp(-rg/rd/ratmst(j)*zzdz)
!     endif
!   enddo
!-------------------------------------------------------------------
   RATMSZ(1:9)=(/     0._JPRB,  11000._JPRB,  20000._JPRB,  32100._JPRB, &
     &            47400._JPRB,  51400._JPRB,  71700._JPRB,  85700._JPRB, &
     &           100000._JPRB /)
   RDTDZ(1:9) =(/  -6.5E-3_JPRB,       0._JPRB,    1.E-3_JPRB, &
     &             2.75E-3_JPRB,       0._JPRB, -2.75E-3_JPRB, &
     &            -1.97E-3_JPRB,       0._JPRB,       0._JPRB /)
   RATMST(1:9)=(/  288.15_JPRB , 216.65_JPRB , 216.65_JPRB, 228.75_JPRB, &
     &             270.825_JPRB, 270.825_JPRB, 215._JPRB  , 187.42_JPRB, &
     &             187.42_JPRB /)
   RATMSP(1:9)=(/  101325._JPRB             , 22632.84416564186_JPRB , 5475.256102080419_JPRB, &
     &                855.242499193597_JPRB,    104.993475601419_JPRB,   63.391525334372_JPRB, &
     &                  3.602902265547_JPRB,      0.333210677676_JPRB,    0.024586801041_JPRB /)

! niveaux satem
   PRSATEM7(1:8)=(/ 100000._JPRB, 70000._JPRB, 50000._JPRB, &
    &  30000._JPRB,  10000._JPRB,  5000._JPRB,  3000._JPRB, &
    &   1000._JPRB /)

! init pointeurs fichier oulan
   NCILET   =   12  ! longueur partie fixe entete obs (nb valeurs)
   NCILBO   =    5  ! longueur d'un wagon (nb valeurs)
   NCIRLN   =    1
   NCIOTP   =    2
   NCIOCH   =    3
   NCILAT   =    4
   NCILON   =    5
   NCIDAT   =    6
   NCIETM   =    7
   NCISID   =    8
   NCIALT   =    9
   NCINLV   =   10
   NCIRFL   =   11
   NCISTD   =   12
   NCIVNM   =    1
   NCIPPP   =    2
   NCIPRL   =    3
   NCIVAR   =    4
   NCIFLG   =    5

! init des tableaux statistiques
!-------------------------------------------------------------------
!  ref_stat( 1:10,2)=(/8.0,8.2,8.6,9.0,9.4,9.9,11.5,12.8,14.4,16.4/)
!  ref_stat(11:20,2)=(/17.7,19.2,22.6,25.,27.4,30.,33.,35.5,40. /)
!  do ji=1,JPNVS
!    ref_stat(ji,2)=RG * ref_stat(ji,2)
!    ref_stat(ji,5)=0.5 * (RD*ref_stat(ji,3)/ref_stat(ji,2))**2
!    ref_stat(ji,5)=REAL(NINT(ref_stat(ji,5)*100.)) * 0.01
!    ref_stat(ji,6)=ref_stat(ji,2)/ref_stat(ji,4)*ROMEGA)
!    ref_stat(ji,6)=REAL(NINT(ref_stat(ji,6)*0.0001)) * 10000.
!-------------------------------------------------------------------
   REF_STAT( 1:19,1)=(/100000._JPRB, 95000._JPRB, 90000._JPRB, &
     &     85000._JPRB, 80000._JPRB, 70000._JPRB, 60000._JPRB, &
     &     50000._JPRB, 40000._JPRB, 30000._JPRB, 25000._JPRB, &
     &     20000._JPRB, 15000._JPRB, 10000._JPRB,  7000._JPRB, &
     &      5000._JPRB,  3000._JPRB,  2000._JPRB,  1000._JPRB /)
   REF_STAT( 1:19,2)=(/  78.45_JPRB,  80.41_JPRB,  84.34_JPRB, &
     &      88.26_JPRB,  92.18_JPRB,  97.09_JPRB, 112.78_JPRB, &
     &     125.53_JPRB, 141.22_JPRB, 160.83_JPRB, 173.58_JPRB, &
     &     188.29_JPRB, 221.63_JPRB, 245.17_JPRB, 268.70_JPRB, &
     &     294.20_JPRB, 323.62_JPRB, 348.14_JPRB, 392.27_JPRB /)
   REF_STAT( 1:19,3)=(/   1.90_JPRB,   1.80_JPRB,   1.70_JPRB, &
     &       1.60_JPRB,   1.50_JPRB,   1.40_JPRB,   1.40_JPRB, &
     &       1.40_JPRB,   1.40_JPRB,   1.50_JPRB,   1.60_JPRB, &
     &       1.70_JPRB,   1.80_JPRB,   1.90_JPRB,   2.00_JPRB, & 
     &       2.10_JPRB,   2.20_JPRB,   2.30_JPRB,   2.40_JPRB /)
   REF_STAT( 1:19,4)=(/   2.50_JPRB,   2.50_JPRB,   2.50_JPRB, &
     &       2.60_JPRB,   2.70_JPRB,   2.80_JPRB,   3.20_JPRB, &
     &       3.50_JPRB,   3.90_JPRB,   4.20_JPRB,   4.40_JPRB, &
     &       4.60_JPRB,   4.60_JPRB,   4.60_JPRB,   4.60_JPRB, & 
     &       4.70_JPRB,   5.00_JPRB,   5.20_JPRB,   5.40_JPRB /)
   REF_STAT( 1:19,5)=(/  24.17_JPRB,  20.64_JPRB,  16.74_JPRB, &
     &      13.54_JPRB,  10.91_JPRB,   8.57_JPRB,   6.35_JPRB, &
     &       5.13_JPRB,   4.05_JPRB,   3.58_JPRB,   3.50_JPRB, &
     &       3.36_JPRB,   2.72_JPRB,   2.47_JPRB,   2.28_JPRB, & 
     &       2.10_JPRB,   1.90_JPRB,   1.80_JPRB,   1.54_JPRB /)
   REF_STAT( 1:19,6)=(/ 430000_JPRB, 440000_JPRB, 460000_JPRB, &
     &     470000_JPRB, 470000_JPRB, 480000_JPRB, 480000_JPRB, &
     &     490000_JPRB, 500000_JPRB, 530000_JPRB, 540000_JPRB, &
     &     560000_JPRB, 660000_JPRB, 730000_JPRB, 800000_JPRB, & 
     &     860000_JPRB, 890000_JPRB, 920000_JPRB,1000000_JPRB /)

   v99 = 9999.99_JPRB
   ECTERO(:,:,:,:) = v99
   val=8.0_JPRB * RG
   ECTERO(NSYNOP,1,1:5,1)=(/val,1.4_JPRB,2.0_JPRB,0.1_JPRB,1.5_JPRB /)   ! synop
   ECTERO(NSYNOP,2,1:5,1)=(/val,1.4_JPRB,3.0_JPRB,0.1_JPRB,1.5_JPRB /)   ! ship
   ECTERO(NDRIBU,1,1:5,1)=(/val,1.4_JPRB,3.0_JPRB,v99,1.5_JPRB /)        ! buoy
   ECTERO(NSATOB,1,3,1:19)=REF_STAT(1:19,4)*1.1_JPRB          ! Meteosat
   ECTERO(NSATOB,2,3,1:19)=REF_STAT(1:19,4)*1.1_JPRB          ! Goes
   ECTERO(NSATOB,3,3,1:19)=REF_STAT(1:19,4)*1.3_JPRB          ! sat. japonais
   ECTERO(NSATOB,4,3,1:19)=REF_STAT(1:19,4)*1.4_JPRB          ! sat. indien
   ECTERO(NSATOB,5,3,1:19)=REF_STAT(1:19,4)*1.5_JPRB          ! autre
   ECTERO(NAIREP,1,3, 1:19)=(/ 2.5_JPRB, 2.5_JPRB, 2.5_JPRB, 2.6_JPRB, &  ! airep vent
     &     2.7_JPRB, 2.8_JPRB, 3.2_JPRB, 3.4_JPRB, 3.8_JPRB, 4.0_JPRB, &
     &     4.1_JPRB, 4.2_JPRB, 4.2_JPRB, 4.2_JPRB, 4.2_JPRB, 4.3_JPRB, &
     &     4.6_JPRB, 4.8_JPRB, 5.0_JPRB /)
   ECTERO(NAIREP,1,2, 1:19)=(/ 1.9_JPRB, 1.8_JPRB, 1.7_JPRB, 1.6_JPRB, &  ! airep tempe
     &     1.5_JPRB, 1.4_JPRB, 1.4_JPRB, 1.4_JPRB, 1.4_JPRB, 1.5_JPRB, & 
     &     1.6_JPRB, 1.7_JPRB, 1.8_JPRB, 1.9_JPRB, 2.0_JPRB, 2.1_JPRB, &
     &     2.2_JPRB, 2.3_JPRB, 2.4_JPRB /)
     ECTERO(NAIREP,1,2,1:19) = ECTERO(NAIREP,1,2,1:19) / 1.1_JPRB
   ECTERO(NTEMP,1,3, 1:19) =(/ 2.3_JPRB, 2.3_JPRB, 2.3_JPRB, 2.4_JPRB, &  ! temp vent
     &     2.5_JPRB, 2.5_JPRB, 2.8_JPRB, 3.0_JPRB, 3.3_JPRB, 3.6_JPRB, &
     &     3.7_JPRB, 3.8_JPRB, 3.8_JPRB, 3.8_JPRB, 3.8_JPRB, 3.9_JPRB, &
     &     4.1_JPRB, 4.3_JPRB, 4.5_JPRB /)
   ECTERO(NTEMP,1,2, 1:19 )=(/ 1.7_JPRB, 1.6_JPRB, 1.5_JPRB, 1.4_JPRB, &  ! temp tempe
     &     1.4_JPRB, 1.3_JPRB, 1.3_JPRB, 1.3_JPRB, 1.3_JPRB, 1.4_JPRB, &
     &     1.5_JPRB, 1.5_JPRB, 1.6_JPRB, 1.6_JPRB, 1.6_JPRB, 1.7_JPRB, &
     &     1.8_JPRB, 1.9_JPRB, 2.0_JPRB /)
     ECTERO(NTEMP,1,2,1:19) = ECTERO(NTEMP,1,2,1:19) / 1.2_JPRB
   ECTERO(NTEMP,1,1, 1:19)=(/  8.0_JPRB,  8.2_JPRB,  8.6_JPRB, &          ! temp geop
     &   9.0_JPRB,  9.4_JPRB,  9.9_JPRB, 11.4_JPRB, 12.7_JPRB, &
     &  14.0_JPRB, 16.0_JPRB, 15.7_JPRB, 17.2_JPRB, 20.1_JPRB, &
     &  22.0_JPRB, 24.4_JPRB, 27.0_JPRB, 30.0_JPRB, 31.5_JPRB, &
     &  36.0_JPRB /)
   ECTERO(NTEMP,1,1,1:JPNVS)=ECTERO(NTEMP,1,1,1:JPNVS)*RG
   ECTERO(NTEMP,1,4,1:JPNVS) = 0.12_JPRB                           ! temp hum relative
   ECTERO(NPILOT,1,3,1:JPNVS) = ECTERO(NTEMP,1,3,1:JPNVS)     ! pilot
   ECTERO(NPAOB,2,1,1) = 8.0 * RG                            ! cyclone sur NPABCD

   ETEOST = v99
   ij = 0
   do jb = 1,JPNVS-1
   do jh = jb+1, JPNVS
     ij = ij + 1
     ETEOST(ij) = 1.5_JPRB * FSIGDZ (REF_STAT(jb,2),REF_STAT(jh,2), &
    &  LOG(REF_STAT(jb,1)),LOG(REF_STAT(jh,1)),REF_STAT(jh,5))
   enddo
   enddo
   ETEOST(1:7)=(/ 69._JPRB, 32._JPRB, 40._JPRB, 49._JPRB, 23._JPRB, &
     &            16._JPRB, 18._JPRB /)
   ETEOST(1:7)=ETEOST(1:7)*RG

   ETEOHU(1:3)=(/ 0.20_JPRB, 0.17_JPRB, 0.14_JPRB /)

! impression eventuelle des initialisations
!-------------------------------------------------------------------
  if( LLPRINT ) call IMPR_INIT

! init des tableaux pointeurs, compteurs de donnees
!-------------------------------------------------------------------
  INBOTP(:) = 0    ! nb d'obs par type d'obs

RETURN

!---------- Gestion des erreurs ------------------
902  WRITE(NULOUT,'(''batodb_init : namelist - erreur de lecture '')')
     STOP 1

903  WRITE(NULOUT,'(''batodb_init : namelist - fin de fichier sans NADIRS '')')
     STOP 1

RETURN
END SUBROUTINE batodb_initloc

!===============================================================================

SUBROUTINE batodb_initdim(KNLVT)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!   KNLVT : nb de wagons
!-------------------------------------------------------------
! Modifications  ODB
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, IOBIN, IADRO, NCIOCH, &
 & NCINLV, NCILBO, NCIOTP, NCIVNM, NCILET, ZDATALOC
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2, NGTHRB, NSRSCD, NATSCD, &
 & NTEMP, NSHTCD, NROCSH
USE YOMVNMB, ONLY : NVNUMB
implicit none

  INTEGER_M, INTENT(OUT) :: KNLVT
  INTEGER_M :: jobs, jw, inlv, icodmes, inws, iovnm, iadw, iotp, isst

  KNLVT = 0

  do jobs=1,INBOBS
    inlv = IOBIN(IADRO(jobs)+NCINLV)
    icodmes = mod( IOBIN(IADRO(jobs)+NCIOCH) , 1000 )
    inws = 0

    if ( icodmes /= NGTHR1 .AND. icodmes /= NGTHR2 .AND. &
     &  icodmes /= NGTHRB ) THEN
      do jw=1,inlv
        iadw  = IADRO(jobs) + NCILET + (jw-1)*NCILBO
        iovnm = IOBIN(iadw+NCIVNM)
        if ( iovnm == NVNUMB( 1) .or. iovnm == NVNUMB( 2) .or. &
     &       iovnm == NVNUMB(56) .or. iovnm == NVNUMB(62)    ) &
     &    inws = inws + 1
      enddo
    else
      inlv = inlv - 3
    endif

! verif pour sst
    isst=0
    iotp = IOBIN(IADRO(jobs)+NCIOTP)
    if ((icodmes == NSRSCD).or.(icodmes == NATSCD).or. &
     ((iotp == NTEMP).and.(icodmes /= NSHTCD).and.(icodmes /= NROCSH))) then
      do jw=1,inlv
        iadw  = IADRO(jobs) + NCILET + (jw-1)*NCILBO
        if (IOBIN(iadw+NCIVNM) == NVNUMB(12)) isst=1
      enddo
    endif

    ZDATALOC(jobs,1) = inlv + inws
    ZDATALOC(jobs,6) = isst

    KNLVT = KNLVT + inlv + inws
  enddo

RETURN
END SUBROUTINE batodb_initdim

!=============================================================

SUBROUTINE batodb_initslot(koadro,ktslot)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  arguments
!     koadro : adresses
!     ktslot : tslot
!-------------------------------------------------------------
! Modifications  ODB
!-------------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, INBSLOT, NDATE, NRESO, IOBIN, &
 &     NCIDAT, NCIETM, NULOUT
USE yomglp, only : NANDAT, NANTIM
implicit none

  INTEGER, INTENT(IN) :: koadro(INBOBS)
  INTEGER, INTENT(OUT) :: ktslot(INBOBS)
  INTEGER j
  INTEGER itdate(INBOBS), itheure(INBOBS), itsl(0:INBSLOT,2)
  logical flag60sec(INBOBS)

  if (INBSLOT == 1) then
    ktslot(:)=1
    RETURN
  elseif (INBSLOT /= 7) then
    write(NULOUT,*) ' ERR : batodb_initslot : Nb slot = ',INBSLOT
    stop 1
  endif

! initialisation itsl   cf to_odb.F90
  NANDAT = NDATE
  NANTIM = NRESO*10000
  itsl(:,:)=0
  open(55,fILE='ficdate')
  do j=0,INBSLOT
    read(55,'(i8,i6)') itsl(j,1),itsl(j,2)
  enddo    
  close(55)

  do j=1,INBOBS
    itdate(j)=IOBIN(koadro(j)+NCIDAT)
    itheure(j)=IOBIN(koadro(j)+NCIETM)
    ktslot(j)=1
    flag60sec(j)=.false.
  enddo

  call tslotdb(INBOBS,itdate,itheure,ktslot,INBSLOT,itsl,flag60sec)

RETURN
END SUBROUTINE batodb_initslot

!=============================================================

SUBROUTINE batodb_initsoh(kcd1soh)

  INTEGER, INTENT(OUT) :: kcd1soh
  INTEGER :: j

! initialisation pour tovs  pre-processes
!----------------------------------------
  kcd1soh = 0
  do j=0,5
    kcd1soh = IBSET(kcd1soh,j)
  enddo

! initialisation pour ssmi
!----------------------------------------
  do j=10,14
    kcd1soh = IBSET(kcd1soh,j)
  enddo

! initialisation pour tovs  brut
!----------------------------------------
  kcd1soh = IBSET(kcd1soh,20)
  kcd1soh = IBSET(kcd1soh,21)
  kcd1soh = IBSET(kcd1soh,25)

RETURN
END SUBROUTINE batodb_initsoh

!=============================================================
