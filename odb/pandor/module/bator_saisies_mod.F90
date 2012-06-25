MODULE BATOR_SAISIES_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_saisieloco   
!     bator_saisiewagons
!     bator_saisiesigmao
!     bator_saisieddr
!     bator_saisielndiap, bator_saisielndiapw
!     bator_saisielnloc, bator_saisielnlocw
!=============================================================

CONTAINS

SUBROUTINE bator_saisieloco

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!   ZDATALOC : (jobs,i)
!-------------------------------------------------------------
! Modifications  ODB
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Payan       12-Dec-2008 CY35T2 SubCenter added for Scatt
!-------------------------------------------------------------

USE YOMCOCTP, ONLY : NGTHRB, NSYNOP, NAIREP, NSATOB, &
 & NDRIBU, NTEMP, NPILOT, NSATEM, NSTB87, NTYPHO, NSCATT, &
 & NLIMB, NGPSRO
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, itypspe, idivers
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - caracteristique de l'obs NCMOCH
!=========================================================

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',0,ZHOOK_HANDLE)

boucle_obs : do jobs=1,INBOBS
  iotp    = int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  itypspe = mod( int(ZENT(jobs,NCIOCH))/1000 , 1000 )
  idivers = int(ZENT(jobs,NCIOCH))/1000000

  ZDATALOC(jobs,2) = icodmes

  if ( (iotp == NSYNOP).or.(iotp == NDRIBU).or.(iotp == NTEMP).or. &
     & (iotp == NPILOT) ) then  
    ZDATALOC(jobs,3) = itypspe                ! type station
    ZDATALOC(jobs,4) = ZDATALOC(jobs,8)
    ZDATALOC(jobs,5) = idivers    ! gps sol 
  elseif (iotp == NAIREP ) then
    ZDATALOC(jobs,3) = mod(itypspe,10)  ! systeme de navigation
    ZDATALOC(jobs,4) = itypspe/10       ! phase de vol
  elseif (iotp == NSATOB ) then
    ZDATALOC(jobs,3) = itypspe            ! code producteur
    ZDATALOC(jobs,4) = mod(idivers,10)    ! methode de calcul des vents
  elseif (iotp == NSATEM ) then
    ZDATALOC(jobs,8) = ZENTSUP(jobs,1) ! sensor
    if (CLSID(jobs)(6:8) == '784') ZDATALOC(jobs,8) = 11
    ZDATALOC(jobs,3) = itypspe     ! code producteur
  elseif ( icodmes == NTYPHO) then     ! (paob)
    ZDATALOC(jobs,3) = itypspe     ! code producteur
  elseif (iotp == NSCATT ) then
    ZDATALOC(jobs,3) = itypspe            ! code producteur
    ZDATALOC(jobs,4) = mod(idivers,10)    ! code sous-producteur (EARS Ascat=1 sinon =0)
  elseif ( iotp == NLIMB .and. icodmes == NGPSRO) then ! (gpsro)
    ZDATALOC(jobs,4) = ZENTSUP(jobs,4) ! gpsro QC flag
  endif

enddo boucle_obs

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELOCO',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_saisieloco

!=============================================================

SUBROUTINE bator_saisieddr(KTNBDATA)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE BATOR_IMPR_MOD
USE YOMCOCTP, ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU,  NTEMP, NPILOT, &
 & NSATEM,  NPAOB, NSCATT, NSRSCD, NATSCD, NSHSCD, NABSCD, NSHRED,   &
 & NATSHS, NSYRCD, NAIRCD, NAMDAR, NACARS, NSTBCD, NSTB86, NDRBCD,   &
 & NBATHY, NTESAC, NLDTCD, NSHTCD, NMBTMP, NTDROP, NLDPCD, NSHPCD,   &
 & NSTMCD, NGTHRB, NWPPCD, NEWPPCD, NMBPLT, NRADOH, NSTB87, NRADAR,  &
 & NSSMI, NLIMB, NPGPS
USE YOMCMDDR
USE PARDIMO, ONLY : JPNOTP
USE PARCMA, ONLY : JPXSATS
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), INTENT(OUT) :: KTNBDATA(INBPOOL,JPNOTP,6)
INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, jsat, j, iindic, ipool, jotp
INTEGER(KIND=JPIM) :: itnbsat(JPXSATS,2), itnbtot(JPNOTP,6)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',0,ZHOOK_HANDLE)
KTNBDATA(:,:,:) = 0
itnbsat(:,:) = 0

! - 1 - decomptes des donnees
!-------------------------------------------------------------

boucle_obs_1 : do jobs=1,INBOBS
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  iotp = int(ZENT(jobs,NCIOTP))
  ipool = int(ZDATALOC(jobs,6))

! - 1.1 - traitement des NSYNOP
!.............................................................
  if (iotp == NSYNOP) then
    KTNBDATA(ipool,NSYNOP,1) = KTNBDATA(ipool,NSYNOP,1) + 1
    if ((icodmes == NSRSCD).or.(icodmes == NATSCD)) then
      KTNBDATA(ipool,NSYNOP,2) = KTNBDATA(ipool,NSYNOP,2) + 1
    elseif ((icodmes == NSHSCD).or.(icodmes == NABSCD).or. &
       & (icodmes == NSHRED).or.(icodmes == NATSHS) ) then  
      KTNBDATA(ipool,NSYNOP,3) = KTNBDATA(ipool,NSYNOP,3) + 1
    elseif (icodmes == NSYRCD ) then
      KTNBDATA(ipool,NSYNOP,4) = KTNBDATA(ipool,NSYNOP,4) + 1
    elseif (icodmes == NRADOH ) then
      KTNBDATA(ipool,NSYNOP,5) = KTNBDATA(ipool,NSYNOP,5) + 1
    elseif (icodmes == NPGPS ) then
      KTNBDATA(ipool,NSYNOP,6) = KTNBDATA(ipool,NSYNOP,6) + 1
    endif

! - 1.2 - traitement des NAIREP
!.............................................................
  elseif (iotp == NAIREP) then
    KTNBDATA(ipool,NAIREP,1) = KTNBDATA(ipool,NAIREP,1) + 1
    if (icodmes == NAIRCD) then
      KTNBDATA(ipool,NAIREP,2) = KTNBDATA(ipool,NAIREP,2) + 1
    elseif (icodmes == NAMDAR) then
      KTNBDATA(ipool,NAIREP,3) = KTNBDATA(ipool,NAIREP,3) + 1
    elseif (icodmes == NACARS) then
      KTNBDATA(ipool,NAIREP,4) = KTNBDATA(ipool,NAIREP,4) + 1
    endif

! - 1.3 - traitement des NSATOB
!.............................................................
  elseif (iotp == NSATOB) then
    KTNBDATA(ipool,NSATOB,1) = KTNBDATA(ipool,NSATOB,1) + 1
    if (icodmes == NSTBCD) then
      KTNBDATA(ipool,NSATOB,2) = KTNBDATA(ipool,NSATOB,2) + 1
    elseif (icodmes == NSTB86) then
      KTNBDATA(ipool,NSATOB,3) = KTNBDATA(ipool,NSATOB,3) + 1
    elseif (icodmes == NSTB87) then
      KTNBDATA(ipool,NSATOB,4) = KTNBDATA(ipool,NSATOB,4) + 1
    endif

! - 1.4 - traitement des NDRIBU
!.............................................................
  elseif (iotp == NDRIBU) then
    KTNBDATA(ipool,NDRIBU,1) = KTNBDATA(ipool,NDRIBU,1) + 1
    if (icodmes == NDRBCD) then
      KTNBDATA(ipool,NDRIBU,2) = KTNBDATA(ipool,NDRIBU,2) + 1
    elseif (icodmes == NBATHY) then
      KTNBDATA(ipool,NDRIBU,3) = KTNBDATA(ipool,NDRIBU,3) + 1
    elseif (icodmes == NTESAC) then
      KTNBDATA(ipool,NDRIBU,4) = KTNBDATA(ipool,NDRIBU,4) + 1
    endif

! - 1.5 - traitement des NTEMP
!.............................................................
  elseif (iotp == NTEMP) then
    KTNBDATA(ipool,NTEMP,1) = KTNBDATA(ipool,NTEMP,1) + 1
    if (icodmes == NLDTCD) then
      KTNBDATA(ipool,NTEMP,2) = KTNBDATA(ipool,NTEMP,2) + 1
    elseif (icodmes == NSHTCD) then
      KTNBDATA(ipool,NTEMP,3) = KTNBDATA(ipool,NTEMP,3) + 1
    elseif (icodmes == NMBTMP) then
      KTNBDATA(ipool,NTEMP,4) = KTNBDATA(ipool,NTEMP,4) + 1
    elseif (icodmes == NTDROP) then
      KTNBDATA(ipool,NTEMP,5) = KTNBDATA(ipool,NTEMP,5) + 1
    endif

! - 1.6 - traitement des NPILOT
!.............................................................
  elseif (iotp == NPILOT) then
    KTNBDATA(ipool,NPILOT,1) = KTNBDATA(ipool,NPILOT,1) + 1
    if ( icodmes == NLDPCD ) then
      KTNBDATA(ipool,NPILOT,2) = KTNBDATA(ipool,NPILOT,2) + 1
    elseif (icodmes == NSHPCD) then
      KTNBDATA(ipool,NPILOT,3) = KTNBDATA(ipool,NPILOT,3) + 1
    elseif (icodmes == NWPPCD) then
      KTNBDATA(ipool,NPILOT,4) = KTNBDATA(ipool,NPILOT,4) + 1
    elseif (icodmes == NEWPPCD) then
      KTNBDATA(ipool,NPILOT,5) = KTNBDATA(ipool,NPILOT,5) + 1
    elseif (icodmes == NMBPLT) then
      KTNBDATA(ipool,NPILOT,6) = KTNBDATA(ipool,NPILOT,6) + 1
    endif

! - 1.7 - traitement des NSATEM
!.............................................................
  elseif (iotp == NSATEM) then
    read(CLSID(jobs)(6:8),'(i3)') iindic
    blsat : do jsat=1,JPXSATS
      if( (itnbsat(jsat,1) /= 0).and.(iindic == itnbsat(jsat,1)).or. &
         & (itnbsat(jsat,1) == 0) ) then  
        itnbsat(jsat,1) = iindic
        itnbsat(jsat,2) = itnbsat(jsat,2) + 1
        exit blsat
      endif
    enddo blsat
    KTNBDATA(ipool,NSATEM,1) = KTNBDATA(ipool,NSATEM,1) + 1
    if (icodmes == NGTHRB ) then                  
      if ( int(ZDATALOC(jobs,8)) /= 11 ) then  ! pas airs   sensor=11
        KTNBDATA(ipool,NSATEM,2) = KTNBDATA(ipool,NSATEM,2) + 1
      else
        KTNBDATA(ipool,NSATEM,3) = KTNBDATA(ipool,NSATEM,3) + 1
      endif
    elseif ( icodmes == NSSMI ) then
      KTNBDATA(ipool,NSATEM,4) = KTNBDATA(ipool,NSATEM,4) + 1
    endif

! - 1.8 - traitement des NPAOB
!.............................................................
  elseif (iotp == NPAOB) then
    KTNBDATA(ipool, NPAOB,1) = KTNBDATA(ipool, NPAOB,1) + 1

! - 1.9 - traitement des NSCATT
!.............................................................
  elseif (iotp == NSCATT) then
    KTNBDATA(ipool,NSCATT,1) = KTNBDATA(ipool,NSCATT,1) + 1

! - 1.10 - traitement des NRADAR
!.............................................................
  elseif (iotp == NRADAR) then
    KTNBDATA(ipool,NRADAR,1) = KTNBDATA(ipool,NRADAR,1) + 1

! - 1.11 - traitement des NLIMB 
!.............................................................
  elseif (iotp == NLIMB) then
    KTNBDATA(ipool,NLIMB,1) = KTNBDATA(ipool,NLIMB,1) + 1

  else
    write(BATOUT,*)  'Decompte : donnee inconnue obstype-codetype',iotp,icodmes

  endif

enddo boucle_obs_1

! - 2 - impressions                       
!-------------------------------------------------------------

! - 2.1 - impressions  categorie satem                     
!.............................................................
if ( sum(KTNBDATA(:,NSATEM,2)) >= 1 ) then   ! affichage tovs-brut
  write(BATOUT,212)
  do jsat=1,JPXSATS
    if (itnbsat(jsat,2) /= 0) &
     & write(BATOUT,210) itnbsat(jsat,1:2)  
  enddo
endif
if ( sum(KTNBDATA(:,NSATEM,3)) >= 1 ) then   ! affichage airs
  write(BATOUT,213)
  do jsat=1,JPXSATS
    if (itnbsat(jsat,2) /= 0) &
     & write(BATOUT,210) itnbsat(jsat,1:2)  
  enddo
endif
if ( sum(KTNBDATA(:,NSATEM,4)) >= 1 ) then   ! affichage ssmi
  write(BATOUT,214)
  do jsat=1,JPXSATS
    if (itnbsat(jsat,2) /= 0) &
     & write(BATOUT,210) itnbsat(jsat,1:2)  
  enddo
endif

! - 2.1 - impressions  generales
!.............................................................
do jotp=1,JPNOTP
  do j=1,6
    itnbtot(jotp,j)=sum(KTNBDATA(1:INBPOOL,jotp,j))
  enddo
enddo
call bator_imprdata(itnbtot)

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIEDDR',1,ZHOOK_HANDLE)
RETURN

! Formats
!----------------------------------------------------------
210 format(7x,I3,5x,4I10,I12)
212 format(//,'  observations TOVS-brut de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    
213 format(//,'  observations AIRS de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    
214 format(//,'  observations SSMI de la categorie NSATEM',/,1x, &
 & 70('-'),/,4x,'indicatif',4x,'nb d''observations')    

END SUBROUTINE bator_saisieddr

!=============================================================

SUBROUTINE bator_saisielndiap(kobs,kotp,kcodmes,klndiap)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  arguments
!-------------------------------------------------------------

USE YOMCOCTP, ONLY : NSYNOP, NTEMP
USE YOMVNMB, ONLY : NVNUMB
implicit none

INTEGER(KIND=JPIM), INTENT(IN)  :: kobs, kotp, kcodmes
INTEGER(KIND=JPIM), INTENT(OUT) :: klndiap(JPMXVNM)
INTEGER(KIND=JPIM) :: icmd, jst, ival
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',0,ZHOOK_HANDLE)
klndiap(:) = 0

! - I.2.2.1 -  cas des NSATOB
!..............................
!                            positions   identifiants   typins
!  satellites    Meteosat 7       0           054         62
!                Meteosat 5      63           052         62
!                GMS            140           152         68      
!                GOES 10       -135           254         60
!                GOES  8        -75           252         60

! - I.2.2.8 -  gestion liste noire
!.................................

if ( NBLNDIAP(kotp) > 0 ) then
  do jst=1,sum(NBLNDIAP(:))
    select case (kcodmes)
    case (14)    ; icmd=11    ! anciennes LN   SYNOP=11 ou 14
    case (24)    ; icmd=21    ! anciennes LN   SHIP =21 ou 24
    case default ; icmd=kcodmes
    end select
    ival=-1
    if (LN_DIAP(jst)%code == 'PROF') ival=jst
    if ( (CLSID(kobs) == LN_DIAP(jst)%cident).and. &
       & ((kcodmes == LN_DIAP(jst)%icodmes).or.(icmd == LN_DIAP(jst)%icodmes)) ) then  
      klndiap( LN_DIAP(jst)%ivarno ) = ival
      if ( kotp == NSYNOP ) then     !------- SYNOP -------------
        if ( LN_DIAP(jst)%ivarno == NVNUMB(10) ) then      ! temp 2m
          klndiap( NVNUMB( 7) ) = ival    ! hum 2m
          klndiap( NVNUMB(63) ) = ival    ! hum spec.
        elseif ( LN_DIAP(jst)%ivarno == NVNUMB(7) ) then  ! hum 2m
          klndiap( NVNUMB(63) ) = ival
        endif
      elseif ( kotp == NTEMP ) then !------- NTEMP -------------
        if ( LN_DIAP(jst)%ivarno == NVNUMB(3) ) then       ! geop.
          klndiap( NVNUMB( 5) ) = ival    ! hum
          klndiap( NVNUMB( 8) ) = ival    ! temp
          klndiap( NVNUMB( 9) ) = ival    ! temp pt de rosee
          klndiap( NVNUMB(58) ) = ival    ! hum. de couche
          klndiap( NVNUMB(63) ) = ival    ! hum spec.
        elseif ( LN_DIAP(jst)%ivarno == NVNUMB(8) ) then  ! temp
          klndiap( NVNUMB( 5) ) = ival
          klndiap( NVNUMB(63) ) = ival
        elseif ( LN_DIAP(jst)%ivarno == NVNUMB(5) ) then  ! hum
          klndiap( NVNUMB(63) ) = ival
        endif
      endif
    endif
  enddo
endif

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAP',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_saisielndiap

!=====================================================================

SUBROUTINE bator_saisielndiapw(klndiap,kw,klndiapw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     klndiap  : numero dans LN_DIAP
!     kw : numero de wagon
!  output  
!     klndiapw : -1=noir listage    1=forcage    0=rien

!-------------------------------------------------------------

USE YOMDB

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: klndiapw
INTEGER(KIND=JPIM), INTENT(IN) :: klndiap, kw
INTEGER(KIND=JPIM) :: j, inb
REAL(KIND=JPRB) :: zval
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',0,ZHOOK_HANDLE)
klndiapw = 0
inb=int(LN_DIAP(klndiap)%vref(1))

select case (LN_DIAP(klndiap)%code)
case ('PROF')  ! RS/pilot uniquement 
  zval = ROBODY(kw,MDBPPP)/100.
  blmoins : do j=1,inb+1  ! nb de niveaux de pression
    if(zval >= LN_DIAP(klndiap)%vref(j+1)) then
      if (LN_DIAP(klndiap)%vref(inb+1+j) == 1) klndiapw = -1
      exit blmoins
    else
      if (LN_DIAP(klndiap)%vref(inb+1+j+1) == 1) klndiapw = -1
    endif
  enddo blmoins
end select

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNDIAPW',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_saisielndiapw

!=====================================================================

SUBROUTINE bator_saisielnloc(kaction,kotp,kcodmes,kcsid,kprod,ktlnloc)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!    ktlnloc     0 : aucune action 
!               <1 : action au niveau de l'obs ou tout les wagons
!                      abs = numero dans LN_LOC
!               >1 : action au niveau du wagon - numero dans LN_LOC
!    ktlnloc(:) numero ligne correspondant a l'obs
!-------------------------------------------------------------

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: ktlnloc(NBLOCMAX) 
INTEGER(KIND=JPIM), INTENT(IN) :: kaction, kotp, kcodmes, kprod
CHARACTER (LEN = 8), INTENT(IN) :: kcsid

INTEGER(KIND=JPIM) :: jst,il ,i1,i2,i3
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',0,ZHOOK_HANDLE)
ktlnloc(:)=0
il=1
if ( NBLNLOC(kaction+2) > 0 ) then
  blln : do jst=1,sum(NBLNLOC) 
    i1=LN_LOC(jst)%iotp+LN_LOC(jst)%icodmes*100
    i2=kotp+kcodmes*100 ; i3=kotp
    if ((i1 == i2) .or. (i1==i3)) then
      if ((LN_LOC(jst)%cident == '').or.(adjustl(LN_LOC(jst)%cident) == adjustl(kcsid))) then
        if ((LN_LOC(jst)%iprod == 0).or.(LN_LOC(jst)%iprod == kprod)) then
          ktlnloc(il)=jst
          if (LN_LOC(jst)%ivarno == -999) ktlnloc(il)=-jst ! tous les wagons
          il=il+1 ! gestion lignes multiples
        endif
      endif
    endif
  enddo blln
endif

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOC',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_saisielnloc

!=====================================================================

SUBROUTINE bator_saisielnlocw(ktlnloc,kvnm,kobs,vppp,klnlocw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001
!  input
!     ktlnloc    0 : aucune action 
!               <1 : action au niveau de l'obs soit tous les wagons
!                      abs = numero dans LN_LOC
!     kvnm : type de variable  ou   sensor pour NSATEM
!     kobs : numero de l'obs
!     vppp : valeur ROBODY(kobs,MDBPPP)
!  output  
!     klnlocw : -1=noir listage    1=forcage    0=rien

!     klnpos
!-------------------------------------------------------------

USE YOMDB

implicit none

INTEGER(KIND=JPIM), INTENT(OUT) :: klnlocw
REAL(KIND=JPRB), INTENT(IN) :: vppp
INTEGER(KIND=JPIM), INTENT(IN) :: ktlnloc(NBLOCMAX), kvnm, kobs
INTEGER(KIND=JPIM) :: j, iln, ilnpos, inb, jl, ilnw
REAL(KIND=JPRB) :: zlat, zlon
LOGICAL, SAVE :: print=.true.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',0,ZHOOK_HANDLE)
klnlocw=-999
do jl=1,NBLOCMAX
  if (ktlnloc(jl) == 0) then
    if(LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
    RETURN
  endif
  ilnpos = ktlnloc(jl)
  ilnw = -999

  iln=iabs(ilnpos)

  select case (LN_LOC(iln)%code)
  case ('')
    if ( ilnpos < 0 ) then  ! tous les wagons
      ilnw = LN_LOC(iln)%iaction
    else
      if (LN_LOC(iln)%ivarno == kvnm) ilnw=LN_LOC(iln)%iaction
    endif
  case ('PPPP')
    blppp : do j=1,20
      if (LN_LOC(iln)%vref(j) == 0) exit blppp
      if (LN_LOC(iln)%vref(j) == vppp) then
        ilnw=LN_LOC(iln)%iaction
        exit blppp
      endif
    enddo blppp
  case ('ZONA')
    zlat = ZENT(kobs,NCILAT)
    zlon = ZENT(kobs,NCILON)
    if ( (zlat > LN_LOC(iln)%vref(1)).and.(zlat < LN_LOC(iln)%vref(2)).and. &
       & (zlon > LN_LOC(iln)%vref(3)).and.(zlon < LN_LOC(iln)%vref(4)) )  &
       &   ilnw=LN_LOC(iln)%iaction
  case ('ZONB')
    zlat = ZENT(kobs,NCILAT)
    zlon = ZENT(kobs,NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
     & (zlon < LN_LOC(iln)%vref(3)).or.(zlon > LN_LOC(iln)%vref(4)) )  &
     & ilnw=LN_LOC(iln)%iaction  
  case ('ZONC')
    zlat = ZENT(kobs,NCILAT)
    zlon = ZENT(kobs,NCILON)
    if ( (zlat < LN_LOC(iln)%vref(1)).or.(zlat > LN_LOC(iln)%vref(2)).or. &
     & ((zlon > LN_LOC(iln)%vref(3)).and.(zlon < LN_LOC(iln)%vref(4))) )  &
     & ilnw=LN_LOC(iln)%iaction  
  case ('TOVS')
    if (LN_LOC(iln)%ivarno == kvnm) then
      bltovs : do j=1,20
        if (LN_LOC(iln)%vref(j) == 0) exit bltovs
        if (LN_LOC(iln)%vref(j) == vppp) then
          ilnw=LN_LOC(iln)%iaction
          exit bltovs 
        endif
      enddo bltovs
    endif
  case ('PROF')
    inb=int(LN_LOC(iln)%vref(1))
    if (LN_LOC(iln)%vref(2) > LN_LOC(iln)%vref(3)) then  ! RS/pilot
      blmoins : do j=1,inb  ! nb de niveaux de pression
        ilnw=-999
        if(vppp >= LN_LOC(iln)%vref(j+1)) then
          if (LN_LOC(iln)%vref(inb+1+j) == 1) ilnw=LN_LOC(iln)%iaction
          exit blmoins
        else
          if (LN_LOC(iln)%vref(inb+1+j+1) == 1) ilnw=LN_LOC(iln)%iaction
        endif
      enddo blmoins
    else
      blplus : do j=1,inb  ! nb de niveaux de pression
        ilnw=-999
        if(vppp <= LN_LOC(iln)%vref(j+1)) then
          if (LN_LOC(iln)%vref(inb+1+j) == 1) ilnw=LN_LOC(iln)%iaction
          exit blplus
        else 
          if (LN_LOC(iln)%vref(inb+1+j+1) == 1) ilnw=LN_LOC(iln)%iaction
        endif
      enddo blplus
    endif
  end select

  if (ilnw /= -999) then     ! gestion des actions 
    if (klnlocw == -999) then
      klnlocw = ilnw
    else
      if (klnlocw /= ilnw) then   ! 2 actions differentes 
        klnlocw=min(klnlocw,ilnw)
        !  si forcage  write(BATOUT,802) iln
        if (print) write(BATOUT,801) kvnm,abs(ilnpos)+5
        print=.false.
      endif
    endif
  endif

enddo

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIELNLOCW',1,ZHOOK_HANDLE)
RETURN

801  format(/,' Warning : double action sur LISTE_LOC : varno ',i3,' ligne ',i3,/)
802  format(/,' Warning : Incoherence sur LISTE_LOC : ',i3,/)

END SUBROUTINE bator_saisielnlocw

!===============================================================================

SUBROUTINE bator_saisieradsta

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2004
!--------------------------------------------------------------------------------------

implicit none
INTEGER(KIND=JPIM) :: ival, j, jj, ind, ios
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIERADSTA',0,ZHOOK_HANDLE)

open (NULOBI,FILE='radar_station',FORM='FORMATTED',STATUS='OLD',IOSTAT=ios)
if (ios == 0) then
  read (NULOBI,*,ERR=902) ival,ival
  JPXRADS=JPXRADS+1
  100 continue
    read (NULOBI,*,ERR=902,END=200)                          &
      TREF_RADAR(JPXRADS)%ident,TREF_RADAR(JPXRADS)%type,    &
      TREF_RADAR(JPXRADS)%lat,TREF_RADAR(JPXRADS)%lon,       &
      TREF_RADAR(JPXRADS)%stalt,TREF_RADAR(JPXRADS)%antenht, &
      TREF_RADAR(JPXRADS)%beamwidth, TREF_RADAR(JPXRADS)%frequency
    JPXRADS=JPXRADS+1
    go to 100
  200 continue
  close(NULOBI)
  JPXRADS=JPXRADS-1
else
  write(BATOUT,'(''bator_saisieradsta : pas de fichier radar_station '')')
endif

! gestion de l'unicité 
ind=1 
do j=2,JPXRADS
  do jj=1,ind
    if (int(TREF_RADAR(j)%ident) == int(TREF_RADAR(jj)%ident)) cycle
  enddo    
  ind=ind+1
  TREF_RADAR(ind) = TREF_RADAR(jj)
enddo

IF (LHOOK) CALL DR_HOOK('BATOR_SAISIERADSTA',1,ZHOOK_HANDLE)
RETURN

902  continue
write(BATOUT,*) 'bator_saisieradsta : erreur lecture radar_station '
STOP 1

END SUBROUTINE bator_saisieradsta

!===============================================================================

END MODULE BATOR_SAISIES_MOD
!===============================================================================
