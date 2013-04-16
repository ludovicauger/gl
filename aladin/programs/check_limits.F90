PROGRAM CHECK_LIMITS 

!      -----------------------------------------------------------------
! program for checking limits in aladin files
! before running this program copy fnam1 onto FNAME3!
! On output FNAME3 will contain the checking values of FNAME1
! for some surface variables
!      -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN   , ONLY : NULOUT,  NULNAM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY

!      -----------------------------------------------------------------

IMPLICIT NONE

CHARACTER (LEN = 14) ::  CL_FNAME1,CL_FNAME3
INTEGER(KIND=JPIM), PARAMETER      ::   JPMXLEV=200
    
INTEGER(KIND=JPIM) :: I_SSABN
INTEGER(KIND=JPIM) :: inxlon,i
INTEGER(KIND=JPIM) :: IDATEF1(11),IDATEF3(11),ILMO(12)
INTEGER(KIND=JPIM) :: inlopa(322)
INTEGER(KIND=JPIM) :: ITYPTR, ITRONC
INTEGER(KIND=JPIM) :: INLATI, INIVER
INTEGER(KIND=JPIM) :: ISSSS, IUSSSS, ISHOUR, ISDAY, INC, IUDATE
INTEGER(KIND=JPIM) :: IA, IM, ID, inrgrpoi, I_NDGL, I_NDLON, I_NTVMER,I_NTVGLA
INTEGER(KIND=JPIM) :: IREP,INMAX
         
REAL(KIND=JPRB)    :: Z_RINC, ZVT1,ZVT3,zref
REAL(KIND=JPRB)    :: zsinla(322),zvalh(0:100),zvbh(0:100)     
REAL(KIND=JPRB)    :: zsur1(:),zsur3(:),Z_WSAT(:),ZD2(:),Z_SAB(:),Z_VEG(:)
REAL(KIND=JPRB)    :: Z_LAI(:),ZLSM(:),ZIVEG(:),Z_WPMX(:),Z_WSMX(:),Z_WP(:),Z_WS(:) 
REAL(KIND=JPRB)    :: Z_GCONV,Z_GWPIMX,Z_RD1,Z_WPI
REAL(KIND=JPRB)    :: Z_WSI
REAL(KIND=JPRB)    :: Z_PWFC,Z_G1WSAT,Z_G2WSAT,zsab
REAL(KIND=JPRB)    :: Z_SZZ0N,Z_SDEPN,ZEPS,ZPEPS
         
ALLOCATABLE :: zsur1,zsur3,Z_WSAT,ZLSM,ZIVEG,ZD2,Z_SAB,Z_VEG,Z_LAI,Z_WPMX,Z_WSMX,Z_WP,Z_WS
          
LOGICAL :: LLERR,LLMAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
         
!      -----------------------------------------------------------------
namelist/namcheck_limits/ CL_FNAME1,CL_FNAME3 
!      -----------------------------------------------------------------

INTERFACE
#include "echien.h"
#include "sucst_ifsaux.h"
END INTERFACE

#include "sucst.intfb.h"
#include "sudyncore.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.func.h"

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHECK_LIMITS',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------------

ISHOUR=3600
ISDAY=3600*24

ZPEPS=1.0E-7_JPRB
ZEPS=1.0E-1_JPRB

I_NTVGLA=2
I_NTVMER=1
Z_PWFC=1._JPRB
Z_G1WSAT=-.1080E-02_JPRB
Z_G2WSAT=0.4943E+00_JPRB 

!      constants from YOMCLI 

Z_SZZ0N=0.001_JPRB 
Z_SDEPN=0.10_JPRB
I_SSABN=6._JPRB

!      constants from YOMPHY1
 
Z_GCONV=1.E+3_JPRB
Z_GWPIMX=150._JPRB
Z_RD1=1.E-2_JPRB

!  reading namelist (file names and zsign to have adding or subtracting) 

read (4,namcheck_limits)

!  opening fa files

inmax=1
       
call faitou(irep,11,.true.,CL_FNAME1,'OLD',.true.,.false.,0,inmax,&
 & inmax,'CADRE LECTURE   ')  
       
if (irep/=0) then
       
  write(*,*) 'pb with opening ',CL_FNAME1,' error code:',irep
  stop
       
endif 
       
inmax=1 
       
call faitou(irep,13,.true.,CL_FNAME3,'OLD',.true.,.false.,0,inmax,&
 & inmax,'CADRE LECTURE1  ')  
 
if (irep/=0) then
 
  write(*,*) 'pb with opening ',CL_FNAME3,' error code:',irep
  stop
 
endif
 
write(*,*) 'Pass faitou'
          
!      checking validity time of files

CALL FADIES(IREP,11,IDATEF1)
 
if (irep/=0) then
 
  write(*,*) 'pb with fadies ',CL_FNAME1,' error code:',irep
  stop
 
endif
 
ISSSS=IDATEF1(7)*ISHOUR+IDATEF1(4)*ISHOUR+IDATEF1(5)*60
IUSSSS=MOD(ISSSS,ISDAY)
Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
INC=INT(Z_RINC)
 
IF (INC /= 0) THEN
 
  CALL UPDCAL(IDATEF1(3),IDATEF1(2),IDATEF1(1),INC,&
   & IDATEF1(3),IDATEF1(2),IDATEF1(1),ILMO,6)  
 
ENDIF
 
IUDATE=IDATEF1(1)*10000+IDATEF1(2)*100+IDATEF1(3)
 
LLERR=.TRUE.
OPEN (NULNAM,FILE='fort.4',STATUS='OLD',FORM='FORMATTED',ERR=904)
LLERR=.FALSE.
904  CONTINUE
IF (LLERR) THEN
  WRITE(NULOUT,'(''check_limits : namelist - problem to open fort.4'')')
  CALL ABOR1('CHECK_LIMITS : namelist - problem to open fort.4')
ENDIF

CALL SUDYNCORE          ! yomdyncore
CALL SUCST(6,IUDATE,IUSSSS,0)
CLOSE(NULNAM)

CALL SUCST_IFSAUX
ZVT1 = RTIMST
call fadies(irep,13,idatef3)
 
if (irep/=0) then
 
  write(*,*) 'pb with fadies ',CL_FNAME3,' error code:',irep
  stop
 
endif
 
ISSSS=IDATEF3(7)*ISHOUR+IDATEF3(4)*ISHOUR+IDATEF3(5)*60
IUSSSS=MOD(ISSSS,ISDAY)
Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
INC=INT(Z_RINC)
 
IF (INC /= 0) THEN
 
  CALL UPDCAL(IDATEF3(3),IDATEF3(2),IDATEF3(1),INC,&
   & IDATEF3(3),IDATEF3(2),IDATEF3(1),ILMO,6)  
 
ENDIF
 
IUDATE=IDATEF3(1)*10000+IDATEF3(2)*100+IDATEF3(3)
ID=NDD(IUDATE)
IM=NMM(IUDATE)
IA=NCCAA(IUDATE)
 
ZVT3 = RTIME(IA,IM,ID,IUSSSS,RDAY)
 
write(*,*) 'validity times:'
write(*,*) ZVT1
write(*,*) ZVT3
 
if (ZVT1/=ZVT3) then
 
  write(*,*) 'validity times are not the same'
  stop
 
endif

!      checking cadre
iniver=JPMXLEV
       
call echien('CADRE LECTURE   ',ityptr,llmap,itronc,inlati,&
 & inxlon,inlopa,zsinla,iniver,zref,zvalh,zvbh,1,ZPEPS,6)  
      
I_NDGL=inlati
I_NDLON=inxlon
           
write(*,*) 'Pass echien CADRE LECTURE '
       
call echien('CADRE LECTURE1  ',ityptr,llmap,itronc,inlati,&
 & inxlon,inlopa,zsinla,iniver,zref,zvalh,zvbh,0,ZPEPS,6)  

write(*,*) 'Pass echien CADRE LECTURE1 '

!      Number of grid points

inrgrpoi=I_NDGL*I_NDLON
         
ALLOCATE(zsur1(inrgrpoi),zsur3(inrgrpoi),Z_WP(inrgrpoi),Z_WS(inrgrpoi),Z_WPMX(inrgrpoi),ZLSM(inrgrpoi))
ALLOCATE(Z_WSMX(inrgrpoi),Z_SAB(inrgrpoi),Z_VEG(inrgrpoi),Z_WSAT(inrgrpoi),ZD2(inrgrpoi),ZIVEG(inrgrpoi))
ALLOCATE(Z_LAI(inrgrpoi))

!      0.1 reading ZLSM land-sea mask from 'SURFIND.TERREMER'

ZLSM=0._JPRB

call facile(IREP,11,'SURF',1,'IND.TERREMER',ZLSM,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf IND.TERREMER in file1',irep
  stop
 
endif

!      0.2 reading VEG vegetation fraction from 'SURFPROP.VEGETAT'

Z_VEG=0._JPRB

call facile(IREP,11,'SURF',1,'PROP.VEGETAT',Z_VEG,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf PROP.VEGETAT in file1',irep
  stop

endif

!      0.2.1 reading ZIVEG real va from 'SURFIND.VEG.DOMI'

ZIVEG=0._JPRB

call facile(IREP,11,'SURF',1,'IND.VEG.DOMI',ZIVEG,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading SURF IND.VEG.DOMI in file1',irep
  stop

endif

!      0.2.4 reading SAB percentage of sand  SURFPROP.SABLE

Z_SAB=I_SSABN

call facile(IREP,11,'SURF',1,'PROP.SABLE  ',Z_SAB,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading SURF PROP.SABLE   in file1',irep
  stop

endif

!      0.2.5 reading ZD2 useful soil depth SURFEPAIS.SOL      

ZD2=Z_SDEPN

call facile(IREP,11,'SURF',1,'EPAIS.SOL   ',ZD2,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading SURF EPAIS.SOL    in file1',irep
  stop

endif

!      0.2.6 reading LAI leaf-area index SURFIND.FOLIAIRE 

Z_LAI=0._JPRB

call facile(IREP,11,'SURF',1,'IND.FOLIAIRE',Z_LAI,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading SURF IND.FOLIAIRE in file1',irep
  stop

endif

!       calculate  wsat(SAB,ZLSM,ZIVEG) in this program wsat(i)       

do i=1,inrgrpoi

  if ((ZLSM(i)<0.5_JPRB).or.(ZIVEG(i)==REAL(I_NTVGLA,JPRB))) then

    Z_WSAT(i)=Z_PWFC

  else

    zsab=max(ZEPS,Z_SAB(i))
    Z_WSAT(i)=Z_G1WSAT*zsab+Z_G2WSAT 

  endif

enddo
      
zsur1=0._JPRB
zsur3=0._JPRB
       
call facile(IREP,11,'PROF',1,'RESERV.EAU  ',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading prof RESERV.EAU in file1',irep
  stop

endif

do i=1,inrgrpoi

  Z_WP(i)=zsur1(i)
             
  Z_WPMX(i)=Z_GCONV*ZD2(i)*Z_WSAT(i)

  Z_WP(i)=max(0._JPRB,min(Z_WP(i),Z_WPMX(i)))
                 
  if (NINT(ZIVEG(i))==I_NTVMER) then
                     
    Z_WP(i)=Z_WPMX(i)
                    
  ELSEIF (NINT(ZIVEG(i))==I_NTVGLA) then
                 
    Z_WP(i)=0._JPRB
                    
  endif

  zsur3(i)=Z_WP(i)  

enddo 

call faienc(IREP,13,'PROF',1,'RESERV.EAU  ',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in writing prof RESERV.EAU in file3',irep
  stop

endif

!      end of reading and writing of second prof field

!      3    reading and writing of third prof field

zsur1=0._JPRB
zsur3=0._JPRB

call facile(IREP,11,'PROF',1,'RESERV.GLACE',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading prof RESERV.GLACE in file1',irep
  stop

endif

do i=1,inrgrpoi

  Z_WPI=zsur1(i)

  Z_WPI=max(0._JPRB,min(Z_WPI,Z_GWPIMX,Z_WPMX(i))-Z_WP(i))
                
  if (NINT(ZIVEG(i))==I_NTVMER) then
                     
    Z_WPI=0._JPRB
                    
  ELSEIF (NINT(ZIVEG(i))==I_NTVGLA) then
                 
    Z_WPI=min(Z_GWPIMX,Z_WPMX(i))
                    
  endif

  zsur3(i)=Z_WPI 

enddo

call faienc(IREP,13,'PROF',1,'RESERV.GLACE',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in writing prof RESERV.GLACE in file3',irep
  stop

endif

!      end of reading and writing of third prof field
!      4 1   reading and writing of first surface field

zsur1=0._JPRB
zsur3=0._JPRB

call facile(IREP,11,'SURF',1,'RESERV.NEIGE',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.NEIGE in file1',irep
  stop

endif

do i=1,inrgrpoi

  zsur3(i)=max(0._JPRB,zsur1(i)) 

enddo

call faienc(IREP,13,'SURF',1,'RESERV.NEIGE',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.NEIGE in file3',irep
  stop

endif

zsur1=0._JPRB
zsur3=0._JPRB

call facile(IREP,11,'SURF',1,'RESERV.EAU  ',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.EAU in file1',irep
  stop

endif

do i=1,inrgrpoi

  Z_WS(i)=zsur1(i)
  Z_WSMX(i)=Z_GCONV*Z_RD1*Z_WSAT(i)

  if (NINT(ZIVEG(i))==I_NTVMER) then
                     
    Z_WS(i)=Z_WSMX(i)
                    
  ELSEIF (NINT(ZIVEG(i))==I_NTVGLA) then
                 
    Z_WS(i)=0._JPRB
                    
  endif

  zsur3(i)=Z_WS(i)

enddo

call faienc(IREP,13,'SURF',1,'RESERV.EAU  ',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in writing surf RESERV.EAU in file3',irep
  stop

endif

!      end of reading and writing of third surface field
!      7 4   reading and writing of fourth surface field

zsur1=0._JPRB
zsur3=0._JPRB

call facile(IREP,11,'SURF',1,'RESERV.INTER',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.INTER in file1',irep
  stop

endif

!       Wl=0 up to now set in 927            

call faienc(IREP,13,'SURF',1,'RESERV.INTER',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.INTER in file3',irep
  stop

endif

!      end of reading and writing of fourth surface field
!      8 5   reading and writing of fifth surface field

zsur1=0._JPRB
zsur3=0._JPRB

call facile(IREP,11,'SURF',1,'RESERV.GLACE',zsur1,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in reading surf RESERV.GLACE in file1',irep
  stop

endif

do i=1,inrgrpoi

  Z_WSI=zsur1(i)

  Z_WSI=max(0._JPRB,min(Z_WSI,Z_WSMX(i))-Z_WS(i))
                
  if (NINT(ZIVEG(i))==I_NTVMER) then
                     
    Z_WSI=0._JPRB
                    
  ELSEIF (NINT(ZIVEG(i))==I_NTVGLA) then
                 
    Z_WSI=Z_WPMX(i)
                    
  endif

  zsur3(i)=Z_WSI

enddo

call faienc(IREP,13,'SURF',1,'RESERV.GLACE',zsur3,.FALSE.)

if (irep/=0) then

  write(*,*) 'pb in writing surf RESERV.GLACE in file3',irep
  stop
endif

!      end of reading and writing of fifth surface field

!      close file

call fairme(irep,11,'KEEP')
call fairme(irep,13,'KEEP')

write(*,*) 'all files are checked'
stop

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHECK_LIMITS',1,ZHOOK_HANDLE)
end
