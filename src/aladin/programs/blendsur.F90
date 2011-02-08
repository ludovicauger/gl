PROGRAM BLENDSUR

!      -----------------------------------------------------------------
! program for blending two aladin files
! before running this program copy fnam1 onto fname3!
! On output fname3 will contain the sum (or difference) of fname1 and fname2
! for some surface variables defined in the namelist:
! in CVARB there is a list of surface VARIABLES to BLEND between fname1
! and fname2 resulting into fname3. Their number is NVARB.
! In CVARC there is a list of CONSTANTS, which are copied from fname2
! into fname3. Hence, fname2 is supposed to have target constants suitable
! for the result file.
!      -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY
USE YOMLUN   , ONLY : NULOUT, NULNAM

!      -----------------------------------------------------------------

IMPLICIT NONE

CHARACTER (LEN = 14) ::  CL_FNAME1,CL_FNAME2,CL_FNAME3
INTEGER(KIND=JPIM), PARAMETER      ::   JPMXLEV=200
INTEGER(KIND=JPIM) :: IDATEF1(11),IDATEF2(11),IDATEF3(11),ILMO(12)
INTEGER(KIND=JPIM) :: inlopa(322)
INTEGER(KIND=JPIM) :: ILEN,IREP,INMAX
INTEGER(KIND=JPIM) ::    ITYPTR, ITRONC
INTEGER(KIND=JPIM) :: INLATI, INXLON, INIVER
INTEGER(KIND=JPIM) :: ISSSS, IUSSSS, ISHOUR, ISDAY, INC, IUDATE
INTEGER(KIND=JPIM) :: IA, IM, ID, JVARA, IOS
REAL(KIND=JPRB) ::   ZREF
REAL(KIND=JPRB) :: zsinla(322),zvalh(0:100),zvbh(0:100)     
REAL(KIND=JPRB) :: ZSIGNL,ZSIGNS
REAL(KIND=JPRB) :: Z_RINC, ZVT1, ZVT2, ZVT3
REAL(KIND=JPRB), ALLOCATABLE :: ZSUR1(:),ZSUR2(:),ZSUR3(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLSM(:), ZSIGN(:)
REAL(KIND=JPRB) :: ZPEPS
CHARACTER (LEN = 16) ::  CL_CVARB(30), CL_CVARC(30)
CHARACTER (LEN = 16) ::  CL_CHUHU
CHARACTER (LEN = 4) ::   CL_CPREF
CHARACTER (LEN = 12) ::  CL_CVARA
INTEGER(KIND=JPIM) :: I_NVARB, I_NVARC, I_NDEBUG
LOGICAL :: LLERR,LLMAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
namelist/namblendsur/ CL_FNAME1,CL_FNAME2,CL_FNAME3,ZSIGNL,ZSIGNS,CL_CVARB,CL_CVARC,&
 & I_NVARB, I_NVARC, I_NDEBUG, INIVER  

!      -----------------------------------------------------------------

INTERFACE
#include "echien.h"
#include "sucst_ifsaux.h"
END INTERFACE

#include "abor1.intfb.h"
#include "sucst.intfb.h"
#include "sudyncore.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.h"

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLENDSUR',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------------

CL_CHUHU=   '                '
CL_CPREF=   '    '
CL_CVARA=   '            '
!      default namelist values
I_NDEBUG=1
CL_CVARB(:)='                '
CL_CVARC(:)='                '
CL_FNAME1='KUKU'
CL_FNAME2='KIKI'
CL_FNAME3='KOKO'
ZSIGNL=0.
ZSIGNS=0.
I_NVARB=8
I_NVARC=21
CL_CVARB(1)='PROFTEMPERATURE '
CL_CVARB(2)='PROFRESERV.EAU  '
CL_CVARB(3)='PROFRESERV.GLACE'
CL_CVARB(4)='SURFTEMPERATURE '
CL_CVARB(5)='SURFRESERV.EAU  '
CL_CVARB(6)='SURFRESERV.GLACE'
CL_CVARB(7)='SURFRESERV.INTER'
CL_CVARB(8)='SURFRESERV.NEIGE'
! constants
CL_CVARC(1)='SURFZ0.FOIS.G   '
CL_CVARC(2)='SURFALBEDO      '
CL_CVARC(3)='SURFEMISSIVITE  '
CL_CVARC(4)='SURFET.GEOPOTENT'
CL_CVARC(5)='SURFIND.TERREMER'
CL_CVARC(6)='SURFPROP.VEGETAT'
CL_CVARC(7)='SURFVAR.GEOP.ANI'
CL_CVARC(8)='SURFVAR.GEOP.DIR'
CL_CVARC(9)='SURFIND.VEG.DOMI'
CL_CVARC(10)='SURFRESI.STO.MIN'
CL_CVARC(11)='SURFPROP.ARGILE '
CL_CVARC(12)='SURFPROP.SABLE  '
CL_CVARC(13)='SURFEPAIS.SOL   '
CL_CVARC(14)='SURFIND.FOLIAIRE'
CL_CVARC(15)='SURFRES.EVAPOTRA'
CL_CVARC(16)='SURFGZ0.THERM   '
CL_CVARC(17)='SURFALBEDO.SOLNU'
CL_CVARC(18)='SURFALBEDO.VEG  '
CL_CVARC(19)='SURFA.OF.OZONE  '
CL_CVARC(20)='SURFB.OF.OZONE  '
CL_CVARC(21)='SURFC.OF.OZONE  '
ISHOUR=3600
ISDAY=3600*24
ZPEPS=REAL(1.e-07,JPRB)

NULNAM=4
NULOUT=20
!  reading namelist (file names and zsign to have adding or subtracting) 
OPEN (NULNAM,STATUS='OLD',FORM='FORMATTED',IOSTAT=IOS)
IF ( IOS .NE. 0 ) THEN
  WRITE(*,'(''blendsur : namelist - problem to open fort.4'')')
  STOP 1
ENDIF
read (NULNAM,namblendsur)
CLOSE(NULNAM)

write(*,*) "FILE NAMES"
write(*,*) CL_FNAME1,' ',CL_FNAME2,' ',CL_FNAME3
IF(I_NVARB > 30.OR.I_NVARC > 30 ) THEN
  WRITE(*,*) ' Increase dimension of I_NVARB or I_NVARC'
  CALL ABOR1('BLENDSUR : INCREASE DIMENSION OF I_NVARB OR I_NVARC')
ENDIF
!  opening fa files
inmax=1
call faitou(irep,11,.true.,CL_FNAME1,'OLD',&
 & .true.,.false.,0,inmax,inmax,'CADRE LECTURE   ')  
if (irep /= 0) then
  write(*,*) 'pb with opening ',CL_FNAME1,' error code:',irep
  stop
endif 
inmax=1
call faitou(irep,12,.true.,CL_FNAME2,'OLD',    &
 & .true.,.false.,0,inmax,inmax,'CADRE LECTURE1  ')  
if (irep /= 0) then
  write(*,*) 'pb with opening ',CL_FNAME2,' error code:',irep
  stop
endif
inmax=1
call faitou(irep,13,.true.,CL_FNAME3,'OLD',    &
 & .true.,.false.,0,inmax,inmax,'CADRE LECTURE2  ')  
if (irep /= 0) then
  write(*,*) 'pb with opening ',CL_FNAME3,' error code:',irep
  stop
endif
!      checking validity time of files
CALL FADIES(IREP,11,IDATEF1)
if (irep /= 0) then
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
  WRITE(NULOUT,'(''blendsur : namelist - problem to open fort.4'')')
  CALL ABOR1('BLENDSUR : namelist - problem to open fort.4')
ENDIF

CALL SUDYNCORE          ! yomdyncore
CALL SUCST(6,IUDATE,IUSSSS,0)
CLOSE(NULNAM)

CALL SUCST_IFSAUX
ZVT1 = RTIMST
call fadies(irep,12,idatef2)
if (irep /= 0) then
  write(*,*) 'pb with fadies ',CL_FNAME2,' error code:',irep
  stop
endif
ISSSS=IDATEF2(7)*ISHOUR+IDATEF2(4)*ISHOUR+IDATEF2(5)*60
IUSSSS=MOD(ISSSS,ISDAY)
Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
INC=INT(Z_RINC)
IF (INC /= 0) THEN
  CALL UPDCAL(IDATEF2(3),IDATEF2(2),IDATEF2(1),INC,&
   & IDATEF2(3),IDATEF2(2),IDATEF2(1),ILMO,6)  
ENDIF
IUDATE=IDATEF2(1)*10000+IDATEF2(2)*100+IDATEF2(3)
ID=NDD(IUDATE)
IM=NMM(IUDATE)
IA=NCCAA(IUDATE)
ZVT2 = RTIME(IA,IM,ID,IUSSSS,RDAY)
call fadies(irep,13,idatef3)
if (irep /= 0) then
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
write(*,*) ZVT2
write(*,*) ZVT3
if (ZVT1 /= ZVT2.or.ZVT1 /= ZVT3) then
  write(*,*) 'validity times are not the same'
  stop
endif
!      checking cadre
iniver=JPMXLEV
call echien('CADRE LECTURE   ',ityptr,llmap,itronc,inlati,inxlon,inlopa,zsinla,&
 & iniver,ZREF,zvalh,zvbh,1,ZPEPS,6)  

WRITE(*,*) ' NDGL = ',INLATI,' NDLON = ',INXLON
ILEN = INLATI * INXLON

call echien('CADRE LECTURE1  ',ityptr,llmap,itronc,inlati,inxlon,inlopa,zsinla,&
 & iniver,ZREF,zvalh,zvbh,0,ZPEPS,6)  
call echien('CADRE LECTURE2  ',ityptr,llmap,itronc,inlati,inxlon,inlopa,zsinla,&
 & iniver,ZREF,zvalh,zvbh,0,ZPEPS,6)  

! Dimension and allocation
ALLOCATE(ZSUR1 (ILEN))
ALLOCATE(ZSUR2 (ILEN))
ALLOCATE(ZSUR3 (ILEN))
ALLOCATE(ZSIGN (ILEN))
ALLOCATE(ZLSM  (ILEN))

! read land-sea mask from the SECOND file:
CALL FACILE(IREP,12,'SURF',1,'IND.TERREMER',ZLSM,.FALSE.)      
IF(IREP /= 0) THEN                        
  WRITE(*,*) 'pb in reading lsm',IREP
  STOP
ENDIF
! set-up weights
ZSIGN(:) = ZSIGNS*REAL(1-NINT(ZLSM(:)))+&
 & ZSIGNL*REAL(NINT(ZLSM(:)))  

!      BLEND !
DO JVARA = 1,I_NVARB
  CL_CHUHU=CL_CVARB(JVARA)
  CL_CPREF=CL_CHUHU(1:4)
  CL_CVARA=CL_CHUHU(5:16)
  IF(I_NDEBUG > 0) THEN
    WRITE(*,*) 'blending variable: ',CL_CPREF,CL_CVARA
  ENDIF
  zsur1=0.
  zsur2=0.
  zsur3=0.
  call facile(IREP,11,CL_CPREF,1,CL_CVARA,zsur1,.FALSE.)
  if (irep /= 0) then
    write(*,*) 'pb in reading variable', CL_CPREF,CL_CVARA,' in file1',irep
    stop
  endif
 ! call facile(IREP,12,CL_CPREF,1,CL_CVARA,zsur2,.FALSE.)
 ! if (irep /= 0) then
 !   write(*,*) 'pb in reading variable', CL_CPREF,CL_CVARA,' in file2',irep
 !   stop
 ! endif
  zsur3(:)=zsur1(:)  !+ZSIGN(:)*zsur2(:)
  call faienc(IREP,13,CL_CPREF,1,CL_CVARA,zsur3,.FALSE.)
  if (irep /= 0) then
    write(*,*) 'pb in writing variable', CL_CPREF,CL_CVARA,' in file3',irep
    stop
  endif
ENDDO
!      COPY the SURFACE CONSTANTS FROM FILE 2 TO FILE 3 !
DO JVARA = 1,I_NVARC
  CL_CHUHU=CL_CVARC(JVARA)
  CL_CPREF=CL_CHUHU(1:4)
  CL_CVARA=CL_CHUHU(5:16)
  IF(I_NDEBUG > 0) THEN
    WRITE(*,*) 'copying variable: ',CL_CPREF,CL_CVARA
  ENDIF
  zsur1=0.
  zsur3=0.
  call facile(IREP,11,CL_CPREF,1,CL_CVARA,zsur1,.FALSE.)
  if (irep /= 0) then
    write(*,*) 'pb in reading variable', CL_CPREF,CL_CVARA,' in file2',irep
    stop
  endif
  zsur3(:)=zsur1(:)
  call faienc(IREP,13,CL_CPREF,1,CL_CVARA,zsur3,.FALSE.)
  if (irep /= 0) then
    write(*,*) 'pb in writing variable', CL_CPREF,CL_CVARA,' in file3',irep
    stop
  endif
ENDDO
!      close file
call fairme(irep,11,'KEEP')
call fairme(irep,12,'KEEP')
call fairme(irep,13,'KEEP')
write(*,*) 'all files are closed'
stop

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLENDSUR',1,ZHOOK_HANDLE)
end
