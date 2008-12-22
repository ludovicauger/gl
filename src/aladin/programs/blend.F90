PROGRAM BLEND

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY
USE YOMLUN    ,ONLY : NULOUT, NULNAM

!**** *BLEND*  - program for blending two aladin files
! before running this program copy fnam1 onto fname3!
! On output fname3 will contain the linear combination fnam1+z_nsign*fnam2
! for all 3D model fields (spectral and gridpoint) and surface pressure

!**   Interface.
!     ----------
!        *MAIN PROGRAM* *BLEND*

!     Externals.  FAITOU,FADIES,UPDCAL,SUCST,ECHIEN,FANDAR,FACILE,FAIENC,FAIRME
!     ----------

!     Original: LACE Team  *Aladin Project*

!     Modifications.
!     --------------
!     2000-??-??: Original
!     2005-04-29: C. Fischer - include Lopez microphysics fields
!     2007-Nov-04 O.Spaniel - removing of severe breaks of coding norms 
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(len=14)         ::   CL_FNAME1,CL_FNAME2,CL_FNAME3

INTEGER(KIND=JPIM), PARAMETER      ::   JPMXSPEC2=400000
INTEGER(KIND=JPIM), PARAMETER      ::   JPMXGPTOT=400000
INTEGER(KIND=JPIM), PARAMETER      ::   JPMXLEV=200
INTEGER(KIND=JPIM)                 ::   IDATEF1(11),IDATEF2(11),IDATEF3(11),ILMO(12)
INTEGER(KIND=JPIM)                 ::   INLOPA(322),INOZPA(322)
INTEGER(KIND=JPIM)                 ::   ISSSS,IUSSSS,ISHOUR,ISDAY,INC,IUDATE
INTEGER(KIND=JPIM)                 ::   IDATEF(11)
INTEGER(KIND=JPIM)                 ::   IA,IM,ID,IH,j
INTEGER(KIND=JPIM)                 ::   IREP,INMAX
INTEGER(KIND=JPIM)                 ::   INLATI, INXLON, INIVER,ITRONC,jlev,ITYPTR

REAL(KIND=JPRB)                    ::   zsinla(322)
REAL(KIND=JPRB)                    ::   ZPEPS
REAL(KIND=JPRB)                    ::   zvalh(0:100),zvbh(0:100)
REAL(KIND=JPRB)                    ::   zspec1(JPMXSPEC2),zspec2(JPMXSPEC2),zspec3(JPMXSPEC2)
REAL(KIND=JPRB)                    ::   zgp1(JPMXGPTOT),zgp2(JPMXGPTOT),zgp3(JPMXGPTOT)
REAL(KIND=JPRB)                    ::   Z_NSIGN,Z_RINC,ZVT1,ZVT2,ZVT3
REAL(KIND=JPRB)                    ::     ZREF
LOGICAL :: llmap,L_SPEC_HYDRO,L_SPEC_NH,L_Q,L_Q_SPEC,LAROME,L_TKE,LOPEZ,L_NOCHKDAT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
namelist/namblend/ CL_FNAME1,CL_FNAME2,CL_FNAME3,Z_NSIGN,L_SPEC_HYDRO,L_SPEC_NH,L_Q,L_Q_SPEC, &
                 & LOPEZ,LAROME,L_TKE,L_NOCHKDAT

#include "sudyncore.intfb.h"
#include "echien.intfb.h"
#include "sucst.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.h"
!      -----------------------------------------------------------------

!     ------------------------------------------------------------------
!*       1.  Defaults and namelist initialization
!            ---------------------------------------

IF (LHOOK) CALL DR_HOOK('BLEND',0,ZHOOK_HANDLE)
ZPEPS=REAL(1.e-07,JPRB)
ISHOUR=3600
ISDAY=3600*24

CL_FNAME1=''
CL_FNAME2=''
CL_FNAME3=''
Z_NSIGN=0._JPRB
L_SPEC_HYDRO=.TRUE.
L_SPEC_NH=.FALSE.
L_Q=.TRUE.
L_Q_SPEC=.TRUE.
LOPEZ=.FALSE.
LAROME=.FALSE.
L_TKE=.FALSE.
L_NOCHKDAT=.FALSE.

! reading namelist (file names and nsign to have adding or subtracting)

NULNAM=4

OPEN (NULNAM,FILE='fort.4',STATUS='OLD',FORM='FORMATTED',ERR=904) 

read (nulnam,namblend)
close(nulnam)

!     ------------------------------------------------------------------
!*       2.  Opening the Arpege/Aladin files - various checks
!            ---------------------------------------

inmax=1
CALL faitou(IREP,11,.true.,CL_FNAME1,'OLD',.false.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE   ')

IF (IREP/=0) THEN

  write(*,*) 'pb with opening ',CL_FNAME1,' error code:',IREP
  stop

ENDIF

inmax=1
CALL faitou(IREP,12,.true.,CL_FNAME2,'OLD',.false.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE1  ')

IF (IREP/=0) THEN

  write(*,*) 'pb with opening ',CL_FNAME2,' error code:',IREP
  stop

ENDIF

inmax=1
CALL faitou(IREP,13,.true.,CL_FNAME3,'OLD',.false.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE2  ')

IF (IREP/=0) THEN

  write(*,*) 'pb with opening ',CL_FNAME3,' error code:',IREP
  stop

ENDIF

!      checking validity time of files

write(*,*) 'L_NOCHKDAT= ', L_NOCHKDAT
if (L_NOCHKDAT ) then
  write(*,*) "L_NOCHKDAT=.TRUE., differences of dates between files will be &
   & shown but won't cause a fatal error"
endif


CALL FADIES(IREP,11,IDATEF1)

IF (IREP/=0) THEN

  write(*,*) 'pb with FADIES ',CL_FNAME1,' error code:',IREP
  stop

ENDIF

ISSSS=IDATEF1(7)*ISHOUR+IDATEF1(4)*ISHOUR+IDATEF1(5)*60
IUSSSS=MOD(ISSSS,ISDAY)
Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
INC=INT(Z_RINC)

IF (INC /= 0) THEN
  CALL UPDCAL(IDATEF1(3),IDATEF1(2),IDATEF1(1),INC,&
   & IDATEF1(3),IDATEF1(2),IDATEF1(1),ILMO,6)
ENDIF

IUDATE=IDATEF1(1)*10000+IDATEF1(2)*100+IDATEF1(3)

OPEN (NULNAM,FILE='fort.4',STATUS='OLD',FORM='FORMATTED',ERR=904)
CALL SUDYNCORE          ! yomdyncore
CALL SUCST(NULOUT,IUDATE,IUSSSS,0)
CLOSE(NULNAM)
GO TO 500

904  CONTINUE
WRITE(NULOUT,'(''blend : namelist - erreur d overture fort.4'')')
STOP 1

500 CONTINUE

ZVT1 = RTIMST

CALL FADIES (IREP,12,IDATEF2)

IF (IREP/=0) THEN

  write(*,*) 'pb with FADIES ',CL_FNAME2,' error code:',IREP
  stop

ENDIF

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

CALL FADIES(IREP,13,IDATEF3)

IF (IREP/=0) THEN

  write(*,*) 'pb with FADIES ',CL_FNAME3,' error code:',IREP
  stop

ENDIF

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

IF (ZVT1/=ZVT2.or.ZVT1/=ZVT3) THEN
 write(*,*) 'validity times are not the same'
 IF (L_NOCHKDAT) then
  write(*,*) 'hope you know what you are doing'
 ELSE
 stop
 ENDIF
ENDIF

!     checking cadre

iniver=JPMXLEV

CALL echien('CADRE LECTURE   ',11,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,1,ZPEPS,6)

IF ((inlati*inxlon) > JPMXGPTOT) THEN

  write(*,*) 'caution: nlat times nlon exceeds the prescribed size jpmxgptot'
  write(*,*) 'this is considered a fatal error'
  stop

ENDIF

CALL echien('CADRE LECTURE1  ',12,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,0,ZPEPS,6)

IF ((inlati*inxlon) > JPMXGPTOT) THEN

  write(*,*) 'caution: nlat times nlon exceeds the prescribed size jpmxgptot'
  write(*,*) 'this is considered a fatal error'
  stop

ENDIF

CALL echien('CADRE LECTURE2  ',13,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,0,ZPEPS,6)

IF ((inlati*inxlon) > JPMXGPTOT) THEN

  write(*,*) 'caution: nlat times nlon exceeds the prescribed size jpmxgptot'
  write(*,*) 'this is considered a fatal error'
  stop

ENDIF

! correct date/hours and cadre ("analysis")

ID=NDD(IUDATE)
IM=NMM(IUDATE)
IA=NCCAA(IUDATE)
IH=MOD(NCTH(ISSSS),24)

IDATEF(1)=IA            ! year
IDATEF(2)=IM            ! month
IDATEF(3)=ID            ! day
IDATEF(4)=IH            ! hour
IDATEF(5)=0             ! minute
IDATEF(6) = 1
IDATEF(7) = 0           ! echeance
IDATEF(8) = 0
IDATEF(9) = 1
IDATEF(10) = 0
IDATEF(11) = 0

write(*,*) 'corrected date: ',IDATEF

! correct only for final summation (NSIGN = 1)

IF (Z_NSIGN == 1) CALL FANDAR(IREP,13,IDATEF)

!     ------------------------------------------------------------------
!*       3.  Read/write fields and combine them
!            ---------------------------------------

50    continue

IF (L_SPEC_HYDRO) THEN

!*       3.1. Surface pressure (2D spectral field)

zspec1=0._JPRB
zspec2=0._JPRB
zspec3=0._JPRB

CALL facile(IREP,11,'SURF',0,'PRESSION',ZSPEC1,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in reading Ps from 11, IREP= ',IREP
  stop

ENDIF

CALL facile(IREP,12,'SURF',0,'PRESSION',ZSPEC2,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in reading Ps from 12, IREP= ',IREP
  stop

ENDIF

DO j=1,JPMXSPEC2

  zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

ENDDO

CALL faienc(IREP,13,'SURF',0,'PRESSION',zspec3,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in writing Ps to 13, IREP= ',IREP
  stop

ENDIF

!*       3.2. Classical hydrostatic 3D spectral fields

DO jlev=1,iniver

  zspec1=0._JPRB
  zspec2=0._JPRB
  zspec3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'WIND.U.PHYS',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.U.PHYS from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'WIND.U.PHYS',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.U.PHYS from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,JPMXSPEC2

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.U.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.U.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  zspec1=0._JPRB
  zspec2=0._JPRB
  zspec3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'WIND.V.PHYS',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.V.PHYS from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'WIND.V.PHYS',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.V.PHYS from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,JPMXSPEC2

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.V.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.V.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  zspec1=0._JPRB
  zspec2=0._JPRB
  zspec3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'TEMPERATURE',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TEMPERATURE from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'TEMPERATURE',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TEMPERATURE from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,JPMXSPEC2

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'TEMPERATURE',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing TEMPERATURE to 13, IREP= ',IREP
    stop

  ENDIF
ENDDO

ENDIF ! End of test on hydrostatic spectral fields


IF (L_SPEC_NH)  THEN
        
LOOP_PRESS_DEPART : DO jlev=1,iniver   

  zspec1=0._JPRB
  zspec2=0._JPRB
  zspec3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'PRESS.DEPART',ZSPEC1,.TRUE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading PRESS.DEPART, IREP= ',IREP
    write(*,*) 'we guess there is no PRESS.DEPART in the file and put a null field into zgp1'
    
  ENDIF

  CALL facile(IREP,12,'S',jlev,'PRESS.DEPART',ZSPEC2,.TRUE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading PRESS.DEPART from 12, IREP= ',IREP
    write(*,*) 'we guess there is no PRESS.DEPART in the file and stop searching for it'
    EXIT LOOP_PRESS_DEPART


  ENDIF

  DO j=1,JPMXSPEC2

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'PRESS.DEPART',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing PRESS.DEPART to 13, IREP= ',IREP
    stop

  ENDIF
  
ENDDO LOOP_PRESS_DEPART

LOOP_VERTIC_DIVER : DO jlev=1,iniver   

  zspec1=0._JPRB
  zspec2=0._JPRB
  zspec3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'VERTIC.DIVER',ZSPEC1,.TRUE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading VERTIC.DIVER, IREP= ',IREP
    write(*,*) 'we guess there is no VERTIC.DIVER in the file and put a null field into zgp1'
    
  ENDIF

  CALL facile(IREP,12,'S',jlev,'VERTIC.DIVER',ZSPEC2,.TRUE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading VERTIC.DIVER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no VERTIC.DIVER in the file and stop searching for it'
    EXIT LOOP_VERTIC_DIVER


  ENDIF

  DO j=1,JPMXSPEC2

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'VERTIC.DIVER',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing VERTIC.DIVER to 13, IREP= ',IREP
    stop

  ENDIF
  
ENDDO LOOP_VERTIC_DIVER

       

ENDIF ! End of test on non-hydrostatic spectral fields

!*       3.3.  HUMI.SPECIFI 

IF (L_Q) THEN



LOOP_HUMI_SPECIFI : DO jlev=1,iniver  

  IF (L_Q_SPEC) THEN
    zspec1=0._JPRB
    zspec2=0._JPRB
    zspec3=0._JPRB


    CALL facile(IREP,11,'S',jlev,'HUMI.SPECIFI',ZSPEC1,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 11, IREP= ',IREP
      stop

    ENDIF

    CALL facile(IREP,12,'S',jlev,'HUMI.SPECIFI',ZSPEC2,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 12, IREP= ',IREP
      stop

    ENDIF

    DO j=1,JPMXSPEC2

      zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

    ENDDO

    CALL faienc(IREP,13,'S',jlev,'HUMI.SPECIFI',zspec3,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in writing HUMI.SPECIFI to 13, IREP= ',IREP
      stop

    ENDIF

  ELSE 

    zgp1=0._JPRB
    zgp2=0._JPRB
    zgp3=0._JPRB

    CALL facile(IREP,11,'S',jlev,'HUMI.SPECIFI',ZGP1,.FALSE.) 

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 11, IREP= ',IREP
      stop

    ENDIF

    CALL facile(IREP,12,'S',jlev,'HUMI.SPECIFI',ZGP2,.FALSE.)

    IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 12, IREP= ',IREP
      stop

    ENDIF

    DO j=1,JPMXGPTOT

      zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

    ENDDO

    CALL faienc(IREP,13,'S',jlev,'HUMI.SPECIFI',zgp3,.FALSE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in writing HUMI.SPECIFI to 13, IREP= ',IREP
      stop

    ENDIF
  ENDIF
ENDDO LOOP_HUMI_SPECIFI

        
ENDIF ! End of test on HUMI.SPECIFI 


        

IF (LOPEZ) THEN

!*       3.3. Gridpoint 3D microphysical fields (Aladin/Lopez)

LOOP_LIQUID_WATER : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB
  CALL facile(IREP,11,'S',jlev,'LIQUID_WATER',ZGP1,.FALSE.)
  
  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'LIQUID_WATER',ZGP2,.FALSE.)
  
  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and stop searching for it'
    EXIT LOOP_LIQUID_WATER

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'LIQUID_WATER',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing LIQUID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_LIQUID_WATER

LOOP_SOLID_WATER : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB
  CALL facile(IREP,11,'S',jlev,'SOLID_WATER',ZGP1,.FALSE.)
  
  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and put a null field into zgp1'

  ENDIF
  CALL facile(IREP,12,'S',jlev,'SOLID_WATER',ZGP2,.FALSE.)
      
  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and stop searching for it'
    EXIT LOOP_SOLID_WATER

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO
  
  CALL faienc(IREP,13,'S',jlev,'SOLID_WATER',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SOLID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SOLID_WATER

LOOP_RAIN : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'RAIN',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 11, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'RAIN',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 12, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and stop searching for it'
    EXIT LOOP_RAIN

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'RAIN',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing RAIN to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_RAIN

LOOP_SNOW : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'SNOW',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 11, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'SNOW',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and stop searching for it'
    EXIT LOOP_SNOW

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'SNOW',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SNOW to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SNOW

ENDIF ! End of test on Lopez microphysical fields


IF (LAROME) THEN

!*       3.3. Gridpoint 3D microphysical fields (Arome)

LOOP_CLOUD_WATER : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB
  CALL facile(IREP,11,'S',jlev,'CLOUD_WATER',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading CLOUD_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no CLOUD_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'CLOUD_WATER',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading CLOUD_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no CLOUD_WATER in the file and stop searching for it'
    EXIT LOOP_CLOUD_WATER

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'CLOUD_WATER',ZGP3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing CLOUD_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_CLOUD_WATER

LOOP_ICE_CRYSTAL : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB
  CALL facile(IREP,11,'S',jlev,'ICE_CRYSTAL',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading ICE_CRYSTAL from 11, IREP= ',IREP
    write(*,*) 'we guess there is no ICE_CRYSTAL in the file and put a null field into zgp1'

  ENDIF
  CALL facile(IREP,12,'S',jlev,'ICE_CRYSTAL',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading ICE_CRYSTAL from 12, IREP= ',IREP
    write(*,*) 'we guess there is no ICE_CRYSTAL in the file and stop searching for it'
    EXIT LOOP_ICE_CRYSTAL

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'ICE_CRYSTAL',ZGP3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing ICE_CRYSTAL to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_ICE_CRYSTAL

LOOP_RAIN_AROME : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'RAIN',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'RAIN',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 12, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and stop searching for it'
    EXIT LOOP_RAIN_AROME

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'RAIN',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing RAIN to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_RAIN_AROME

LOOP_SNOW_AROME : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'SNOW',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'SNOW',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and stop searching for it'
    EXIT LOOP_SNOW_AROME

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'SNOW',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SNOW to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SNOW_AROME


LOOP_GRAUPEL : DO jlev=1,iniver

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'GRAUPEL',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading GRAUPEL from 11, IREP= ',IREP
    write(*,*) 'we guess there is no GRAUPEL in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'GRAUPEL',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading GRAUPEL from 12, IREP= ',IREP
    write(*,*) 'we guess there is no GRAUPEL in the file and stop searching for it'
    EXIT LOOP_GRAUPEL

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'GRAUPEL',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing GRAUPEL to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_GRAUPEL

ENDIF ! End of test on arome microphysical fields



!*       3.3. Other Gridpoint 3D fields  (TKE)

IF (L_TKE) THEN

LOOP_TKE : DO jlev=1,iniver  

  zgp1=0._JPRB
  zgp2=0._JPRB
  zgp3=0._JPRB

  CALL facile(IREP,11,'S',jlev,'TKE',ZGP1,.FALSE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TKE from 11, IREP= ',IREP
    write(*,*) 'we guess there is no TKE in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'TKE',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TKE from 12, IREP= ',IREP
    write(*,*) 'we guess there is no TKE in the file and stop searching for it'
    EXIT LOOP_TKE

  ENDIF

  DO j=1,JPMXGPTOT

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'TKE',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing TKE to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_TKE
ENDIF

!     ------------------------------------------------------------------
!*       4.  Close all files / Deallocate
!            ---------------------------------------

CALL fairme(IREP,11,'KEEP')
CALL fairme(IREP,12,'KEEP')
CALL fairme(IREP,13,'KEEP')

IF (LHOOK) CALL DR_HOOK('BLEND',1,ZHOOK_HANDLE)

END PROGRAM BLEND
