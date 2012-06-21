PROGRAM BLEND

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! program for blending two aladin files
! before running this program copy fnam1 onto fname3!
! On output fname3 will contain the sum (or difference) of fname1 and fname2
! for some surface variables

USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY

IMPLICIT NONE

CHARACTER(len=14)         ::   CL_FNAME1,CL_FNAME2,CL_FNAME3
         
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
REAL(KIND=JPRB)                    ::   zspec1(150000),zspec2(150000),zspec3(150000)
REAL(KIND=JPRB)                    ::   Z_NSIGN,Z_RINC,ZVT1,ZVT2,ZVT3  
REAL(KIND=JPRB)                    ::     ZREF
LOGICAL :: llmap
REAL(KIND=JPRB) :: ZHOOK_HANDLE
namelist/namblend/ CL_FNAME1,CL_FNAME2,CL_FNAME3,Z_NSIGN

#include "echien.intfb.h"
#include "sucst.intfb.h"
#include "updcal.intfb.h"

#include "fcttim.h"
!      -----------------------------------------------------------------         
IF (LHOOK) CALL DR_HOOK('BLEND',0,ZHOOK_HANDLE)
ZPEPS=REAL(1.e-07,JPRB)
ISHOUR=3600
ISDAY=3600*24

! reading namelist (file names and nsign to have adding or subtracting) 

read (4,namblend)
         
! opening files'ARPEGE
  
inmax=1
CALL faitou(IREP,11,.true.,CL_FNAME1,'OLD',.true.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE   ')  
       
IF (IREP/=0) THEN
       
  write(*,*) 'pb with opening ',CL_FNAME1,' error code:',IREP
  stop
            
ENDIF 
         
inmax=1
CALL faitou(IREP,12,.true.,CL_FNAME2,'OLD',.true.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE1  ')  

IF (IREP/=0) THEN

  write(*,*) 'pb with opening ',CL_FNAME2,' error code:',IREP
  stop
    
ENDIF
    
inmax=1
CALL faitou(IREP,13,.true.,CL_FNAME3,'OLD',.true.,&
 & .false.,0,inmax,inmax,'CADRE LECTURE2  ')  

IF (IREP/=0) THEN

  write(*,*) 'pb with opening ',CL_FNAME3,' error code:',IREP
  stop

ENDIF

!      checking validity time of files
       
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

CALL SUCST(6,IUDATE,IUSSSS,0)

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
        
ZVT2 = RTIME(IA,IM,ID,IUSSSS)
        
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

ZVT3 = RTIME(IA,IM,ID,IUSSSS)

write(*,*) 'validity times:'
      
write(*,*) ZVT1
write(*,*) ZVT2
write(*,*) ZVT3
      
IF (ZVT1/=ZVT2.or.ZVT1/=ZVT3) THEN
      
  write(*,*) 'validity times are not the same'
  stop
      
ENDIF

!     checking cadre

CALL echien('CADRE LECTURE   ',11,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,1,ZPEPS,6)           
CALL echien('CADRE LECTURE1  ',12,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,0,ZPEPS,6)  
CALL echien('CADRE LECTURE2  ',12,ityptr,llmap,itronc,inlati,inxlon,INLOPA,&
 & INOZPA,zsinla,iniver,zref,zvalh,zvbh,0,ZPEPS,6)  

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

!     reading and writing spectral fields

50    continue

zspec1=0.
zspec2=0.
zspec3=0.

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

DO j=1,100000

  zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

ENDDO

CALL faienc(IREP,13,'SURF',0,'PRESSION',zspec3,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in writing Ps to 13, IREP= ',IREP
  stop

ENDIF

DO jlev=1,iniver  

  zspec1=0.
  zspec2=0.
  zspec3=0.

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

  DO j=1,100000

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.U.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.U.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  zspec1=0.
  zspec2=0.
  zspec3=0.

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

  DO j=1,100000

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.V.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.V.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  zspec1=0.
  zspec2=0.
  zspec3=0.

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

  DO j=1,100000

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'TEMPERATURE',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing TEMPERATURE to 13, IREP= ',IREP
    stop

  ENDIF

  zspec1=0.
  zspec2=0.
  zspec3=0.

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

  DO j=1,100000

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'HUMI.SPECIFI',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing HUMI.SPECIFI to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO

CALL fairme(IREP,11,'KEEP')
CALL fairme(IREP,12,'KEEP')
CALL fairme(IREP,13,'KEEP')

stop
IF (LHOOK) CALL DR_HOOK('BLEND',1,ZHOOK_HANDLE)

END

