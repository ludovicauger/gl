       PROGRAM BLENDSUR
!
#include "tsmbkind.h"
!
! program for blending two aladin files
! before running this program copy fnam1 onto fname3!
! On output fname3 will contain the sum (or difference) of fname1 and fname2
! for some surface variables defined in the namelist:
! in CVARB there is a list of surface VARIABLES to BLEND between fname1
! and fname2 resulting into fname3. Their number is NVARB.
! In CVARC there is a list of CONSTANTS, which are copied from fname2
! into fname3. Hence, fname2 is supposed to have target constants suitable
! for the result file.
!     
USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY
!
       IMPLICIT NONE
!
       CHARACTER*14 FNAME1,FNAME2,FNAME3
       INTEGER_M :: IDATEF1(11),IDATEF2(11),IDATEF3(11),ILMO(12)
       INTEGER_M :: inlopa(322),inozpa(322)  
       INTEGER_M :: ILEN,IREP,INMAX
       INTEGER_M :: IVT1, IVT2, IVT3, ITYPTR, ITRONC
       INTEGER_M :: INLATI, INXLON, INIVER
       INTEGER_M :: ISSSS, IUSSSS, ISHOUR, ISDAY, INC, IUDATE
       INTEGER_M :: IA, IM, ID, JVARA
       REAL_B :: ZSLAPO, ZSLOPO, ZCLOPO, ZCODIL, ZREF
       REAL_B :: zsinla(322),zvalh(0:100),zvbh(0:100)     
       REAL_B :: ZSIGNL,ZSIGNS
       REAL_B :: RINC, ZVT1, ZVT2, ZVT3
       REAL_B, ALLOCATABLE :: ZSUR1(:),ZSUR2(:),ZSUR3(:)
       REAL_B, ALLOCATABLE :: ZLSM(:), ZSIGN(:)
       REAL_B :: ZPEPS
       CHARACTER*16 CVARB(30), CVARC(30)
       CHARACTER*16 CHUHU
       CHARACTER*4  CPREF
       CHARACTER*12 CVARA
       INTEGER_M :: NVARB, NVARC, NDEBUG
       LOGICAL llmap
       namelist/namblendsur/ FNAME1,FNAME2,FNAME3,ZSIGNL,ZSIGNS,CVARB,CVARC,&
      &                      NVARB, NVARC, NDEBUG
!
#include "fcttim.h"
!      -----------------------------------------------------------------
       CHUHU=   '                '
       CPREF=   '    '
       CVARA=   '            '
!      default namelist values
       NDEBUG=1
       CVARB(:)='                '
       CVARC(:)='                '
       FNAME1='KUKU'
       FNAME2='KIKI'
       FNAME3='KOKO'
       ZSIGNL=0.
       ZSIGNS=0.
       NVARB=8
       NVARC=16
       CVARB(1)='PROFTEMPERATURE '
       CVARB(2)='PROFRESERV.EAU  '
       CVARB(3)='PROFRESERV.GLACE'
       CVARB(4)='SURFTEMPERATURE '
       CVARB(5)='SURFRESERV.EAU  '
       CVARB(6)='SURFRESERV.GLACE'
       CVARB(7)='SURFRESERV.INTER'
       CVARB(8)='SURFRESERV.NEIGE'
! constants
       CVARC(1)='SURFZ0.FOIS.G   '
       CVARC(2)='SURFALBEDO      '
       CVARC(3)='SURFEMISSIVITE  '
       CVARC(4)='SURFET.GEOPOTENT'
       CVARC(5)='SURFIND.TERREMER'
       CVARC(6)='SURFPROP.VEGETAT'
       CVARC(7)='SURFVAR.GEOP.ANI'
       CVARC(8)='SURFVAR.GEOP.DIR'
       CVARC(9)='SURFIND.VEG.DOMI'
       CVARC(10)='SURFRESI.STO.MIN'
       CVARC(11)='SURFPROP.ARGILE '
       CVARC(12)='SURFPROP.SABLE  '
       CVARC(13)='SURFEPAIS.SOL   '
       CVARC(14)='SURFIND.FOLIAIRE'
       CVARC(15)='SURFRES.EVAPOTRA'
       CVARC(16)='SURFGZ0.THERM   '
ISHOUR=3600
ISDAY=3600*24
ZPEPS=REAL(1.e-07,JPRB)
!  reading namel ist (file names and zsign to have adding or subtracting) 
       read (4,namblendsur)
       write(*,*) "FILE NAMES"
       write(*,*) fname1,' ',fname2,' ',fname3
       IF(NVARB > 30.OR.NVARC > 30 ) THEN
         WRITE(*,*) ' Increase dimension of nvarb or nvarc'
         CALL ABOR1
       ENDIF
!  opening fa files
       inmax=1
       call faitou(irep,11,.true.,fname1,'OLD',&
     &  .true.,.false.,0,inmax,inmax,'CADRE LECTURE   ')
       if (irep.ne.0) then
         write(*,*) 'pb with opening ',fname1,' error code:',irep
         stop
       endif 
       inmax=1
       call faitou(irep,12,.true.,fname2,'OLD',&    
     &  .true.,.false.,0,inmax,inmax,'CADRE LECTURE1  ')
       if (irep.ne.0) then
         write(*,*) 'pb with opening ',fname2,' error code:',irep
         stop
       endif
       inmax=1
       call faitou(irep,13,.true.,fname3,'OLD',&    
     &  .true.,.false.,0,inmax,inmax,'CADRE LECTURE2  ')
       if (irep.ne.0) then
         write(*,*) 'pb with opening ',fname3,' error code:',irep
         stop
       endif
!      checking validity time of files
       CALL FADIES(IREP,11,IDATEF1)
       if (irep.ne.0) then
         write(*,*) 'pb with fadies ',fname1,' error code:',irep
         stop
       endif
      ISSSS=IDATEF1(7)*ISHOUR+IDATEF1(4)*ISHOUR+IDATEF1(5)*60
      IUSSSS=MOD(ISSSS,ISDAY)
      RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
      INC=INT(RINC)
      IF (INC /= 0) THEN
        CALL UPDCAL(IDATEF1(3),IDATEF1(2),IDATEF1(1),INC,&
         &IDATEF1(3),IDATEF1(2),IDATEF1(1),ILMO,6)
      ENDIF
      IUDATE=IDATEF1(1)*10000+IDATEF1(2)*100+IDATEF1(3)
      CALL SUCST(6,IUDATE,IUSSSS,0)
      ZVT1 = RTIMST
       call fadies(irep,12,idatef2)
       if (irep.ne.0) then
         write(*,*) 'pb with fadies ',fname2,' error code:',irep
         stop
       endif
      ISSSS=IDATEF2(7)*ISHOUR+IDATEF2(4)*ISHOUR+IDATEF2(5)*60
      IUSSSS=MOD(ISSSS,ISDAY)
      RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
      INC=INT(RINC)
      IF (INC /= 0) THEN
        CALL UPDCAL(IDATEF2(3),IDATEF2(2),IDATEF2(1),INC,&
         &IDATEF2(3),IDATEF2(2),IDATEF2(1),ILMO,6)
      ENDIF
      IUDATE=IDATEF2(1)*10000+IDATEF2(2)*100+IDATEF2(3)
      ID=NDD(IUDATE)
      IM=NMM(IUDATE)
      IA=NCCAA(IUDATE)
      ZVT2 = RTIME(IA,IM,ID,IUSSSS)
       call fadies(irep,13,idatef3)
       if (irep.ne.0) then
         write(*,*) 'pb with fadies ',fname3,' error code:',irep
         stop
       endif
      ISSSS=IDATEF3(7)*ISHOUR+IDATEF3(4)*ISHOUR+IDATEF3(5)*60
      IUSSSS=MOD(ISSSS,ISDAY)
      RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
      INC=INT(RINC)
      IF (INC /= 0) THEN
        CALL UPDCAL(IDATEF3(3),IDATEF3(2),IDATEF3(1),INC,&
         &IDATEF3(3),IDATEF3(2),IDATEF3(1),ILMO,6)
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
       if (ZVT1.ne.ZVT2.or.ZVT1.ne.ZVT3) then
          write(*,*) 'validity times are not the same'
          stop
       endif
!      checking cadre
       call echien('CADRE LECTURE   ',11,ityptr,llmap,itronc,&
     & inlati,inxlon,inlopa,inozpa,zsinla,&
     &            zslapo,iniver,ZREF,zvalh,zvbh,1,&
     &            ZPEPS,6)
!
       WRITE(*,*) ' NDGL = ',INLATI,' NDLON = ',INXLON
       ILEN = INLATI * INXLON
!
       call echien('CADRE LECTURE1  ',12,ityptr,llmap,itronc,&
     & inlati,inxlon,inlopa,inozpa,zsinla,&
     &            zslapo,iniver,ZREF,zvalh,zvbh,0,&
     &            ZPEPS,6)
       call echien('CADRE LECTURE2  ',13,ityptr,llmap,itronc,&
     & inlati,inxlon,inlopa,inozpa,zsinla,&
     &            zslapo,iniver,ZREF,zvalh,zvbh,0,&
     &            ZPEPS,6)
!
! Dimension and allocation
      ALLOCATE(ZSUR1 (ILEN))
      ALLOCATE(ZSUR2 (ILEN))
      ALLOCATE(ZSUR3 (ILEN))
      ALLOCATE(ZSIGN (ILEN))
      ALLOCATE(ZLSM  (ILEN))
!
! read land-sea mask from the SECOND file:
       CALL FACILE(IREP,12,'SURF',1,'IND.TERREMER',ZLSM,.FALSE.)      
        IF(IREP.NE.0) THEN                        
           WRITE(*,*) 'pb in reading lsm',IREP
           STOP
        ENDIF
! set-up weights
        ZSIGN(:) = ZSIGNS*FLOAT(1-NINT(ZLSM(:)))+&
     &             ZSIGNL*FLOAT(NINT(ZLSM(:)))
!      
!      BLEND !
  DO JVARA = 1,NVARB
       CHUHU=CVARB(JVARA)
       CPREF=CHUHU(1:4)
       CVARA=CHUHU(5:16)
       IF(NDEBUG > 0) THEN
         WRITE(*,*) 'blending variable: ',CPREF,CVARA
       ENDIF
       zsur1=0.
       zsur2=0.
       zsur3=0.
       call facile(IREP,11,CPREF,1,CVARA,zsur1,.FALSE.)
        if (irep.ne.0) then
          write(*,*) 'pb in reading variable', CPREF,CVARA,' in file1',irep
          stop
        endif
       call facile(IREP,12,CPREF,1,CVARA,zsur2,.FALSE.)
        if (irep.ne.0) then
          write(*,*) 'pb in reading variable', CPREF,CVARA,' in file2',irep
          stop
        endif
            zsur3(:)=zsur1(:)+ZSIGN(:)*zsur2(:)
       call faienc(IREP,13,CPREF,1,CVARA,zsur3,.FALSE.)
        if (irep.ne.0) then
          write(*,*) 'pb in writing variable', CPREF,CVARA,' in file3',irep
          stop
        endif
  ENDDO
!      COPY the SURFACE CONSTANTS FROM FILE 2 TO FILE 3 !
  DO JVARA = 1,NVARC
       CHUHU=CVARC(JVARA)
       CPREF=CHUHU(1:4)
       CVARA=CHUHU(5:16)
       IF(NDEBUG > 0) THEN
         WRITE(*,*) 'copying variable: ',CPREF,CVARA
       ENDIF
       zsur2=0.
       zsur3=0.
       call facile(IREP,12,CPREF,1,CVARA,zsur2,.FALSE.)
        if (irep.ne.0) then
          write(*,*) 'pb in reading variable', CPREF,CVARA,' in file2',irep
          stop
        endif
            zsur3(:)=zsur2(:)
       call faienc(IREP,13,CPREF,1,CVARA,zsur3,.FALSE.)
        if (irep.ne.0) then
          write(*,*) 'pb in writing variable', CPREF,CVARA,' in file3',irep
          stop
        endif
  ENDDO
!      close file
       call fairme(irep,11,'KEEP')
       call fairme(irep,12,'KEEP')
       call fairme(irep,13,'KEEP')
          write(*,*) 'all files are closed'
       stop
       end
