       PROGRAM CHECK_LIMITS 
!
#include "tsmbkind.h"
!
! program for checking limits in aladin files 
! before running this program copy fnam1 onto FNAME3!
! On output FNAME3 will contain the checking values of FNAME1
! for some surface variables
!     
USE YOMRIP   , ONLY : RTIMST
USE YOMCST   , ONLY : RDAY
!
       IMPLICIT NONE


 		 CHARACTER*14 FNAME1,FNAME3
    
		 INTEGER_M :: SARGN,SARGX,SSABN
		 INTEGER_M :: RSMAX,inxlon,i
       INTEGER_M :: IDATEF1(11),IDATEF3(11),ILMO(12)
       INTEGER_M :: inlopa(322),inozpa(322)  
       INTEGER_M :: ITYPTR, ITRONC
       INTEGER_M :: INLATI, INXLO, INIVER
       INTEGER_M :: ISSSS, IUSSSS, ISHOUR, ISDAY, INC, IUDATE
       INTEGER_M :: IA, IM, ID, inrgrpoi, NDGL, NDLON, NTVMER,NTVGLA
       INTEGER_M :: IREP,INMAX
		 
       REAL_B    :: RINC, ZVT1,ZVT3,zref,ZSLAPO,ZSLOPO,ZCLOPO
       REAL_B    :: zsinla(322),zvalh(0:100),zvbh(0:100)     
       REAL_B    :: zsur1(:),zsur3(:),wsat(:),ZD2(:),SAB(:),VEG(:)
       REAL_B    :: LAI(:),ZITM(:),ZIVEG(:),WPMX(:),WSMX(:),Wp(:),Ws(:) 
       REAL_B    :: GCONV,GWPIMX,RD1,GWLMX, Wpi,MaxWpi,MaxWpWpi
       REAL_B    :: SWpWpi,Wsi,SWsWsi,MaxWsi,MaxWsWsi
       REAL_B    :: SRSMX,SRSMN,PWFC,G1WSAT,G2WSAT,zsab
       REAL_B    :: SZZ0M,SZZ0N,STHER,SDEPN,ZEPS,ZPEPS
		 
		 ALLOCATABLE :: zsur1,zsur3,wsat,ZITM,ZIVEG,ZD2,SAB,VEG,LAI,WPMX,WSMX,Wp,Ws
		  
		 LOGICAL llmap
		 
		 namelist/namcheck_limits/ FNAME1,FNAME3 
!
#include "fcttim.h"
!      -----------------------------------------------------------------

ISHOUR=3600
ISDAY=3600*24

ZPEPS=1.0E-7_JPRB
ZEPS=1.0E-1_JPRB

NTVGLA=2
NTVMER=1
PWFC=1._JPRB
G1WSAT=-.1080E-02_JPRB
G2WSAT=0.4943E+00_JPRB 

!      constants from YOMCLI 

       SZZ0M=0.001_JPRB
       SZZ0N=0.001_JPRB 
       STHER=0.10_JPRB
       SDEPN=0.10_JPRB
       SARGN=3._JPRB
       SARGX=58 
       SSABN=6._JPRB
       SRSMX=5000._JPRB
       SRSMN=1._JPRB

!      constants from YOMPHY1
 
       GCONV=1.E+3_JPRB
       GWPIMX=150._JPRB
       RD1=1.E-2_JPRB
       GWLMX=0.2_JPRB
       RSMAX=5000._JPRB

!  reading namelist (file names and zsign to have adding or subtracting) 

       read (4,namcheck_limits)

!  opening fa files

       inmax=1
       
		 call faitou(irep,11,.true.,FNAME1,'OLD',.true.,.false.,0,inmax,&
		 &inmax,'CADRE LECTURE   ')
       
		 if (irep/=0) then
       
		   write(*,*) 'pb with opening ',FNAME1,' error code:',irep
         stop
       
		 endif 
       
		 inmax=1 
       
		 call faitou(irep,13,.true.,FNAME3,'OLD',.true.,.false.,0,inmax,&
		 &inmax,'CADRE LECTURE1  ')
 
       if (irep/=0) then
 
         write(*,*) 'pb with opening ',FNAME3,' error code:',irep
         stop
 
       endif
 
        write(*,*) 'Pass faitou'
		  
!      checking validity time of files

 
       CALL FADIES(IREP,11,IDATEF1)
 
       if (irep/=0) then
 
         write(*,*) 'pb with fadies ',FNAME1,' error code:',irep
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
      
       call fadies(irep,13,idatef3)
 
       if (irep/=0) then
 
         write(*,*) 'pb with fadies ',FNAME3,' error code:',irep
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
       write(*,*) ZVT3
 
       if (ZVT1/=ZVT3) then
 
          write(*,*) 'validity times are not the same'
          stop
 
       endif

!      checking cadre
       
		 call echien('CADRE LECTURE   ',11,ityptr,llmap,itronc,inlati,&
		 &inxlon,inlopa,inozpa,zsinla,zslapo,iniver,zref,zvalh,zvbh,1,ZPEPS,6)
	  
		 ndgl=inlati
		 ndlon=inxlon
	       
		 write(*,*) 'Pass echien CADRE LECTURE '
       
		 call echien('CADRE LECTURE1  ',13,ityptr,llmap,itronc,inlati,&
		 &inxlon,inlopa,inozpa,zsinla,zslapo,iniver,zref,zvalh,zvbh,0,ZPEPS,6)

       write(*,*) 'Pass echien CADRE LECTURE1 '

!      Number of grid points

       inrgrpoi=NDGL*NDLON
		 
		 
		 ALLOCATE(zsur1(inrgrpoi),zsur3(inrgrpoi),Wp(inrgrpoi),Ws(inrgrpoi),WPMX(inrgrpoi),ZITM(inrgrpoi))
		 ALLOCATE(WSMX(inrgrpoi),SAB(inrgrpoi),VEG(inrgrpoi),wsat(inrgrpoi),ZD2(inrgrpoi),ZIVEG(inrgrpoi))
		 ALLOCATE(LAI(inrgrpoi))

!      0.1 reading ZITM land-sea mask from 'SURFIND.TERREMER'

       ZITM=0._JPRB

       call facile(IREP,11,'SURF',1,'IND.TERREMER',ZITM,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading surf IND.TERREMER in file1',irep
          stop
 
        endif

!      0.2 reading VEG vegetation fraction from 'SURFPROP.VEGETAT'

       VEG=0._JPRB

       call facile(IREP,11,'SURF',1,'PROP.VEGETAT',VEG,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading surf PROP.VEGETAT in file1',irep
          stop

        endif

!      0.2.1 reading ZIVEG real va from 'SURFIND.VEG.DOMI'

       ZIVEG=0._JPRB

       call facile(IREP,11,'SURF',1,'IND.VEG.DOMI',ZIVEG,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading surf IND.VEG.DOMI in file1',irep
          stop

        endif

!      0.2.4 reading SAB percentage of sand  SURFPROP.SABLE

       SAB=SSABN

       call facile(IREP,11,'SURF',1,'PROP.SABLE  ',SAB,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading SURF PROP.SABLE   in file1',irep
          stop

        endif

!      0.2.5 reading ZD2 useful soil depth SURFEPAIS.SOL      

       ZD2=SDEPN

       call facile(IREP,11,'SURF',1,'EPAIS.SOL   ',ZD2,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading SURF EPAIS.SOL    in file1',irep
          stop

        endif

!      0.2.6 reading LAI leaf-area index SURFIND.FOLIAIRE 

       LAI=0._JPRB

       call facile(IREP,11,'SURF',1,'IND.FOLIAIRE',LAI,.FALSE.)

        if (irep/=0) then

          write(*,*) 'pb in reading SURF IND.FOLIAIRE in file1',irep
          stop

        endif

!       calculate  wsat(SAB,ZITM,ZIVEG) in this program wsat(i)       

  

        do i=1,inrgrpoi

           if ((ZITM(i)<0.5_JPRB).or.(ZIVEG(i)==REAL(NTVGLA,JPRB))) then

              wsat(i)=PWFC

             else

              zsab=max(ZEPS,SAB(i))
              wsat(i)=G1WSAT*zsab+G2WSAT 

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

            Wp(i)=zsur1(i)
             
				WPMX(i)=GCONV*ZD2(i)*wsat(i)

            Wp(i)=max(0._JPRB,min(Wp(i),WPMX(i)))
				 
				 if (NINT(ZIVEG(i))==NTVMER) then
				 	
				 Wp(i)=WPMX(i)
					
			    else if (NINT(ZIVEG(i))==NTVGLA) then
				 
				 Wp(i)=0._JPRB
					
				 endif

            zsur3(i)=Wp(i)  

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

            Wpi=zsur1(i)

            Wpi=max(0._JPRB,min(Wpi,GWPIMX,WPMX(i))-Wp(i))
				
				if (NINT(ZIVEG(i))==NTVMER) then
				 	
				Wpi=0._JPRB
					
			   else if (NINT(ZIVEG(i))==NTVGLA) then
				 
				Wpi=min(GWPIMX,WPMX(i))
					
				endif

            zsur3(i)=Wpi 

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

            Ws(i)=zsur1(i)
            WSMX(i)=GCONV*RD1*wsat(i)

             if (NINT(ZIVEG(i))==NTVMER) then
				 	
				 Ws(i)=WSMX(i)
					
			    else if (NINT(ZIVEG(i))==NTVGLA) then
				 
				 Ws(i)=0._JPRB
					
				 endif

            zsur3(i)=Ws(i)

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

            Wsi=zsur1(i)

 				Wsi=max(0._JPRB,min(Wsi,WSMX(i))-Ws(i))
				
				if (NINT(ZIVEG(i))==NTVMER) then
				 	
				Wsi=0._JPRB
					
			   else if (NINT(ZIVEG(i))==NTVGLA) then
				 
				Wsi=WPMX(i)
					
				endif

      		zsur3(i)=Wsi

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

       end

