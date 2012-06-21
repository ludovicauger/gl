SUBROUTINE lamflag_odb_select

#ifdef DOC

!**** *LAMFLAG_ODB_SELECT* - Select C+I observations and flag them

!-----------------------------------------------------------------------
!
!   PURPOSE
!   ---------
!   
!     This subroutine signals those reports in ODB which are needed
!     for ALADIN data assimilation input.  
!
!
!   METHOD
!   --------------
!
!     This subroutine is able to work in two modes, controlled by logical
!     key LOBSONLY.
!     
!     -Selection based on geographical position and observation
!      type (LOBSONLY=.F.).
!      In this mode the program scans through ODB for reports and if
!      the logical key for the observation type of a report is .T. 
!      (see namelist NAMFOBS) and it is inside the C+I zone, then
!      the following values will be put into ODB:
!
!        subtype@hdr=1
!        trlat@hdr=Y coordinate of report on the model grid
!        trlon@hdr=X coordinate of report on the model grid
!
!      If the LVAR=.F. (CANARI case), then reports in a CANZONE size
!      zone around the C+I domain are also accepted. The coordinates
!      can be computed in two ways: if LNEWGEOM=.F., then the origin of
!      the coordinate system is the "SW" corner of the whole domain 
!      otherwise the 
!      origin of the coordinate system is the centre of the C+I zone. 
!      For the rest of the reports the following values will be set:
!
!        subtype@hdr=0
!        trlat@hd=RMDI 
!        trlon@hdr=RMDI
! 
!      (For RMDI see module YOMANCS)
!
!     -Selection based on observation type only (LOBSONLY=.T.).
!      In this case the program scans through ODB for reports and 
!      if the logical key for the observation type of a report is .T. 
!      then the following value will be put into ODB:
!
!        subtype@hdr=1
!
!      Otherwise subtype will have a zero value:
!
!        subtype@hdr=0
!
!   NAMELISTS
!   ------------
!
!     For namelist description please see program documentation.
!
!
!   AUTHOR
!   ---------
!
!     W. SADIKI  2001-07
!
!
!   MODIFICATIONS
!   ---------------
!
!     S. KERTESZ 2001-09-28  rearrangement and selection based on obs type 
!     Z. SAHLAOUI  02-04-01  phase to CY25
!     S. KERTESZ 2002-07-05  fixing bugs
!     C. FISCHER 2002-09-19  plug in the model library geometry EGG* and 
!                            change SUBTYPE into ZONE
!     C. FISCHER 2002-10-10  introduce REDZONE (reduction inside C+I border)
!     C. FISCHER 2003-04-09  phase to CY26
!
!
!---------------------------------------------------------------------------
#endif


!-------------------------------------------------------
!  Declaration of variables
!-------------------------------------------------------


USE YOMDB
USE EGGPACK
USE EGGANGLES

#include "tsmbkind.h"

IMPLICIT NONE

LOGICAL :: LVAR,LNEWGEOM,LOBSONLY
LOGICAL :: LSYNOP,LAIREP,LSATOB,LDRIBU,LTEMP,LPILOT,LSATEM,LPAOB,LSCATT
LOGICAL :: LLOBSOK,LLOBSCHK(1:9)
CHARACTER(LEN=80) :: CN  
INTEGER_M :: INFO(2), JOBS, INBOBS, INBOBSVAR, INBOBSOI, IN=13  
INTEGER_M :: NDLUN, NDLUX, NDGUX, NDGUN, IOTP, IOBSSEL(1:9),IOBSTOTAL(1:9)

TYPE (LOLA) :: REF0_COORD,REF_COORD,ORIGIN_COORD,ORIGIN0_COORD,OBS0_COORD,OBS_COORD
TYPE (XY) :: OBS0_XY, OBS_XY
TYPE (PARAM_PROJ) :: P_PJ

REAL_B :: ZINFO, ZEXTX, ZEXTY, ZX, ZY, ZX1, ZX2, ZY1, ZY2, ZXL1, ZXL2,&
          &ZYL1, ZYL2, ZLATLIM, ZD2R, Z2PI, ZTPI, ZRT, ZRMDI, ZXHALF, ZYHALF, ZCANZONE
REAL_B :: ELON0, ELAT0, ELONC, ELATC, EDELX, EDELY, CANZONE, REDZONE
REAL_B :: ORIGIN_LAT_IN_RAD


NAMELIST /NAMFCNT/LOBSONLY
NAMELIST /NAMFGEOM/ELAT0, ELON0, ELATC, ELONC, EDELX, EDELY, NDLUN, NDGUN, NDLUX, NDGUX,&
                 &CANZONE, LVAR, LNEWGEOM, REDZONE 
NAMELIST /NAMFOBS/LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM,&
                 &LPAOB,LSCATT


#include "openmp_obs.h"
!VERIFICATION
print*,"############  ENTREE DANS LAMFLAG_OBS_SELECT #################"



!-------------------------------------------
! Default namelist values
!-------------------------------------------

 REDZONE=_ZERO_

 LOBSONLY=.FALSE.
 LSYNOP=.TRUE.
 LAIREP=.TRUE.
 LSATOB=.TRUE.
 LDRIBU=.TRUE.
 LTEMP=.TRUE.
 LPILOT=.TRUE.
 LSATEM=.TRUE.
 LPAOB=.TRUE.
 LSCATT=.TRUE.

!--------------------------------------------
!  Get namelists
!--------------------------------------------
  
 CN='NAMELIST'
 OPEN (IN,file=CN,STATUS='UNKNOWN')
 READ(IN,NAMFCNT)
 READ(IN,NAMFGEOM)
 READ(IN,NAMFOBS) 
 CLOSE(IN)

 LLOBSCHK(1)=LSYNOP
 LLOBSCHK(2)=LAIREP
 LLOBSCHK(3)=LSATOB
 LLOBSCHK(4)=LDRIBU
 LLOBSCHK(5)=LTEMP
 LLOBSCHK(6)=LPILOT
 LLOBSCHK(7)=LSATEM
 LLOBSCHK(8)=LPAOB
 LLOBSCHK(9)=LSCATT
 
 ZEXTX=1000.0_JPRB*CANZONE/EDELX
 ZEXTY=1000.0_JPRB*CANZONE/EDELY 
 
!------------------------------------------
!   1 - Prepare geographical selection
!------------------------------------------
 
 IF(.NOT.LOBSONLY) THEN
  
   !------------------------------------------
   ! 1.1 -  Define fundamental constants
   !------------------------------------------

    ZTPI=2._JPRB*asin(1.)
    ZRT=6371229._JPRB
    ZRMDI=-2147483647
    ZD2R=ZTPI/180._JPRB
    ZLATLIM=ZTPI/4.0_JPRB

   !-----------------------------------------------------------
   ! 1.2 -  Creation of structure definition projection type
   !-----------------------------------------------------------
   
    REF_COORD%LAT=ELAT0
    REF_COORD%LON=ELON0
    P_PJ=REF_DATAS(ANGLE_DOMAIN_LOLAS(REF_COORD,ZTPI,"-+","D"),ZTPI,ZRT)
    CALL  INFO_PP_PRINT(P_PJ)
 
   !-----------------------------------------------------------
   ! 1.3 -  Creation of structure definition projection type
   !-----------------------------------------------------------

    ORIGIN0_COORD%LAT=ELATC
    ORIGIN0_COORD%LON=ELONC
    ORIGIN_COORD=ANGLE_DOMAIN_LOLAS(ORIGIN0_COORD,ZTPI,"-+","D")
    ORIGIN_LAT_IN_RAD=ELATC*ZD2R

    !print*,'ORIG_COORIN',ORIGIN_COORD%LAT,' ',ORIGIN_COORD%LON
   
   !------------------------------------------------------------------------
   ! 1.4 - Compute the limits of C+I domain in the working grid
   !------------------------------------------------------------------------    
    
    IF ( LNEWGEOM ) THEN
      ZX1 = - REAL(NDLUX-NDLUN)/2._JPRB
      ZX2 =   REAL(NDLUX-NDLUN)/2._JPRB
      ZY1 = - REAL(NDGUX-NDGUN)/2._JPRB
      ZY2 =   REAL(NDGUX-NDGUN)/2._JPRB
    ELSE 
      ZX1 = REAL(NDLUN-1)
      ZX2 = REAL(NDLUX-1)
      ZY1 = REAL(NDGUN-1)
      ZY2 = REAL(NDGUX-1)
      ZXHALF=REAL(NDLUX-NDLUN)/2._JPRB
      ZYHALF=REAL(NDGUX-NDGUN)/2._JPRB
    ENDIF 

    print*,' Limits of C+I before reduction of zone '
    print*,'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

    ZX1 = ZX1 + 1000.0_JPRB*REDZONE/EDELX
    ZX2 = ZX2 - 1000.0_JPRB*REDZONE/EDELX
    ZY1 = ZY1 + 1000.0_JPRB*REDZONE/EDELY
    ZY2 = ZY2 - 1000.0_JPRB*REDZONE/EDELY

    print*,' Limits of C+I after reduction of zone '
    print*,'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

   !---------------------------------------------------------------------------
   ! 1.5 - Compute the limits of the CANARI domain in the working grid 
   !       (default value = C+I+1500km)
   !--------------------------------------------------------------------------- 
 
    ZXL1 = ZX1 - ZEXTX
    ZXL2 = ZX2 + ZEXTX
    ZYL1 = ZY1 - ZEXTY
    ZYL2 = ZY2 + ZEXTY

    !print*,'ZXL1=',ZXL1,' ZXL2=',ZXL2,' ZYL1=',ZYL1,' ZYL2=',ZYL2

ENDIF

!------------------------------------------------ 
! 2. get db:
!------------------------------------------------ 
  
 INFO(:)=0
  
 CALL GETDB('SMALL',0,INBOBS,INFO,0,ZINFO,0,-1,-1,-1,-1,-1,-1)

 IF (INBOBS == 0) RETURN
  
 INBOBSVAR=0
 INBOBSOI=0
 IOBSTOTAL(:)=0
 IOBSSEL(:)=0

!---------------------------------------------------------- 
! 3. Loop over obs if only obstype selection is recquired
!---------------------------------------------------------- 
  
 IF (LOBSONLY) THEN   
   loop_obs1 : DO JOBS=1,INBOBS
      ROBHDR(JOBS,MDB_ZONE_AT_HDR)=0 
      IOTP=NINT(ROBHDR(JOBS,MDBOTP))
     
      IF (IOTP >= 1 .AND. IOTP <= 9) THEN
         IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1
         IF(LLOBSCHK(IOTP)) THEN
           ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
           IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
         ENDIF
      ELSE
        print *,'INVALID OBSTYPE =', IOTP
      ENDIF 
   ENDDO loop_obs1
 ENDIF 

!---------------------------------------------------------- 
! 4. - Loop over obs if geogr. (and obstype) selection is
!      recquired
!---------------------------------------------------------- 
 
 IF (.NOT.LOBSONLY) THEN 
   
   loop_obs2 : DO JOBS=1,INBOBS
     ROBHDR(JOBS,MDB_ZONE_AT_HDR)=0 
    
     IOTP=NINT(ROBHDR(JOBS,MDBOTP))
     OBS0_COORD%LAT=ROBHDR(JOBS,MDBLAT)
     OBS0_COORD%LON=ROBHDR(JOBS,MDBLON)
     OBS_COORD=ANGLE_DOMAIN_LOLAS(OBS0_COORD,ZTPI,"-+","R")
     !print*, 'OBSOLAT:',ROBHDR(JOBS,MDBLAT),'->',OBS_COORD%LAT
     !print*, 'OBSOLON:',ROBHDR(JOBS,MDBLON),'->',OBS_COORD%LON
   
     IF (IOTP >= 1 .AND. IOTP <= 9) THEN
        LLOBSOK=LLOBSCHK(IOTP)
        IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1    
     ELSE
        LLOBSOK=.FALSE.
        print *,'INVALID OBSTYPE =', IOTP
     ENDIF 
     
     !---------------------------------------------------------- 
     !  Check whether obs-lat is not too far from center-lat.
     !----------------------------------------------------------
 
     IF ( LLOBSOK .AND. ABS(OBS_COORD%LAT-ORIGIN_LAT_IN_RAD) < ZLATLIM ) THEN
        
        !---------------------------------------------------------------
        ! Transformation from the sphere to the working grid
        !---------------------------------------------------------------
        
        OBS0_XY=LATLON_TO_XY_S(OBS_COORD,P_PJ,ZTPI)

        !print*, 'OBSOX:',OBS0_XY%X
        !print*, 'OBSOY:',OBS0_XY%Y

        !---------------------------------------------------------
        ! COMPUTE COORDINATES (WITH DOMAIN CENTER AS ORIGIN)
        !---------------------------------------------------------
        
        OBS_XY=XY_STD_TO_NEW_ORIGIN_S(ORIGIN_COORD,OBS0_XY,P_PJ,ZTPI)
        ! print*, '   OBS:',OBS0_XY%X,OBS0_XY%Y
  
        ZX=OBS_XY%X
        ZY=OBS_XY%Y

        ZX=ZX/EDELX
        ZY=ZY/EDELY 
     
        !----------------------------------------
        ! Translation in the case of old grid 
        !----------------------------------------
        
        IF ( .NOT.LNEWGEOM ) THEN  
          ZX=ZX+ZXHALF
          ZY=ZY+ZYHALF
        ENDIF
        !print*, 'OBS:',OBS_COORD%LAT/ZD2R,OBS_COORD%LON/ZD2R,OBS_XY%X,OBS_XY%Y,ZX,ZY
 
        !---------------------------
        ! Select C+I 
        !---------------------------

        IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) then
           INBOBSVAR=INBOBSVAR+1
           ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
           ROBHDR(JOBS,MDBTLA) = ZY
           ROBHDR(JOBS,MDBTLO) = ZX 
           IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
           !print*,'ZX_C+I=',ZX,' ZY_C+I=',ZY
           !print*,'lat(obs)_C+I=',zlat,' lon(obs)_C+I=',zlon
        ENDIF
   
        !------------------------------------------
        ! Select data in the 1500km region around 
        ! C+I for CANARI
        !------------------------------------------

        IF ( .NOT.LVAR ) THEN
           IF (( ZX >= ZXL1.AND. ZX < ZX1.AND.ZY >= ZY1.AND. ZY <= ZY2 ).OR.&
               ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY >= ZYL1.AND. ZY < ZY1 ).OR.&
               ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY > ZY2.AND. ZY <= ZYL2 ).OR.&
               ( ZX > ZX2.AND. ZX <= ZXL2.AND.ZY >= ZY1.AND. ZY <= ZY2 )) then
                 INBOBSOI=INBOBSOI+1
                 ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
                 ROBHDR(JOBS,MDBTLA)=ZY
                 ROBHDR(JOBS,MDBTLO)=ZX
                 IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
           ENDIF
        ENDIF
      ENDIF
   
   ENDDO loop_obs2
   
  !--------------------------------------
  ! Output listing
  !--------------------------------------
   
   print*,'' 
   print*,'LAMFLAG: C+I LISTNING'
   print*,'------------------------------------' 
   print*,'Obs num=',INBOBS
   print*,'Obs for C+I=',INBOBSVAR
   print*,'Obs around C+I for CANARI=',INBOBSOI
   print*,'------------------------------------'  
   print*,''
 
 ENDIF

!---------------------------------------------- 
! 5. put db
!---------------------------------------------- 
   
 CALL PUTDB('SMALL',0,INBOBS,INFO,0,ZINFO,0)

!------------------------------------------
! 6. Output listing obstype
!------------------------------------------

 print*,''
 print*,'LAMFLAG: OBSERVATION LISTING'
 print*,'---------------------------------------------'
 print*,'OBSTYPE      STATUS      TOTAL      SELECTED'
 print*,'---------------------------------------------'
 print "(A,3x,L8,6x,I7,7X,I7)", " SYNOP ",LLOBSCHK(1),IOBSTOTAL(1),IOBSSEL(1)
 print "(A,3x,L8,6x,I7,7X,I7)", " AIREP ",LLOBSCHK(2),IOBSTOTAL(2),IOBSSEL(2)
 print "(A,3x,L8,6x,I7,7X,I7)", " SATOB ",LLOBSCHK(3),IOBSTOTAL(3),IOBSSEL(3)
 print "(A,3x,L8,6x,I7,7X,I7)", " DRIBU ",LLOBSCHK(4),IOBSTOTAL(4),IOBSSEL(4)
 print "(A,3x,L8,6x,I7,7X,I7)", " TEMP  ",LLOBSCHK(5),IOBSTOTAL(5),IOBSSEL(5)
 print "(A,3x,L8,6x,I7,7X,I7)", " PILOT ",LLOBSCHK(6),IOBSTOTAL(6),IOBSSEL(6)
 print "(A,3x,L8,6x,I7,7X,I7)", " SATEM ",LLOBSCHK(7),IOBSTOTAL(7),IOBSSEL(7)
 print "(A,3x,L8,6x,I7,7X,I7)", " PAOB  ",LLOBSCHK(8),IOBSTOTAL(8),IOBSSEL(8)
 print "(A,3x,L8,6x,I7,7X,I7)", " SCATT ",LLOBSCHK(9),IOBSTOTAL(9),IOBSSEL(9)
 print*,''

 END SUBROUTINE lamflag_odb_select


