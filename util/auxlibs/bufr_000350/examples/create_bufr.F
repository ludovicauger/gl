C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

       PROGRAM BUFR
C
C**** *BUFR*
C
C
C     PURPOSE.
C     --------
C         An example of using Bufr packing/unpacking software.
C         It will create synop data in bufr edition 4 
C
C
C**   INTERFACE.
C     ----------
C
C          NONE.
C
C     METHOD.
C     -------
C
C          NONE.
C
C
C     EXTERNALS.
C     ----------
C
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       05/04/2005.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
      IMPLICIT LOGICAL(O,G), CHARACTER*8(C,H,Y)
C
C
      PARAMETER(JSUP =  9,JSEC0=   3,JSEC1= 40,JSEC2=4096,JSEC3=    4,
     1          JSEC4=2,JELEM=160000,JSUBS=400,JCVAL=150 ,JBUFL=512000,
#ifdef JBPW_64
     2          JBPW =  64,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#else
     2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#endif
     3          JWORK=4096000,JKEY=46)

C
      PARAMETER (KDLEN=200,KELEM=4000)
      parameter (KVALS=4000,KVALS1=4000)
C 
      DIMENSION KBUFR(JBUFL)
      DIMENSION KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      DIMENSION KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      DIMENSION KEY  (JKEY)
      DIMENSION ISUP(JSUP)  ,ISEC0(JSEC0),ISEC1(JSEC1)
      DIMENSION ISEC2(JSEC2),ISEC3(JSEC3),ISEC4(JSEC4)
C
#ifndef R_4
      REAL*8  VALUES(KVALS),VALUE(KVALS1)
      REAL*8  RQV(KELEM)
      REAL*8  RVIND
#else
      REAL    VALUES(KVALS),VALUE(KVALS1)
      REAL    RQV(KELEM)
      REAL    RVIND
#endif

      DIMENSION KTDLST(KELEM),KTDEXP(KELEM),KRQ(KELEM)
      DIMENSION ITDLST(KELEM),ITDEXP(KELEM)
      DIMENSION KDATA(KDLEN),IDATA(KDLEN)
C
      CHARACTER*8  CF
      CHARACTER*64 CNAMES(KELEM),CNAME(KELEM)
      CHARACTER*24 CUNITS(KELEM),CUNIT(KELEM)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 CVAL (KVALS1)
      CHARACTER*80 YENC
C
C                                                                       
C     ------------------------------------------------------------------
C*          1. INITIALIZE CONSTANTS AND VARIABLES.
C              -----------------------------------
 100  CONTINUE
C
C
      RVIND=1.7E38
C
 
      CALL PBOPEN(IUNIT1,'synop.bufr','W',IRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED ON synop.dat'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
C

C
C     INITIALIZE DELAYED REPLICATION FACTORS OR REFERENCE VALUES ETD.
C
      DO 101 I=1,KDLEN
      KDATA(I)=0
      VALUES(I)=RVIND
 101  CONTINUE
C
      KDATA(1)=10
c
      KDLENG=3
C
C
C     SET DATA DECSRIPTORS
C

 
      ktdlst(    1)=  301001
      ktdlst(    2)=  001011
      ktdlst(    3)=  001003
      ktdlst(    4)=  002001
      ktdlst(    5)=  301011
      ktdlst(    6)=  301012
      ktdlst(    7)=  301021
      ktdlst(    8)=  007030
      ktdlst(    9)=  007031
      ktdlst(   10)=  302001
      ktdlst(   11)=  007004
      ktdlst(   12)=  010009
!                Temperature data
      ktdlst(   13)=  007032
      ktdlst(   14)=  012101
      ktdlst(   15)=  012103
      ktdlst(   16)=  013003
!                Visibility data
      ktdlst(   17)=  007032
      ktdlst(   18)=  020001
!                Precipitation past 24 hours
      ktdlst(   19)=  007032
      ktdlst(   20)=  013023
      ktdlst(   21)=  007032
!                Cloud data
      ktdlst(   22)=  302004
      ktdlst(   23)=  101004
      ktdlst(   24)=  302005
!                Clouds with bases below station level
      ktdlst(   25)=  105003
      ktdlst(   26)=  008002
      ktdlst(   27)=  020011
      ktdlst(   28)=  020012
      ktdlst(   29)=  020014
      ktdlst(   30)=  020017
!                State of ground, snow depth, ground minimum temperature
      ktdlst(   31)=  020062
      ktdlst(   32)=  013013
      ktdlst(   33)=  012113
!                Present weather
      ktdlst(   34)=  020003
      ktdlst(   35)=  004024
      ktdlst(   36)=  020004
      ktdlst(   37)=  020005
!                Evaporation measurements
      ktdlst(   38)=  004024
      ktdlst(   39)=  002004
      ktdlst(   40)=  013033
!                Sunshine data
      ktdlst(   41)=  004024
      ktdlst(   42)=  014031
!                Radiation data
      ktdlst(   43)=  004025
      ktdlst(   44)=  014002
      ktdlst(   45)=  014004
      ktdlst(   46)=  014016
      ktdlst(   47)=  014028
      ktdlst(   48)=  014029
      ktdlst(   49)=  014030
!                Precipitation measurements 
      ktdlst(   50)=  007032
      ktdlst(   51)=  102002
      ktdlst(   52 )= 004024
      ktdlst(   53)=  013011
!                Extreme temperature data
      ktdlst(   54)=  007032
      ktdlst(   55)=  101002
      ktdlst(   56)=  004024
      ktdlst(   57)=  012111
      ktdlst(   58)=  004024
      ktdlst(   59)=  012112
!                Wind data
      ktdlst(   60)=  007032
      ktdlst(   61)=  002002
      ktdlst(   62)=  008021
      ktdlst(   63)=  004025
      ktdlst(   64)=  011001
      ktdlst(   65)=  011002
      ktdlst(   66)=  008021
      ktdlst(   67)=  103002
      ktdlst(   68)=  004025
      ktdlst(   69)=  011043
      ktdlst(   70)=  011041
 
      ktdlen=70

 
      values(     1)=13.     !  001001  WMO BLOCK NUMBER                          NUMERIC           
      values(     2)=272.    !  001002  WMO STATION NUMBER                        NUMERIC           
      values(     3)=1009.   !  001011  SHIP OR MOBILE LAND STATION IDENTIFIER    CCITTIA5          
      values(     4)=6.      !  001003  WMO REGION NUMBER/GEOGRAPHICAL AREA       CODE TABLE 001003 
      values(     5)=0.      !  002001  TYPE OF STATION                           CODE TABLE 002001 
      values(     6)=2005.   !  004001  YEAR                                      YEAR              
      values(     7)=12.     !  004002  MONTH                                     MONTH             
      values(     8)=1.      !  004003  DAY                                       DAY               
      values(     9)=12.     !  004004  HOUR                                      HOUR              
      values(    10)=0.      !  004005  MINUTE                                    MINUTE            
      values(    11)=44.82   !  005001  LATITUDE (HIGH ACCURACY)                  DEGREE            
      values(    12)=20.28   !  006001  LONGITUDE (HIGH ACCURACY)                 DEGREE            
      values(    13)=96      !  007030  HEIGHT OF STATION GROUND ABOVE MEAN SEA   M                 

!                Pressure
      values(    14)=99      !  007031  HEIGHT OF BAROMETER ABOVE MEAN SEA LEVEL  M                 
      values(    15)=1014.   !  010004  PRESSURE                                  PA                
      values(    16)=1026.1  !  010051  PRESSURE REDUCED TO MEAN SEA LEVEL        PA                
      values(    17)=-190.   !  010061  3 HOUR PRESSURE CHANGE                    PA                
      values(    18)=7.      !  010063  CHARACTERISTIC OF PRESSURE TENDENCY       CODE TABLE 010063 
      values(    19)=rvind   !  007004  PRESSURE                                  PA                
      values(    20)=rvind   !  010009  GEOPOTENTIAL HEIGHT                       GPM               

!                      Temperature data
      values(    21)=2.      !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    22)=292.6   !  012101  TEMPERATURE/DRY BULB TEMPERATURE          K                 
      values(    23)=288.    !  012103 DEW-POINT TEMPERATURE                      K
      values(    24)=rvind   !  013003  RELATIVE HUMIDITY                         %                 

!                Visibility data
      values(    25)=1.      !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    26)=20000   !  020001  HORIZONTAL VISIBILITY                     M                 

!                Precipitation past 24 hours
      values(    27)=0.3     !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    28)=rvind   !  013023  TOTAL PRECIPITATION PAST 24 HOURS         KG/M**2           
      values(    29)=rvind   !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 

!                Cloud data
      values(    30)=40.     !  020010  CLOUD COVER (TOTAL)                       %                 
      values(    31)=1.      !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    32)=0.      !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    33)=8000.   !  020013  HEIGHT OF BASE OF CLOUD                   M                 
      values(    34)=30.     !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    35)=20.     !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    36)=11.     !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    37)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    38)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    39)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    40)=rvind   !  020013  HEIGHT OF BASE OF CLOUD                   M                 
      values(    41)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    42)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    43)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    44)=rvind   !  020013  HEIGHT OF BASE OF CLOUD                   M                 
      values(    45)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    46)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    47)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    48)=rvind   !  020013  HEIGHT OF BASE OF CLOUD                   M                 
      values(    49)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    50)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    51)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    52)=rvind   !  020013  HEIGHT OF BASE OF CLOUD                   M                 

!                Clouds with bases below station level
      values(    53)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    54)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    55)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    56)=rvind   !  020014  HEIGHT OF TOP OF CLOUD                    M                 
      values(    57)=rvind   !  020017  CLOUD TOP DESCRIPTION                     CODE TABLE 020017 
      values(    58)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    59)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    60)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    61)=rvind   !  020014  HEIGHT OF TOP OF CLOUD                    M                 
      values(    62)=rvind   !  020017  CLOUD TOP DESCRIPTION                     CODE TABLE 020017 
      values(    63)=rvind   !  008002  VERTICAL SIGNIFICANCE (SURFACE OBSERVATI  CODE TABLE 008002 
      values(    64)=rvind   !  020011  CLOUD AMOUNT                              CODE TABLE 020011 
      values(    65)=rvind   !  020012  CLOUD TYPE                                CODE TABLE 020012 
      values(    66)=rvind   !  020014  HEIGHT OF TOP OF CLOUD                    M                 
      values(    67)=rvind   !  020017  CLOUD TOP DESCRIPTION                     CODE TABLE 020017 

!                State of ground, snow depth, ground minimum temperature
      values(    68)=rvind   !  020062  STATE OF THE GROUND (WITH OR WITHOUT SNO  CODE TABLE 020062 
      values(    79)=rvind   !  013013  TOTAL SNOW DEPTH                          M                 
      values(    70)=rvind   !  012113  GROUND MINIMUM TEMPERATURE, PAST 12 HOUR  K                 

!                Present weather
      values(    71)=2.      !  020003  PRESENT WEATHER                           CODE TABLE 020003 
      values(    72)=24.     !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    73)=1.      !  020004  PAST WEATHER (1)                          CODE TABLE 020004 
      values(    74)=1.      !  020005  PAST WEATHER (2)                          CODE TABLE 020005 

!                Evaporation measurements
      values(    75)=rvind   !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    76)=rvind   !  002004  TYPE OF INSTRUMENTATION FOR EVAPORATION   CODE TABLE 002004 
      values(    77)=rvind   !  013033  EVAPORATION/EVAPOTRANSPIRATION            KG/M**2           

!                Sunshine data
      values(    78)=rvind   !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    79)=rvind   !  014031  TOTAL SUNSHINE                            MINUTE            

!                Radiation data
      values(    80)=rvind   !  004025  TIME PERIOD OR DISPLACEMENT               MINUTE            
      values(    81)=rvind   !  014002  LONG-WAVE RADIATION,INTEGRATED OVER PERI  J/M**2            
      values(    82)=rvind   !  014004  SHORT-WAVE RADIATION,INTEGRATED OVER PER  J/M**2            
      values(    83)=rvind   !  014016  NET RADIATION,INTEGRATED OVER PERIOD SPE  J/M**2            
      values(    84)=rvind   !  014028  GLOBAL SOLAR RADIATION INTEGRATED OVERPE  J/M**2            
      values(    85)=rvind   !  014029  DIFFUSE SOLAR RADIATION INTEGRATED OVERP  J/M**2            
      values(    86)=rvind   !  014030  DIRECT SOLAR RADIATION INTEGRATED OVERPE  J/M**2            

!                Precipitation measurements
      values(    87)=0.   !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    88)=-6   !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    89)=2.   !  013011  TOTAL PRECIPITATION/TOTAL WATER EQUIVALE  KG/M**2           

!                Extreme temperature data
      values(    90)=rvind   !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    91)=rvind   !  013011  TOTAL PRECIPITATION/TOTAL WATER EQUIVALE  KG/M**2           
      values(    92)=rvind   !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    93)=-24     !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    94)=0       !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    95)=275.22  !  012111  MAXIMUM TEMPERATURE,AT HEIGHT AND OVER P  K                 
      values(    96)=-6      !  004024  TIME PERIOD OR DISPLACEMENT               HOUR              
      values(    97)=268.7   !  012112  MINIMUM TEMPERATURE,AT HEIGHT AND OVER P  K                 

!                Wind data
      values(    98)=10.     !  007032  HEIGHT OF SENSOR ABOVE LOCAL GROUND ( OR  M                 
      values(    99)=1.      !  002002  TYPE OF INSTRUMENTATION FOR WIND MEASURE  FLAG TABLE 002002 
      values(   100)=2.      !  008021  TIME SIGNIFICANCE                         CODE TABLE 008021 
      values(   101)=-10.     !  004025  TIME PERIOD OR DISPLACEMENT               MINUTE            
      values(   102)=100.    !  011001  WIND DIRECTION                            DEGREE TRUE       
      values(   103)=1.      !  011002  WIND SPEED                                M/S               
      values(   104)=rvind   !  008021  TIME SIGNIFICANCE                         CODE TABLE 008021 
      values(   105)=rvind   !  004025  TIME PERIOD OR DISPLACEMENT               MINUTE            
      values(   106)=rvind   !  011043  MAXIMUM WIND GUST DIRECTION               DEGREE TRUE       
      values(   107)=rvind   !  011041  MAXIMUM WIND SPEED (GUSTS)                M/S               
      values(   108)=rvind   !  004025  TIME PERIOD OR DISPLACEMENT               MINUTE            
      values(   109)=rvind   !  011043  MAXIMUM WIND GUST DIRECTION               DEGREE TRUE       
      values(   110)=rvind   !  011041  MAXIMUM WIND SPEED (GUSTS)                M/S               
C
C     SET CCITTIA5 STATION OR SITE NAME

      cvals(1)='SURCIN'
C
C
C     SECTION 0 CONTENT
C
      KSEC0(1)=0      ! TOTAL LENGTH OF SECTION 0
      KSEC0(2)=0      ! TOTAL LENGTH OF BUFR MESSAGE
      KSEC0(3)=4      ! BUFR EDITION NUMBER
C
C     SECTION 1 CONTENT
C
      KSEC1(1)=22    ! TOTTAL LENGTH OF SECTION 1 (  set to 18 for edition <= 3)
      KSEC1(2)=4     ! BUFR EDITION NUMBER
      KSEC1(3)=98    ! ORIGINATING CENTRE
      KSEC1(4)=1     ! UPDATE SEQUENCE NUMBER
      KSEC1(5)=0  !128   ! FLAG (PRESENCE OF SECTION 2)
      KSEC1(6)=0     ! BUFR MESSAGE TYPE
      KSEC1(7)=1     ! BUFR_MESSAGE SUBTYPE
      KSEC1(8)=1     ! VERSION NUMBER OF LOCAL TABLE USED
      KSEC1(9)=nint(values(6)) 
      if(KSEC1(2).le.3) then
        if(ksec1(9).gt.2000) then
           ksec1(9)=ksec1(9)-2000
        else
           ksec1(9)=ksec1(9)-1900
        end if
      end if
      KSEC1(10)=nint(values(7))
      KSEC1(11)=nint(values(8))   ! DAY
      KSEC1(12)=nint(values(9))   ! HOUR
      KSEC1(13)=nint(values(10))   ! MINUTE
      KSEC1(14)=0    ! BUFR MASTER TABLE( ZERO) FOR METEOROLOGICAL DATA)
      KSEC1(15)=12    ! VERSION NUMBER OF MASTER TABLE USED
      KSEC1(16)=0    ! ORIGINATING SUB-CENTRE
      KSEC1(17)=0    ! International sub-category
      KSEC1(18)=0    ! Second
      
C
C     SECTION 2 CONTENT
C
      KSEC2(1)=52
C
      DO 110 I=2,JSEC2
      KSEC2(I)=0
 110  CONTINUE
C
C     SECTION 3 CONTENT
C
      KSEC3(1)=0     ! TOTAL LENGTH OF SECTION 3
      KSEC3(2)=0     ! RESERVED
      KSEC3(3)=1
      KSEC3(4)=0     ! 64 FOR COMPRESSION/ 0 MANY SUBSETS
C
      IREP=0
C
C
C*          6. PACK BUFR MESSAGE
C              -----------------
 600  CONTINUE
C
C---------------------------------------------------------------
C              This call is not needed for packing. It just 
C              prints expanded list corresponding to ktdlst sequence
C              and delayed replications in kdata array. This four
C              lines can be deleted or commented out.
      K=1
      CALL BUXDES(K,KSEC1,KTDLEN,KTDLST,KDLENG,KDATA,KELEM,
     1            KTDEXL,KTDEXP,CNAMES,CUNITS,KERR)
C
      IF(KERR.NE.0) CALL EXIT(2)
C---------------------------------------------------------------
C
C
C*          6.2 ENCODE DATA INTO BUFR MESSAGE.
C               ------------------------------
 620  CONTINUE
C
      KBUFL=3000
      KPMISS=1
      KPRUS=1
      NOKEY=0
      CALL BUPRQ(KPMISS,KPRUS,NOKEY)
C
      KERR=0
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
     1             KTDLEN,KTDLST,KDLENG,KDATA,KELEM,
     2             KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
C

      IF(KERR.GT.0) THEN
         CALL EXIT(2)
      ELSEIF(KERR.lt.0) then
         print*,'Encoding return_code=',kerr
      END IF 
c
      ILEN=KBUFL*JBPW/8
C
      IERR=0
      CALL PBWRITE(IUNIT1,KBUFR,ILEN,IERR)
      IF(IERR.LT.0) THEN
         PRINT*,'ERROR WRITING INTO TARGET FILE.'
         CALL EXIT(2)
      END IF

C
C     -----------------------------------------------------------------
C*          7. UNPACK MESSAGE.
C              -------------
 700  CONTINUE
C
      DO 702 I=1,KVALS1
      VALUE(I)=RVIND
 702  CONTINUE
c
 701  CONTINUE
C
      CALL BUFREX(KBUFL,KBUFR,ISUP,ISEC0 ,ISEC1,ISEC2 ,ISEC3 ,ISEC4,
     1            KELEM,CNAME,CUNIT,KVALS1,VALUE,CVAL,IERR)
c
      IF(IERR.NE.0) CALL EXIT(2)
C
      CALL BUPRS0(ISEC0)
      CALL BUPRS1(ISEC1)
      CALL BUUKEY(ISEC1,ISEC2,KEY,ISUP,KERR)
      CALL BUPRS2(ISUP ,KEY)
      ISUBSET=1
      CALL BUSEL2(ISUBSET,KELEM,KTDLEN,KTDLST,KTDEXL,KTDEXP,CNAMES,
     1            CUNITS,IERR)
      CALL BUPRS3(ISEC3,KTDLEN,KTDLST,KTDEXL,KTDEXP,KELEM,CNAME)
C
      WRITE(*,'(a,$)') ' STARTING SUBSET TO BE PRINTED : '
      READ(*,'(I5)')   IST
      WRITE(*,'(a,$)') ' ENDING SUBSET TO BE PRINTED : '
      READ(*,'(I6)')   IEND
C
      ICODE=0
      CALL BUPRT(ICODE,IST,IEND,KELEM,CNAME,CUNIT,CVAL,
     1           KVALS1,VALUE,ISUP,ISEC1,IERR)
C
C      
      IREP=IREP+1
C   
      IF(IREP.GT.3) GO TO 900 
      GO TO 900
C
 810  CONTINUE
C
      WRITE(*,'(1H ,A)') 'OPEN ERROR ON INPUT FILE'
      GO TO 900
C      
 800  CONTINUE
C
      IF(IERR.EQ.-1) THEN
         print*,'Number of records processed ',IREP
      ELSE
         print*,' BUFR : error= ',ierr
      END IF
C
 900  CONTINUE
C
      STOP
      END
