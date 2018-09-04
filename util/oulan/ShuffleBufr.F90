PROGRAM SHUFFLEBUFR
!
!     PROGRAM SHUFFLEBUFR
!     Split and shuffle BUFR file into specific BUFR files for OULAN/BATOR
!
!     Usage: SHUFFLEBUFR -i <bufr_file> [-s1|-s2|-s3] [-a] [-r]
!
!     Author: Andrea Storto, Feb.2007
!
!     Modifications
!     ---------------
!     05.03.07 -- A.Storto: Extraction of ship data
!     06.03.07 -- A.Storto: Cleaning and improved subtypes handling
!     24.04.07 -- A.Storto: Extraction of europrofilers
!     27.04.07 -- A.Storto: Extraction of aircraft data
!     23.05.07 -- A.Storto: Extraction of SATOB/AMV 
!     25.05.07 -- A.Storto: Extraction of ATOVS/AMSU-A and AMSU-B
!     29.05.07 -- A.Storto: Modifications of BUFR arrays dimensions
!     17.07.07 -- A.Storto: Support to METOP and improved ATOVS selection
!     08.11.07 -- A.Storto: Support to IASI data
!     15.01.08 -- A.Storto: Support to GPS-ZTD
!     23.05.08 -- A.Storto: Support to Scatterometers data
!     22.09.08 -- A.Storto: Better handling of TEMP subtypes
!     25.09.12 -- E.Whelan: Better handling of BUFR types/subtypes 
!     19.06.15 -- B.Amstrup: adding WIGOS AMDAR/E-AMDAR
!     14.03.17 -- A.Hernandez: minor changes for SATOB/AMV, including bug fix affecting reports for AMVs from MARS
!     25.08.18 -- E.Whelan: Whitespace change + better handling of BUFR types/subtypes 
!
!
!     SYNOP (land/auto)      -> synop
!     TEMP  (land)           -> temp
!     TEMP  (ship)           -> temps
!     TEMP  (drop)           -> tempd
!     TEMP  (mobile)         -> tempm
!     PILOT (land/ship)      -> pilo
!     EUROPR(land/ship)      -> europ
!     BUOY  (dribu)          -> buoy
!     AIREP                  -> airep
!     AMDAR                  -> amdar
!     E-AMDAR (WIGOS)        -> eamda
!     ACARS                  -> acars
!     MODE-S EHS             -> modes
!     SATOB/AMV              -> satob2,3,4,5,6,7  
!     ATOVS                  -> amsua, amsub, mhs, atms
!     IASI                   -> iasi
!     CrIS                   -> cris
!     GPS-ZTD                -> gpsso
!     QUICKSCAT              -> qscat
!     ASCAT                  -> ascat
!     GPSRO                  -> gpsro
!

  IMPLICIT NONE 

  INTEGER,PARAMETER :: IBLEN=300000
  INTEGER :: IRET, ILEN, IBUFF(IBLEN), ILOOP, NUMTOTAL
  INTEGER,PARAMETER :: IBFLEN=4*IBLEN, MAXT=29
  INTEGER :: NINPUT, IUNIT1,NMESSIN,NMESSOUT
  INTEGER :: II,NTOTARGS,JJ,NTOTF,NSOPT,NEOPT,IUNIT2(MAXT)
  CHARACTER(LEN=255) :: CNINPUT, YARG, YARG2
  CHARACTER(LEN=8) :: COUTFILE(MAXT)
  LOGICAL :: LFILE,LEXIST, SKIPTHISMES,LINP,LRECORD,LSHIP,LAMSU
  INTEGER :: IARGC
  INTEGER :: ISENSOR,ISATID,ICHANNR
!--- Bufr specifics
#include "oulan_yombufr.h"
  INTEGER ::  KSUP(JSUP),KSEC0(JSEC0),KSEC1(JSEC1),KSEC2(JSEC2),&
  &           KSEC3(JSEC3),KSEC4(JSEC4)
  INTEGER,PARAMETER :: KELEM=80000
  INTEGER :: KEL
  CHARACTER(len=24) :: CUNITS(KELEM)
  INTEGER,PARAMETER :: KVALS=360000
  INTEGER,PARAMETER :: JWORK=360000
  CHARACTER(len=80) :: CVALS(KVALS)
  REAL*8 :: VALUES(KVALS)
  CHARACTER(len=64) :: CNAMES(KELEM)
  INTEGER,PARAMETER :: JPELEM=80000
  INTEGER :: NTDLST(JPELEM),NTDLEN,NTDEXP(JPELEM),NTDEXL
!--- Counters
  INTEGER :: KSHIP,KAMDAR
  INTEGER :: KTYPE,NTYPE,NSUBTYPE,NDATTYPE,IERRAMSUB,INAQUA
  INTEGER :: NSYN,NSYNLAND,NSYNLANDB,NSYNLANDB2,NSYNLANDBR6,&
    & NSYNLANDB1H,NSYNAUTO,NSYNREC,NSYNAUREC,NMETAR,NAMETAR,&
    & NTEM,NTELAND,NTESHIP,NTEDROP,NTEMOBI,&
    & NTELANDB,NTESHIPB,NTEDROPB,NTEMOBIB,&
    & NPIL,NPILAND,NPISHIP,NPILANDB,NPISHIPB,NBUOY,&
    & NBUOYB,NBUOYBM,NBUOYBD,NDRIBU,&
    & NSHIP,NSA,NSS,NAS,NSSR,NSR,NSAR,NSB,&
    & NDOCEAN,NBOCEAN,NTOCEAN,NGCSR,NGASR,NSTORM,NTROPC,&
    & NOTHER,NUOTHER,NAIR,NAMD,NEAMD,NACAR,NMODES,NAIRCRAFT,&
    & NCODAR,NAIRC,NTAMD,NACARMR,NSOILTEMP,NOSTIA,&
    & NUSP,NEUROP,NSATOB,NSATO2,NSATO3,NSATO4,NSATO5,NSATO6,NSATO7,&
    & NSSMIS,NAIRS,NAMSR2,NMWRI,NVASS,NWSAT,NRO3L,NSAPHIR,NJASON2,&
    & NGPM,NRRR,NSSMI,NSARAL,NSMOS,N1184,NATOVE,NATOVP,&
    & NATOVS,NAMSUA,NAMSUB,NATOTHER,NMHS,NIASI,NGPSSOL,NASCAT,NQSCAT,&
    & NCRIS,NATMS,NGPSRO
!--- Verbose ATOVS
  INTEGER, PARAMETER :: MAX_NOAA=12, MAX_METOP=3
  INTEGER :: NOAA_COUNT(MAX_NOAA), METOP_COUNT(MAX_METOP)
  INTEGER :: INOAA, IMETOP
  CHARACTER(len=7) :: CNOAA(MAX_NOAA), CMETOP(MAX_METOP)

!========================================================================


!---- INIT 
   
  IERRAMSUB = 0
  INAQUA    = 0

  NGPSSOL=0  
  NGPSRO=0
  NSYN=0  
  NSYNLAND=0 
  NSYNAUTO=0 
  NSYNREC=0 
  NSYNAUREC=0 
  NSYNLANDB=0 
  NSYNLANDB2=0 
  NSYNLANDBR6=0 

  NTEM=0 
  NTELAND=0 
  NTESHIP=0 
  NTEDROP=0 
  NTEMOBI=0 
  NTELANDB=0 
  NTESHIPB=0 
  NTEDROPB=0 
  NTEMOBIB=0 
  NPIL=0 
  NPILAND=0 
  NPILANDB=0 
  NPISHIP=0 
  NPISHIPB=0 
  NBUOY=0 
  NBUOYB=0 
  NBUOYBM=0 
  NBUOYBD=0 
  NDRIBU=0
  NSHIP=0 
  NSA=0 
  NSS=0 
  NAS=0 
  NSSR=0 
  NSR=0 
  NSAR=0
  NSB=0 

  NOTHER=0
  NSYNLANDB1H=0 
  NMETAR=0 
  NAMETAR=0 
  NDOCEAN=0
  NBOCEAN=0
  NTOCEAN=0
  NOSTIA=0 
  NSOILTEMP=0
  NUSP=0
  NGCSR=0
  NGASR=0
  NSTORM=0
  NTROPC=0
  NUOTHER=0

  NAIRCRAFT=0
  NAIR=0
  NEUROP=0
  NAMD=0
  NEAMD=0
  NTAMD=0
  NACARMR=0
  NCODAR=0
  NAIRC=0
  NACAR=0
  NMODES=0
  
  NSATOB=0
  NSATO2=0
  NSATO3=0
  NSATO4=0
  NSATO5=0
  NSATO6=0
  NSATO7=0

  NATOVS=0
  NAMSUA=0
  NAMSUB=0
  NMHS=0
  NATMS=0
  NIASI=0
  NCRIS=0
  NATOTHER=0

  NASCAT=0
  NQSCAT=0

  NSSMIS=0
  NAIRS=0
  NATOVE=0
  NATOVP=0
  NAMSR2=0
  NMWRI=0
  NVASS=0
  N1184=0
  NWSAT=0
  NRO3L=0
  NSAPHIR=0
  NJASON2=0
  NGPM=0
  NRRR=0
  NSSMI=0
  NSMOS=0
  NSARAL=0

  NOAA_COUNT=0
  METOP_COUNT=0

  CNOAA(1) ='NOAA-8 '
  CNOAA(2) ='NOAA-9 '
  CNOAA(3) ='NOAA-10'
  CNOAA(4) ='NOAA-11'
  CNOAA(5) ='NOAA-12'
  CNOAA(6) ='NOAA-14'
  CNOAA(7) ='NOAA-15'
  CNOAA(8) ='NOAA-16'
  CNOAA(9) ='NOAA-17'
  CNOAA(10)='NOAA-18'
  CNOAA(11)='NOAA-19'
  CNOAA(12)='JPSS-0 ' ! or NPP

  CMETOP(1)='METOP-B' ! second METOP has SATID 3 
  CMETOP(2)='METOP-A' ! first  METOP has SATID 4
  CMETOP(3)='METOP-C'

!---- GET INPUT FILE

  LRECORD=.FALSE.
  LAMSU = .FALSE.
  NTOTF=0
  NSOPT=0
  NEOPT=0

  NTOTARGS=IARGC()
  IF ( NTOTARGS .LT. 2 ) CALL USAGE()
  DO II=1,NTOTARGS
    CALL GETARG (II,YARG)
    IF (YARG(1:1).EQ.'-') THEN
      IF (YARG(2:2).EQ.'i') THEN
        CALL GETARG (II+1,CNINPUT)
        LINP=.TRUE.
      ELSEIF (YARG(2:2).EQ.'s') THEN
        IF (YARG(3:3).EQ.'1') THEN
          NSOPT=1
        ELSEIF (YARG(3:3).EQ.'2') THEN
          NSOPT=2 
        ELSEIF (YARG(3:3).EQ.'3') THEN
          NSOPT=3
        ELSE
          WRITE(*,*) 'Not Valid option for writing ship reports'
          CALL USAGE()
        ENDIF
      ELSEIF (YARG(2:2).EQ.'e') THEN
        IF (YARG(3:3).EQ.'1') THEN
          NEOPT=1
        ELSEIF (YARG(3:3).EQ.'2') THEN
          NEOPT=2 
        ELSE
          WRITE(*,*) 'Not Valid option for writing amdar reports'
          CALL USAGE()
        ENDIF
      ELSEIF (YARG(2:2).EQ.'r') THEN
        LRECORD=.TRUE.
      ELSEIF (YARG(2:2).EQ.'a') THEN
        LAMSU=.TRUE.
      ELSE
        WRITE(*,*) 'INVALID OPTION', YARG(2:2)
        CALL USAGE()
      ENDIF
    ELSE
      IF(.NOT.LINP) THEN
        WRITE(*,*) 'MISSING INPUT FILE'
        CALL USAGE()
      END IF
    END IF 
  END DO
  IF(NSOPT.GT.0) THEN 
    LSHIP=.TRUE.
  ELSE
    LSHIP=.FALSE.
  ENDIF
   
!---- PRINT INPUT/OUTPUT FILES

  WRITE(*,*) ' '
  WRITE(*,*) ' PROGRAM SHUFFLEBUFR '
  WRITE(*,*) ' '
  WRITE(*,*) '----------------------------'
  WRITE(*,*) 'INPUT'
  WRITE(*,*) trim(CNINPUT)
  WRITE(*,*) ' '

!---- DEFINE AND OPEN OUTPUT FILES
!---- NTOTF is the actual number of output files

  NTOTF=28
  COUTFILE(1)='synop'
  COUTFILE(2)='pilo'
  COUTFILE(3)='temp'
  COUTFILE(4)='buoy'
  COUTFILE(5)='airep'
  COUTFILE(6)='amdar'
  COUTFILE(7)='acars'
  COUTFILE(8)='europ'
  COUTFILE(9)='temps'
  COUTFILE(10)='tempd'
  COUTFILE(11)='sato2'
  COUTFILE(12)='sato3'
  COUTFILE(13)='sato4'
  COUTFILE(14)='sato5'
  COUTFILE(15)='sato6'
  COUTFILE(16)='sato7'
  COUTFILE(17)='amsua'
  COUTFILE(18)='amsub'
  COUTFILE(19)='iasi'
  COUTFILE(20)='gpssol'
  COUTFILE(21)='qscat'
  COUTFILE(22)='ascat'
  COUTFILE(23)='tempm'
  COUTFILE(24)='gpsro'
  COUTFILE(25)='atms'
  COUTFILE(26)='cris'
  COUTFILE(27)='eamda'
  COUTFILE(28)='modes'

  IF(LSHIP) THEN
    IF (NSOPT.EQ.3) THEN
      NTOTF=NTOTF+1
      KSHIP=NTOTF
      COUTFILE(KSHIP)='ship'  
    ELSE IF (NSOPT.EQ.1) THEN
      KSHIP=1
    ELSE IF (NSOPT.EQ.2) THEN
      KSHIP=4
    END IF
  END IF
  KAMDAR=27
  IF (NEOPT.EQ.1) THEN
    KAMDAR=6
  ELSE IF (NEOPT.EQ.2) THEN
    KAMDAR=27
  END IF

  DO II=1,NTOTF
    CALL PBOPEN(IUNIT2(II),COUTFILE(II),'w',IRET)
    IF( IRET.NE.0 ) THEN
      WRITE(*,*) 'PROBLEM OPENING OUTPUT FILE NO ', II ,', IRET = ',&
  &   IRET
      STOP 'PBOPEN ERROR'
    ENDIF
  END DO

!---- OPEN FILE FOR READING

  INQUIRE(file=CNINPUT,EXIST=LEXIST)
  IF(LEXIST) THEN
    CALL PBOPEN(IUNIT1,CNINPUT,'r',IRET)
    IF( IRET.NE.0 ) THEN
      WRITE(*,*) 'Problem opening input file, IRET = ', IRET
      CALL USAGE()
    ENDIF
  ELSE
    WRITE(*,*) 'FILE ', trim(CNINPUT), 'NOT FOUND!'
    CALL USAGE()
  END IF

!---- READ AND WRITE, FOR EVERY INPUT BUFR

  NMESSIN=0
  NMESSOUT=0
  DO 
    CALL PBBUFR(IUNIT1, IBUFF, IBFLEN, ILEN, IRET)

    IF( IRET.EQ.-1 ) THEN
      WRITE (*,*) 'End-of-file on input', IUNIT1
      EXIT
    ELSEIF ( IRET.EQ.0) THEN
      SKIPTHISMES=.FALSE.
      NMESSIN=NMESSIN+1
    ELSE   
      WRITE (*,*) 'PBBUFR returned', IRET, ' while reading'
      IF( IRET.EQ.-2 ) WRITE (*,*) 'File reading problem'
      IF( IRET.EQ.-3 ) WRITE (*,*) 'Input array too small'
      SKIPTHISMES=.TRUE.
    ENDIF

    IF (.NOT. SKIPTHISMES ) THEN
      CALL BUS012(ILEN,IBUFF,KSUP,KSEC0,KSEC1,KSEC2,IRET)
      IF( IRET.NE.0) THEN 
        SKIPTHISMES=.TRUE.
      ELSE
        NTYPE=KSEC1(6)
        IF((KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255).AND.KSEC1(17).GT.0)THEN
          NSUBTYPE=KSEC1(17)
        ELSE
          NSUBTYPE=KSEC1(7)
        ENDIF
! WMO CATEGORY 0 (SURFACE DATA - LAND) BUFR CAN HAVE KSEC1(17) = 0/1/2 (KSEC1(7) IS SET TO 0 FOR GTS)
! RAW GTS BUFR REPORTS -- SET TO SUBTYPE 170
        IF((NTYPE.EQ.0.AND.KSEC1(7).EQ.0).AND.(KSEC1(17).EQ.0.OR.KSEC1(17).EQ.1.OR.KSEC1(17).EQ.2)) NSUBTYPE=170

! WMO CATEGORY 1 (SURFACE DATA - SEA) BUFR CAN HAVE KSEC1(17) = 0 (KSEC1(7) IS SET TO 0 FOR GTS) FOR SYNOP SHIP
! RAW GTS BUFR REPORTS -- SET TO SUBTYPE 180
        IF((NTYPE.EQ.1.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255)).AND.(KSEC1(17).EQ.0)) NSUBTYPE=180 

! WMO CATEGORY 1 (SURFACE DATA - SEA) BUFR CAN HAVE KSEC1(17) = 25 (KSEC1(7) IS SET TO 0 FOR GTS) FOR BUOY
! RAW GTS BUFR REPORTS -- SET TO SUBTYPE 180
        IF((NTYPE.EQ.1.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255)).AND.(KSEC1(17).EQ.25)) NSUBTYPE=25 

! WMO CATEGORY 4 (SINGLE LEVEL UPPER-AIR) BUFR CAN HAVE KSEC1(17) = 0 (KSEC1(7) IS SET TO 0 FOR GTS) FOR ASDAR/ACARS (AMDAR)
! RAW GTS BUFR REPORTS -- SET TO SUBTYPE 144 (AMDAR)
        IF((NTYPE.EQ.4.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255)).AND.(KSEC1(17).EQ.0)) NSUBTYPE=144
! BJA:
! at DMI WIGOS AMDAR has KSEC1(7).eq.255 and ksec1(17).eq.0 so not really useful
! so next 3 lines might be useful some places. At DMI WIGOS AMDAR is already
! in a separate file.
!         IF((NTYPE.EQ.4.AND.(KSEC1(7).EQ.0.OR.KSEC1(7).EQ.255)).AND.(KSEC1(17).EQ.0)) NSUBTYPE=146

!
! COMPUTE NDATTYPE
! USED TO ADDRESS THE MESSAGE TO THE RIGHT OUTPUT FILE
!
        NDATTYPE=(NTYPE*1000)+NSUBTYPE
        SELECT CASE (NDATTYPE)
!
! TYPE=0 Surface data - land
!
          CASE(0001)   !--- SYNOP LAND
            NSYNLAND=NSYNLAND+1
            NSYN=NSYN+1
            KTYPE=1
          CASE(0002)   !--- SYNOP RECORD
            IF(LRECORD) THEN
             NSYNREC=NSYNREC+1
             NSYN=NSYN+1
             KTYPE=1  
            ELSE 
             NSYNREC=NSYNREC+1
             NOTHER = NOTHER+1
             SKIPTHISMES=.TRUE.
            END IF
          CASE(0003)   !--- SYNOP AUTO
            NSYNAUTO=NSYNAUTO+1
            NSYN=NSYN+1
            KTYPE=1
          CASE(0004)   !--- SYNOP AUTO RECORD
            IF(LRECORD) THEN
             NSYNAUREC=NSYNAUREC+1
             NSYN=NSYN+1
             KTYPE=1
            ELSE
             NSYNAUREC=NSYNAUREC+1
             NOTHER = NOTHER+1
             SKIPTHISMES=.TRUE.
            END IF
          CASE(0007)   !--- SOIL TEMPERATURES (ECMWF)
            NOTHER = NOTHER+1
            NSOILTEMP=NSOILTEMP+1
            SKIPTHISMES=.TRUE.
          CASE(0140)   !--- ECMWF METAR
            NOTHER = NOTHER+1
            NMETAR=NMETAR+1
            SKIPTHISMES=.TRUE.
          CASE(0147)   !--- ECMWF AUTO METAR
            NOTHER = NOTHER+1
            NAMETAR=NAMETAR+1
            SKIPTHISMES=.TRUE.
          CASE(0170)   !--- BUFR LAND SYNOP (ECMWF)
            NSYNLANDB=NSYNLANDB+1
            NSYN=NSYN+1
            KTYPE=1
          CASE(0172)   !--- BUFR LAND SYNOP 2 (ECMWF)
            NSYNLANDB2=NSYNLANDB2+1
            NSYN=NSYN+1
            KTYPE=1
          CASE(0176)   !--- BUFR LAND SYNOP RA VI (ECMWF)
            NSYNLANDBR6=NSYNLANDBR6+1
            NSYN=NSYN+1
            KTYPE=1
          CASE(0178)   !--- BUFR LAND SYNOP 1 HOURLY (ECMWF)
            NSYNLANDB1H=NSYNLANDB1H+1
            NOTHER = NOTHER+1
            SKIPTHISMES=.TRUE.
          CASE(0014)    !--- ZTD from GPS (EGVAP)
            NGPSSOL=NGPSSOL+1
            KTYPE=20
          CASE(1110)    !--- ECMWF ZTD from GPS
            NGPSSOL=NGPSSOL+1
            KTYPE=20
          CASE(1009)     !--- SYNOP SHIP ABBREV.
            IF (LSHIP) THEN
             NSA=NSA+1
             NSHIP=NSHIP+1
             KTYPE=KSHIP
            ELSE
             NUOTHER = NUOTHER+1
             NOTHER = NOTHER+1
             SKIPTHISMES=.TRUE.
            END IF
!
! TYPE=1 Surface data - sea
!
          CASE(1011)    !--- SYNOP SHIP
            IF (LSHIP) THEN
              NSS=NSS+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(0180)    !--- BUFR SHIP SYNOP
            IF (LSHIP) THEN
              NSB=NSB+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1180)    !--- WMO BUFR SHIP SYNOP
            IF (LSHIP) THEN
              NSB=NSB+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1012)    !--- SYNOP SHIP RECORD
            IF (LSHIP.AND.LRECORD) THEN
              NSR=NSR+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NSR=NSR+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1013)    !--- SYNOP AUTO SHIP
            IF (LSHIP) THEN
              NAS=NAS+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1014)    !--- SYNOP SHIP AUTO RECORD
            IF (LSHIP.AND.LRECORD) THEN
              NSAR=NSAR+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NSAR=NSAR+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1019)    !--- SYNOP SHIP REDUCED
            IF (LSHIP) THEN
              NSSR=NSSR+1
              NSHIP=NSHIP+1
              KTYPE=KSHIP
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            END IF
          CASE(1021)    !--- DRIBU SURFACE
            NBUOY=NBUOY+1
            NDRIBU=NDRIBU+1
            KTYPE=4
          CASE(1025)    !--- WMO BUFR BUOY MOORED/DRIFTING
            NBUOY=NBUOY+1
            NBUOYB=NBUOYB+1
            KTYPE=4
          CASE(1181)    !--- ECMWF BUFR MOORED BUOY
            NBUOY=NBUOY+1
            NBUOYBM=NBUOYBM+1
            KTYPE=4
          CASE(1182)    !--- ECMWF BUFR DRIFTING BUOY
            NBUOY=NBUOY+1
            NBUOYBD=NBUOYBD+1
            KTYPE=4
          CASE(1184)    !--- ECMWF UNKNOWN
            NOTHER = NOTHER+1
            N1184=N1184+1
            SKIPTHISMES=.TRUE.
          CASE(1026)   !--- ECMWF OSTIA
            NOSTIA=NOSTIA+1
            NOTHER = NOTHER+1
            SKIPTHISMES=.TRUE.
!
! TYPE=2 Vertical soundings (other than satellite)
!
          CASE(2091)   !--- PILOT LAND
            NPILAND=NPILAND+1
            NPIL=NPIL+1
            KTYPE=2
          CASE(2092)   !--- PILOT SHIP - useless ;-) 
            NPISHIP=NPISHIP+1
            NPIL=NPIL+1
            KTYPE=2
          CASE(2095)    !--- US profiler data
            NOTHER = NOTHER+1
            NUSP = NUSP+1
            SKIPTHISMES=.TRUE.
          CASE(2096)   !--- EUROPROFILER
            NEUROP=NEUROP+1
            NPIL=NPIL+1
            KTYPE=8
          CASE(2101)   !--- TEMP LAND
            NTELAND=NTELAND+1
            NTEM=NTEM+1
            KTYPE=3
          CASE(2102)   !--- TEMP SHIP
            NTESHIP=NTESHIP+1
            NTEM=NTEM+1
            KTYPE=9
          CASE(2103)   !--- TEMP DROP
            NTEDROP=NTEDROP+1
            NTEM=NTEM+1
            KTYPE=10
          CASE(2004)   !--- TEMP LAND (BUFR)
            NTELANDB=NTELANDB+1
            NTEM=NTEM+1
            KTYPE=3
          CASE(2005)   !--- TEMP SHIP (BUFR)
            NTESHIPB=NTESHIPB+1
            NTEM=NTEM+1
            KTYPE=9
          CASE(2006)   !--- TEMP MOBILE (BUFR)
            NTEMOBIB=NTEMOBIB+1
            NTEM=NTEM+1
            KTYPE=23
          CASE(2007)   !--- TEMP DROP (BUFR)
            NTEDROPB=NTEDROPB+1
            NTEM=NTEM+1
            KTYPE=10
          CASE(2106)   !--- TEMP MOBILE
            NTEMOBI=NTEMOBI+1
            NTEM=NTEM+1
            KTYPE=23
          CASE(2109)   !--- LAND HI-RES TEMP (ECMWF)
            NTELANDB=NTELANDB+1
            NTEM=NTEM+1
            KTYPE=3
          CASE(2111)   !--- SHIP HI-RES TEMP (ECMWF)
            NTESHIPB=NTESHIPB+1
            NTEM=NTEM+1
            KTYPE=9
          CASE(2112)    !--- BUFR PILOT LAND
            NPILANDB = NPILANDB+1
            NPIL=NPIL+1
            KTYPE=2
          CASE(2113)    !--- BUFR PILOT SHIP
            NPISHIPB = NPISHIPB+1
            NPIL=NPIL+1
            KTYPE=2
!
! TYPE=3 Vertical sounding (satellite)
!
          CASE(3049)    !--- ECMWF SSMIS
            NOTHER = NOTHER+1
            NSSMIS=NSSMIS+1
            SKIPTHISMES=.TRUE.
          CASE(3055)   !--- ATOVS data
            NATOVS=NATOVS+1
            IF (.NOT.LAMSU) THEN
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            ELSE
              KEL=JWORK/KSUP(6)
              IF (KEL > KELEM) KEL=KELEM
              CALL BUFREX(ILEN,IBUFF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
  &                       KEL,CNAMES,CUNITS,JWORK,VALUES,CVALS,IRET)
              IF( IRET.NE.0 ) THEN
                WRITE(*,*)'WARNING: ERROR IN BUFREX IERR=',IRET
                SKIPTHISMES=.TRUE.
              END IF
              IF (.NOT. SKIPTHISMES) THEN
                CALL BUSEL(NTDLEN,NTDLST,NTDEXL,NTDEXP,IRET)
                IF( IRET.NE.0 ) THEN
                  WRITE(*,*)'WARNING: ERROR IN BUSEL IERR=',IRET
                  SKIPTHISMES = .TRUE.
                END IF
              END IF
              IF (.NOT. SKIPTHISMES) THEN
                ISENSOR = 15
                ISATID  = 1023
                DO JJ=1,21
                  IF( VALUES(JJ).LT.1.E+38 ) THEN
                    IF( NTDEXP(JJ).EQ.2048) ISENSOR=NINT(VALUES(JJ))
                    IF( NTDEXP(JJ).EQ.1007) ISATID =NINT(VALUES(JJ))
                    IF( NTDEXP(JJ).EQ.2150) ICHANNR =NINT(VALUES(JJ))
                  END IF
                END DO
              END IF
              IF (ISENSOR .eq. 3 ) THEN                       ! AMSU-A
                KTYPE=17
                NAMSUA=NAMSUA+1
              ELSEIF (ISENSOR .eq. 4 ) THEN                   ! AMSU-B
                KTYPE=18
                NAMSUB=NAMSUB+1
              ELSEIF (ISENSOR .eq. 15 .and. ISATID .ge. 3 &   ! METOP-MHS
                & .and. ISATID .le. 10 ) THEN
                KTYPE=18        
                NMHS=NMHS+1
              ELSEIF (ISENSOR .eq. 11 .and. ISATID .ge. 3 &   ! METOP-MHS
                & .and. ISATID .le. 10 ) THEN
                KTYPE=18
                NMHS=NMHS+1
              ELSEIF (ISENSOR .eq. 15 .and. ISATID .ge. 206 & ! ATOVS-MHS
                & .and. ISATID .le. 224 ) THEN
                KTYPE=18
                NMHS=NMHS+1
              ELSEIF (ISENSOR .eq. 11 .and. ISATID .ge. 206 & ! ATOVS-MHS
                & .and. ISATID .le. 224 ) THEN
                KTYPE=18
                NMHS=NMHS+1
              ELSE                                            ! SKIP
                NATOTHER=NATOTHER+1
                SKIPTHISMES=.TRUE.
              END IF
              IF (ISENSOR .eq. 0 .and. ICHANNR .eq. 15) THEN
                KTYPE=18
                NMHS=NMHS+1
              ENDIF
              IF((ISATID .ne. 4 ) .and. &        ! METOP-A has number 4 !
                &  (ISATID .ne. 3 ) .and. &        ! METOP-B has number 3 !
                &  (ISATID .ne. 5 ) .and. &        ! METOP-C
                &  (ISATID .ne.200) .and. &        ! NOAA-8
                &  (ISATID .ne.201) .and. &        ! NOAA-9
                &  (ISATID .ne.202) .and. &        ! NOAA-10
                &  (ISATID .ne.203) .and. &        ! NOAA-11
                &  (ISATID .ne.204) .and. &        ! NOAA-12
                &  (ISATID .ne.205) .and. &        ! NOAA-14
                &  (ISATID .ne.206) .and. &        ! NOAA-15
                &  (ISATID .ne.207) .and. &        ! NOAA-16
                &  (ISATID .ne.208) .and. &        ! NOAA-17
                &  (ISATID .ne.209) .and. &        ! NOAA-18
                &  (ISATID .ne.223) .and. &        ! NOAA-19
                &  (ISATID .ne.224) ) then         ! JPSS-0 (NPP)
                INAQUA = INAQUA+1
                SKIPTHISMES=.TRUE.
              ELSE
                IF (ISATID .ge. 200) THEN
                  IF (ISATID .le. 209) THEN
                    INOAA=( ISATID - 200)+1
                  END IF
                  IF (ISATID .eq. 223) THEN
                    INOAA=( ISATID - 213 )+1
                  END IF
                  NOAA_COUNT(INOAA) = NOAA_COUNT(INOAA)+1
                ELSE
                  IMETOP=( ISATID - 3 )+1
                  METOP_COUNT(IMETOP) = METOP_COUNT(IMETOP)+1
                END IF
              END IF
            END IF
          CASE(3056)    !--- ECMWF ATOVS PRODUCTS
            NOTHER = NOTHER+1
            NATOVP=NATOVP+1
            SKIPTHISMES=.TRUE.
          CASE(3240)    !--- IASI
            NIASI=NIASI+1
            KTYPE=19
          CASE(3222)    !--- IASI from EUMETCast
            NIASI=NIASI+1
            KTYPE=19
          CASE(3057)    !--- ECMWF AIRS
            NOTHER = NOTHER+1
            NAIRS=NAIRS+1
            SKIPTHISMES=.TRUE.
          CASE(3060)    !--- ECMWF AMSR-2
            NOTHER = NOTHER+1
            NAMSR2=NAMSR2+1
            SKIPTHISMES=.TRUE.
          CASE(3061)  !--- ATMS or CrIS from AAPP bufr
            IF (KSEC1(17).eq.40) THEN
              NATMS=NATMS+1
              KTYPE=25
            ELSEIF (KSEC1(17).eq.30) THEN
              NCRIS=NCRIS+1
              KTYPE=26
            ELSE
              NUOTHER = NUOTHER+1
              NOTHER = NOTHER+1
              SKIPTHISMES=.TRUE.
            ENDIF
          CASE(3153)    !--- ECMWF MWRI
            NOTHER = NOTHER+1
            NMWRI=NMWRI+1
            SKIPTHISMES=.TRUE.
          CASE(3154)    !--- ECMWF VASS
            NOTHER = NOTHER+1
            NVASS=NVASS+1
            SKIPTHISMES=.TRUE.
          CASE(3155)    !--- ECMWF ATOVS EUMETSAT
            NOTHER = NOTHER+1
            NATOVE=NATOVE+1
            SKIPTHISMES=.TRUE.
          CASE(3156)    !--- ECMWF WINDSAT
            NOTHER = NOTHER+1
            NWSAT=NWSAT+1
            SKIPTHISMES=.TRUE.
          CASE(3206)    !--- ECMWF Retrieved O3 Layers
            NOTHER = NOTHER+1
            NRO3L=NRO3L+1
            SKIPTHISMES=.TRUE.
          CASE(3211)    !--- ECMWF SAPHIR
            NOTHER = NOTHER+1
            NSAPHIR=NSAPHIR+1
            SKIPTHISMES=.TRUE.
          CASE(3216)    !--- ECMWF JASON-2 RADAR ALTIMETER
            NOTHER = NOTHER+1
            NJASON2=NJASON2+1
            SKIPTHISMES=.TRUE.
          CASE(3224)    !--- ECMWF GPM
            NOTHER = NOTHER+1
            NGPM=NGPM+1
            SKIPTHISMES=.TRUE.
          CASE(3250)    !--- ECMWF RO  from GPS
            NGPSRO=NGPSRO+1
            KTYPE=24
          CASE(3082)    !--- SATOB2
            NSATOB=NSATOB+1
            NSATO2=NSATO2+1
            KTYPE=11
          CASE(3083)    !--- SATOB3
            NSATOB=NSATOB+1
            NSATO3=NSATO3+1
            KTYPE=12
          CASE(3084)    !--- SATOB4
            NSATOB=NSATOB+1
            NSATO4=NSATO4+1
            KTYPE=13
          CASE(3085)    !--- SATOB5
            NSATOB=NSATOB+1
            NSATO5=NSATO5+1
            KTYPE=14
          CASE(3086)    !--- High resolution winds
            NSATOB=NSATOB+1
            NSATO6=NSATO6+1
            KTYPE=15
!
! TYPE=4 Single level uppper-air data (other than satellite)
!
          CASE(4141)    !--- CODAR
            NOTHER = NOTHER+1
            NCODAR = NCODAR+1
            SKIPTHISMES=.TRUE.
          CASE(4142)   !--- AIREP
            NAIRCRAFT=NAIRCRAFT+1
            NAIR=NAIR+1
            KTYPE=5
          CASE(4143)   !--- AIREP COLBA
            NOTHER = NOTHER+1
            NAIRC=NAIRC+1
            SKIPTHISMES=.TRUE.
          CASE(4144)   !--- AMDAR
            NAIRCRAFT=NAIRCRAFT+1
            NAMD=NAMD+1
            KTYPE=6
          CASE(4145)   !--- ACAR
            NAIRCRAFT=NAIRCRAFT+1
            NACAR=NACAR+1
            KTYPE=7
          CASE(4004)   !--- GTS ACARS
            NAIRCRAFT=NAIRCRAFT+1
            NACAR=NACAR+1
            KTYPE=7
          CASE(4146)   !--- WIGOS AMDAR (or E-AMDAR)
            NAIRCRAFT=NAIRCRAFT+1
            NEAMD=NEAMD+1
            KTYPE=KAMDAR
          CASE(4147)   !--- MODE-S EHS
            NAIRCRAFT=NAIRCRAFT+1
            NMODES=NMODES+1
            KTYPE=28
          CASE(4148)   !--- TAMDAR
            NAIRCRAFT=NAIRCRAFT+1
            NTAMD=NTAMD+1
            KTYPE=6
          CASE(4149)   !--- ACARS WITH MR
            NAIRCRAFT=NAIRCRAFT+1
            NACARMR=NACARMR+1
! BJA: KTYPE=6 should also work I think (bja)
            KTYPE=7
!
! TYPE=5 Single level uppper-air data (satellite)
!
          CASE(5087)    !--- High density unified format satellite winds (category / ECMWF local sub-category)
            NSATOB=NSATOB+1
            NSATO7=NSATO7+1
            KTYPE=16
          CASE(5010)    !--- High density unified format satwind (category / EUMETSAT local sub-category)
            NSATOB=NSATOB+1
            NSATO7=NSATO7+1
            KTYPE=16
          CASE(5089)    !--- GEOSTATIONARY CLEAR SKY RADIANCES
            NOTHER = NOTHER+1
            NGCSR= NGCSR+1
            SKIPTHISMES=.TRUE.
          CASE(5189)    !--- GEOSTATIONARY CLEAR SKY RADIANCES
            NOTHER = NOTHER+1
            NGCSR= NGCSR+1
            SKIPTHISMES=.TRUE.
          CASE(5190)    !--- GEOSTATIONARY ALLSKY RADIANCES
            NOTHER = NOTHER+1
            NGASR= NGASR+1
            SKIPTHISMES=.TRUE.
!
! TYPE=6 Radar data
!
          CASE(6125)    !--- ECMWF RADAR RAIN RATE
            NOTHER = NOTHER+1
            NRRR= NRRR+1
            SKIPTHISMES=.TRUE.
!
! TYPE=7 Synoptic features
!
          CASE(7031)    !--- ECMWF STORM
            NOTHER = NOTHER+1
            NSTORM= NSTORM+1
            SKIPTHISMES=.TRUE.
          CASE(7032)    !--- ECMWF TROPICAL CYCLONE
            NOTHER = NOTHER+1
            NTROPC= NTROPC+1
            SKIPTHISMES=.TRUE.
!
! TYPE=12 Surface data (satellite)
!
          CASE(12138) !--- QUICKSCAT
            NQSCAT=NQSCAT+1
            KTYPE=21
          CASE(12139) !--- ASCAT
            NASCAT=NASCAT+1
            KTYPE=22
          CASE(12127)   !--- ECMWF SSMI
            NOTHER = NOTHER+1
            NSSMI=NSSMI+1
            SKIPTHISMES=.TRUE.
          CASE(12218)   !--- ECMWF SARAL RADAR ALTIMETER
            NOTHER = NOTHER+1
            NSARAL=NSARAL+1
            SKIPTHISMES=.TRUE.
!
! TYPE=21 Radiances (Satellite Measured)
!
          CASE(21201)    !--- ECMWF ATMS
            NATMS=NATMS+1
            KTYPE=25
          CASE(21202)    !--- ECMWF ATMS
            NCRIS=NCRIS+1
            KTYPE=25
!
! TYPE=30 Calibration dataset (SMOS)
!
          CASE(30203)   !--- ECMWF SMOS
            NOTHER = NOTHER+1
            NSMOS=NSMOS+1
            SKIPTHISMES=.TRUE.
!
! TYPE=31 Oceanographic data
!
          CASE(31131)    !--- DRIBU Oceanographic data
            NOTHER = NOTHER+1
            NDOCEAN = NDOCEAN+1
            SKIPTHISMES=.TRUE.
          CASE(31132)    !--- BATHY Oceanographic data
            NOTHER = NOTHER+1
            NBOCEAN = NBOCEAN+1
            SKIPTHISMES=.TRUE.
          CASE(31133)    !--- TESAC Oceanographic data
            NOTHER = NOTHER+1
            NTOCEAN = NTOCEAN+1
            SKIPTHISMES=.TRUE.
!
! Unknown BUFR 
!
          CASE DEFAULT !--- OTHER TYPES
            NUOTHER = NUOTHER+1
            NOTHER = NOTHER+1
            SKIPTHISMES=.TRUE.
        END SELECT
      END IF
    END IF

    IF (.NOT. SKIPTHISMES) THEN
      CALL PBWRITE(IUNIT2(KTYPE),IBUFF,ILEN,IRET)
      IF( IRET.LT.0 ) THEN
        WRITE (*,*) 'Error writing to file'
        STOP 'PBWRITE ERROR'
      ELSE
        NMESSOUT=NMESSOUT+1
      ENDIF
      IF( IRET.LT.ILEN ) THEN
        WRITE (*,*) 'Error writing to file'
        WRITE (*,*) 'Only ',IRET,' bytes written out of ',ILEN
      ENDIF
    ENDIF
  END DO

  CALL PBCLOSE(IUNIT1,IRET)
  IF( IRET.NE.0 ) WRITE (*,*) 'Close of input file failed'

  DO II=1,NTOTF
    CALL PBCLOSE(IUNIT2(II),IRET)
    IF( IRET.NE.0 ) WRITE (*,*) 'Close of output file failed'
  END DO

  IF(LSHIP) THEN
    IF (NSOPT.EQ.1) THEN
      NSYN=NSYN+NSHIP
    ELSE IF (NSOPT.EQ.2) THEN
      NBUOY=NBUOY+NSHIP
    END IF
  END IF



!----- PRINT REPORTS

   WRITE(*,*) ' '
   WRITE(*,*) ' '
   WRITE(*,*) '=================================================='
   WRITE(*,*) ' '
   WRITE(*,*) 'SYNOP: ', NSYN, ' reports:'
   WRITE(*,*) '      SYNOP LAND              :',  NSYNLAND
   WRITE(*,*) '      SYNOP AUTO LAND         :',  NSYNAUTO
  IF(LRECORD) THEN
   WRITE(*,*) '      SYNOP LAND RECORD       :',  NSYNREC
   WRITE(*,*) '      SYNOP AUTO LAND RECORD  :',  NSYNAUREC
  END IF
   WRITE(*,*) '      SYNOP LAND BUFR         :',  NSYNLANDB
   WRITE(*,*) '      SYNOP LAND BUFR 2       :',  NSYNLANDB2
   WRITE(*,*) '      SYNOP LAND BUFR RA VI   :',  NSYNLANDBR6
  IF (LSHIP.AND.NSOPT.EQ.1) THEN
   WRITE(*,*) '      SYNOP SHIP ABBREVIATED  :',  NSA
   WRITE(*,*) '      SYNOP SHIP              :',  NSS
   WRITE(*,*) '      SYNOP AUTO SHIP         :',  NAS
   WRITE(*,*) '      SYNOP SHIP REDUCED      :',  NSSR
     IF(LRECORD) THEN
   WRITE(*,*) '      SYNOP RECORD SHIP       :',  NSR
   WRITE(*,*) '      SYNOP AUTO RECORD SHIP  :',  NSAR
     END IF
   WRITE(*,*) '      SYNOP SHIP BUFR         :',  NSB
  END IF

   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'GPS  : ', NGPSSOL, ' reports:'
   WRITE(*,*) '      GPS Zenith Total Delay  :', NGPSSOL
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) 'GPS  : ', NGPSRO, ' reports:'
   WRITE(*,*) '      GPS Radio Occultations  :', NGPSRO
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'TEMP : ', NTEM, ' reports:'
   WRITE(*,*) '      TEMP LAND               :',  NTELAND
   WRITE(*,*) '      TEMP SHIP               :',  NTESHIP
   WRITE(*,*) '      TEMP DROP               :',  NTEDROP
   WRITE(*,*) '      TEMP MOBILE             :',  NTEMOBI
   WRITE(*,*) '      TEMP LAND BUFR          :',  NTELANDB
   WRITE(*,*) '      TEMP SHIP BUFR          :',  NTESHIPB
   WRITE(*,*) '      TEMP DROP BUFR          :',  NTEDROPB
   WRITE(*,*) '      TEMP MOBILE BUFR        :',  NTEMOBIB
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'PILOT: ', NPIL, ' reports:'
   WRITE(*,*) '      PILOT LAND              :',  NPILAND
   WRITE(*,*) '      PILOT SHIP              :',  NPISHIP
   WRITE(*,*) '      BUFR PILOT LAND         :',  NPILANDB
   WRITE(*,*) '      BUFR PILOT SHIP         :',  NPISHIPB
   WRITE(*,*) '      EUROPROFILER            :',  NEUROP
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'AIRCR: ', NAIRCRAFT, ' reports:'
   WRITE(*,*) '      AIREP                   :',  NAIR
   WRITE(*,*) '      AMDAR                   :',  NAMD
   WRITE(*,*) '      E-AMDAR (WIGOS AMDAR)   :',  NEAMD
   WRITE(*,*) '      TAMDAR                  :',  NTAMD
   WRITE(*,*) '      ACAR                    :',  NACAR
   WRITE(*,*) '      ACAR WITH MR            :',  NACARMR
   WRITE(*,*) '      MODE-S EHS              :',  NMODES
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'SATOB: ', NSATOB   , ' reports:'
   WRITE(*,*) '      SATOB sec.2             :',  NSATO2
   WRITE(*,*) '      SATOB sec.3             :',  NSATO3
   WRITE(*,*) '      SATOB sec.4             :',  NSATO4
   WRITE(*,*) '      SATOB sec.5             :',  NSATO5
   WRITE(*,*) '      HIGH RES. WIND          :',  NSATO6
   WRITE(*,*) '      HIGH DENS. UNIF. SATWIND:',  NSATO7
   WRITE(*,*) ' '
  IF (LAMSU) THEN
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'ATOVS: ', NATOVS   , ' reports:'
   WRITE(*,*) '      AMSU-A                  :',  NAMSUA
   WRITE(*,*) '      AMSU-B                  :',  NAMSUB
   WRITE(*,*) '      MHS                     :',  NMHS
   WRITE(*,*) '      UNSUPPORTED SENSORS     :',  NATOTHER
   WRITE(*,*) ' '
   WRITE(*,*) '      ** Satellites inventory ** '    

     DO II=1,MAX_NOAA
             IF (NOAA_COUNT(II) .gt. 0) &
     & WRITE(*,*) '      ',CNOAA(II),'                 :', NOAA_COUNT(II)
     END DO

     DO II=1,MAX_METOP
             IF (METOP_COUNT(II) .gt. 0) &
     & WRITE(*,*) '      ',CMETOP(II),'                 :', METOP_COUNT(II)
     END DO

   WRITE(*,*) '      UNSUPPORTED SATELLITES  :',  INAQUA
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'IASI : ', NIASI, ' reports:'

   WRITE(*,*) ' '
  END IF
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'BUOY : ', NBUOY, ' reports:'
   WRITE(*,*) '      DRIBU SURFACE           :',  NDRIBU
   WRITE(*,*) '      BUFR BUOY               :',  NBUOYB
   WRITE(*,*) '      BUFR MOORED BUOY        :',  NBUOYBM
   WRITE(*,*) '      BUFR DRIFTER BUOY       :',  NBUOYBD
  IF (LSHIP.AND.NSOPT.EQ.2) THEN
   WRITE(*,*) '      SYNOP SHIP ABBREVIATED  :',  NSA
   WRITE(*,*) '      SYNOP SHIP              :',  NSS
   WRITE(*,*) '      SYNOP AUTO SHIP         :',  NAS
   WRITE(*,*) '      SYNOP SHIP REDUCED      :',  NSSR
     IF(LRECORD) THEN
   WRITE(*,*) '      SYNOP RECORD SHIP       :',  NSR
   WRITE(*,*) '      SYNOP AUTO RECORD SHIP  :',  NSAR
     END IF
   WRITE(*,*) '      SYNOP SHIP BUFR         :',  NSB
  END IF

  IF (LSHIP.AND.NSOPT.EQ.3) THEN
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'SHIP : ', NSHIP, ' reports:'
   WRITE(*,*) '      SYNOP SHIP ABBREVIATED  :',  NSA
   WRITE(*,*) '      SYNOP SHIP              :',  NSS
   WRITE(*,*) '      SYNOP AUTO SHIP         :',  NAS
   WRITE(*,*) '      SYNOP SHIP REDUCED      :',  NSSR
     IF(LRECORD) THEN
   WRITE(*,*) '      SYNOP RECORD SHIP       :',  NSR
   WRITE(*,*) '      SYNOP AUTO RECORD SHIP  :',  NSAR
     END IF
   WRITE(*,*) '      SYNOP SHIP BUFR         :',  NSB
  END IF

   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'SCATT: ', NASCAT+NQSCAT, ' reports:'
   WRITE(*,*) '      QUICKSCAT               :',  NQSCAT
   WRITE(*,*) '      ASCAT                   :',  NASCAT

   WRITE(*,*) ' '
   WRITE(*,*) ' '
   WRITE(*,*) '----- '
   WRITE(*,*) ' '
   WRITE(*,*) 'OTHER TYPES:', NOTHER, 'reports not extracted:'
  IF(.NOT.LRECORD) THEN
   IF(NSYNREC.GT.0)     WRITE(*,*) '      SYNOP LAND RECORD       :',  NSYNREC
   IF(NSYNAUREC.GT.0)   WRITE(*,*) '      SYNOP AUTO LAND RECORD  :',  NSYNAUREC
   IF(NSR.GT.0)         WRITE(*,*) '      SYNOP RECORD SHIP       :',  NSR
   IF(NSAR.GT.0)        WRITE(*,*) '      SYNOP AUTO RECORD SHIP  :',  NSAR
  END IF
   IF(NSYNLANDB1H.GT.0) WRITE(*,*) '      SYNOP LAND BUFR HOURLY  :',  NSYNLANDB1H
   IF(NSOILTEMP.GT.0)   WRITE(*,*) '      SOIL TEMPERATURE        :',  NSOILTEMP
   IF(NMETAR.GT.0)      WRITE(*,*) '      ECMWF METAR             :',  NMETAR
   IF(NAMETAR.GT.0)     WRITE(*,*) '      ECMWF AUTO METAR        :',  NAMETAR
   IF(NUSP.GT.0)        WRITE(*,*) '      US PROFILER             :',  NUSP
   IF(NOSTIA.GT.0)      WRITE(*,*) '      ECMWF OSTIA             :',  NOSTIA 
   IF(NDOCEAN.GT.0)     WRITE(*,*) '      ECMWF DRIBU OCEAN       :',  NDOCEAN 
   IF(NBOCEAN.GT.0)     WRITE(*,*) '      ECMWF BATHY OCEAN       :',  NBOCEAN 
   IF(NGCSR.GT.0)       WRITE(*,*) '      GEOS CLEAR SKY RADIANCES:',  NGCSR
   IF(NGASR.GT.0)       WRITE(*,*) '      GEOS ALLSKY RADIANCES   :',  NGASR
   IF(NTOCEAN.GT.0)     WRITE(*,*) '      TESAC OCEAN             :',  NTOCEAN 
   IF(NSTORM.GT.0)      WRITE(*,*) '      STORM                   :',  NSTORM
   IF(NTROPC.GT.0)      WRITE(*,*) '      TOPICAL CYCLONE         :',  NTROPC
   IF(NCODAR.GT.0)      WRITE(*,*) '      CODAR                   :',  NCODAR 
   IF(NAIRC.GT.0)       WRITE(*,*) '      AIREP COLBA             :',  NAIRC
   IF(NSSMIS.GT.0)      WRITE(*,*) '      SSMIS                   :',  NSSMIS
   IF(NATOVP.GT.0)      WRITE(*,*) '      ECMWF ATOVS PRODUCTS    :',  NATOVP
   IF(NATOVE.GT.0)      WRITE(*,*) '      ECMWF ATOVS EUMETSAT    :',  NATOVE
   IF(NAIRS.GT.0)       WRITE(*,*) '      AIRS                    :',  NAIRS
   IF(NAMSR2.GT.0)      WRITE(*,*) '      AMSR-2                  :',  NAMSR2
   IF(NMWRI.GT.0)       WRITE(*,*) '      MWRI                    :',  NMWRI
   IF(NVASS.GT.0)       WRITE(*,*) '      ECMWF VASS              :',  NVASS
   IF(NWSAT.GT.0)       WRITE(*,*) '      ECMWF WINDSAT           :',  NWSAT
   IF(NRO3L.GT.0)       WRITE(*,*) '      RETRIEVED O3 LAYERS     :',  NRO3L
   IF(NSAPHIR.GT.0)     WRITE(*,*) '      SAPHIR                  :',  NSAPHIR
   IF(NJASON2.GT.0)     WRITE(*,*) '      JASON-2 RADAR ALTIMETER :',  NJASON2
   IF(NGPM.GT.0)        WRITE(*,*) '      GPM                     :',  NGPM
   IF(NRRR.GT.0)        WRITE(*,*) '      RADAR RAIN RATE         :',  NRRR
   IF(NSSMI.GT.0)       WRITE(*,*) '      SSMI                    :',  NSSMI
   IF(NSMOS.GT.0)       WRITE(*,*) '      SMOS                    :',  NSMOS
   IF(NSARAL.GT.0)      WRITE(*,*) '      SARAL RADAR ALTIMETER   :',  NSARAL
   IF(N1184.GT.0)       WRITE(*,*) '      ECMWF 1 184             :',  N1184
   IF(NUOTHER.GT.0)     WRITE(*,*) '      UNKNOWN                 :',  NUOTHER
   WRITE(*,*) ' '
   WRITE(*,*) '=================================================='
   WRITE(*,*) ' '
   WRITE(*,*) 'TOT REPORTS READ   ' , NMESSIN
   WRITE(*,*) 'TOT REPORTS WRITTEN' , NMESSOUT
   WRITE(*,*) ' '

   STOP
    
END PROGRAM SHUFFLEBUFR

!===================================================================

SUBROUTINE USAGE()

  WRITE(*,*) ' '
  WRITE(*,*) '   PROGRAM SHUFFLEBUFR'
  WRITE(*,*) '   Split and shuffle BUFR file into &
    & specific BUFR files for OULAN'
  WRITE(*,*) ' '
  WRITE(*,*) '   Usage: SHUFFLEBUFR -i <bufr_file> [-s1|-s2|-s3]  [-e1|-e2] [-a] [-r]'
  WRITE(*,*) ' '
  WRITE(*,*) '          -s1 : Synop ship will be extracted in <synop>'
  WRITE(*,*) '          -s2 : Synop ship will be extracted in <buoy>'
  WRITE(*,*) '          -s3 : Synop ship will be extracted in <ship>'
  WRITE(*,*) ' '
  WRITE(*,*) '          -e1 : WIGOS AMDAR will be extracted in <amdar>'
  WRITE(*,*) '          -e2 : WIGOS AMDAR will be extracted in <eamda>'
  WRITE(*,*) ' '
  WRITE(*,*) '          Nota Bene: If -s1,-s2 or -s3 are not specified'
  WRITE(*,*) '                     synop_ship will not be extracted'
  WRITE(*,*) ' '
  WRITE(*,*) '          -a  : Extracts ATOVS in files amsua and amsub'
  WRITE(*,*) ' '
  WRITE(*,*) '          -r  : Extracts also record messages (synop)'
  WRITE(*,*) ' '

  STOP
END SUBROUTINE USAGE
