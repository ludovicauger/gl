      SUBROUTINE BUEVAR(KERR)
C
C**** *BUEVAR*
C
C
C     PURPOSE.
C     --------
C         INITIALIZE CONSTANTS AND VARIABLES.
C
C**   INTERFACE.
C     ----------
C
C         *CALL* *BUEVAR(KERR)*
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
C     GETENV  - GETS VALUE OF AN ENVIRONMENT VARIABLE.
C     EMOSNUM - GIVES CURRENT EMOSLIB VERSION NUMBER.
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       15/03/92.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C

#ifdef NAG
      use f90_unix_env, only: getenv
#endif

      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
C
C
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
     1          JSEC4=   2,JELEM=80000,JSUBS=400,JCVAL=150 ,JBUFL=64000,
#ifdef JBPW_64
     2          JBPW =  64,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#else
     2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#endif
     3          JWORK=360000,JKEY=46)
C
      COMMON /BCOMUNIT/ KNTN
C
      COMMON /BCOMATB/ NJA,NATBTR(JTAB),NATBS (JTAB),
     1                NATBRV(JTAB),NATBDW(JTAB)
C
C
C             NATBTR      - AUGMENTED TABLE B TABLE REFERENCE
C             NATBS       - AUGMENTED TABLE B SCALE
C             NATBRV      - AUGMENTED TABLE B REFERENCE VALUE
C             NATBDW      - AUGMENTED TABLE B DATA WIDTH
C
C
      COMMON /BCOMBEF / M,MM,N,JCV
C
C             M       -  NUMBER OF ELEMENTS
C             MM      -  NUMBER OF ELEMENTS
C             N       -  NUMBER OF DATA SUB_SETS
C             JCV     -  NUMBER OF CHARACTER VALUES
C
C
      COMMON /BCOMWORK/ NBPW,NWPT,NBPT,NWPTB,NBPTB,NMASK(JBPW)
     1,                 NVIND,RVIND,NBENP,NLTVNP,NWWP,NXXP,NYYP,NZZP,EPS
C
C             NBPW          -  NUMBER OF BITS PER COMPUTER WORD
C             NWPT          -  WORD POINTER
C             NBPT          -  BIT POINTER
C             NWPTB         -  POINTER TO WORD AT THE BEGINING OF NEXT SECTION
C             NBPTB         -  POINTER TO BIT AT THE BEGINING OF NEXT SECTION
C             NMASK         -  BIT MASK ARRAY
C             NVIND         -  MISSING VALUE INDICATOR (INTEGER)
C             RVIND         -  MISSING VALUE INDICATOR (REAL)
C             NBENP         -  PREVIOUS BUFR EDITION NUMBER
C             NLTVNP        -  PREVIOUS LOCAL TABLE VERSION NUMBER
C             NXXP          -  BUFR MASTER TABLE USED
C             NYYP          -  VERSION NUMBER OF MASTER TABLE USED
C             NZZP          -  VERSION NUMBER OF LOCAL TABLE USED
C
C
      COMMON /BCOMWT/ NDWINC,NSCAM,NAFDW,NWT ,ODREPF,N40,
     1               N221,MREL,NFCM,NFUCM,MBMP,OMARKER,M0,
     2               MBMPL,NSTACK(JELEM),NWTEN(JELEM),
     3               NWTR (JELEM),NWTS (JELEM),NWTRV (JELEM),
     4               NWTDW(JELEM),NWTIW(JELEM),NWTIWS(JELEM)
C
C             NDWINC   -  DATA WIDTH INCREMENT
C             NSCAM    -  SCALE MULTIPLIER
C             NAFDW    -  AUGMENTED FIELD DATA WIDTH
C             NWT      -  POINTER TO WORKING TABLE
C             NSTACK   -  LIST OF DATA DESCRIPTORS
C             ODREPF   -  REPLICATION (LOGICAL)
C             N221     -  DATA NOT PRESENT FOR N221 ELEMENTS
C             MREL     -  POINTER TO THE LAST DATA ELEMENT
C             NFCM     -  FIRST COMPRESSED MESSAGE
C             MBMP     -  POINTER TO THE BEGINING OF BIT MAP
C             NWTR     -  WORKING TABLE REFERENCE
C             NWTS     -  WORKING SCALE
C             NWTRV    -  WORKING REFERENCE VALUE
C             NWTDW    -  WORKING DATA WIDTH
C             NWTIW    -  WORKING DATA WIDTH OF INCREMENTS
C             NWTIWS   -  WORKING TOTAL DATA WIDTH OF ELEMENT SET
C
C
      COMMON /BCOMROOT/ CROOT
C
C            CROOT    -  PATH FOR BUFR TABLES
C
      COMMON /BCPRQ/ NPMISS,NPRUS,NOKEY,NOFL 
C
      CHARACTER*256 CROOT
      CHARACTER*9   STD_OUT,YKNTN
C
      INTEGER IEMOSNM
C
C     EXTERNAL FUNCTIONS
C
      INTEGER EMOSNUM
      EXTERNAL EMOSNUM
#ifndef rs6000
#ifndef NAG
      EXTERNAL GETENV
#endif
#endif
C
C     ------------------------------------------------------------------
C*          1.   INITIALIZE VARIABLES AND CONSTANTS.
C                -----------------------------------
 100  CONTINUE
C
      IF(KERR.GT.0) RETURN
C
      NJA= 0
      M  =0
      MM =0
      N  =0
      JCV=0
      NBPW=JBPW
      NWPT=0
      NBPT=0
      NWPTB=0
      NBPTB=0
      NVIND=2147483647
      RVIND=1.7E38
      EPS=10.E-10
      NBENP=0
      NLTVNP=0
      NWWP=0
      NXXP=0
      NYYP=0
      NZZP=0
      NDWINC=0
      NSCAM=0
      NAFDW=0
      NWT=0
      ODREPF=.FALSE.
      N221=0
      N40=0
      MREL=0
      NFCM=0
      EPS=10.E-11
      MBMP=0
      MBMPL=0
      OMARKER=.FALSE.
      CROOT=' '
C
C     STANDARD OUTPUT UNIT NUMBER
C
      STD_OUT=' '
      YKNTN=' '
      CALL GETENV('STD_OUT',YKNTN)
      INKNTN=INDEX(YKNTN,' ')
      IF(INKNTN.EQ.1) THEN
        KNTN=6
      ELSE
        READ(YKNTN,'(I3.3)') KNTN
      END IF
C
      CROOT=' '
      CALL GETENV('BUFR_TABLES',CROOT)
	  print *,'---->',CROOT
      ILNG=INDEX(CROOT,' ')
      IF(ILNG.EQ.1) THEN
#ifndef __uxp__
#ifdef linux
C
C       LINUX
C
        CROOT='/home/ma/emos/tables/bufr/linux/'
#else
C
C       SGI/HP/SUN BUFR TABLES PATH 
C
        CROOT='/home/ma/emos/tables/bufr/'
#endif
C
C       ADD VERSION NUMBER
C
        ILNG=INDEX(CROOT,' ')
        IEMOSNM = EMOSNUM(1)
        WRITE(CROOT(ILNG:ILNG+5),'(I6.6)') IEMOSNM
        CROOT(ILNG+6:) = '/'
#else
C
C       VPP BUFR TABLES PATH (MEMORY RESIDENT)
C
        CALL GETENV('HOST',HOST)
C
        IF( HOST(1:7).EQ.'vpp5000') THEN
C
C         VPP5000 BUFR TABLES PATH
C
          CROOT='/vpp5000/mrfs/tables/bufr/'
C
        ELSE IF( HOST(1:7).EQ.'vpp700e') THEN
C
C         VPP700E BUFR TABLES PATH
C
          CROOT='/vpp700e/mrfs/tables/bufr/'
C
        ELSE IF( HOST(1:6).EQ.'vpp700') THEN
C
C         VPP700 BUFR TABLES PATH
C
          CROOT='/vpp700/mrfs/tables/bufr/'
C
        ELSE IF( HOST(1:4).EQ.'vpp3') THEN
C
C         VPP300 BUFR TABLES PATH
C
          CROOT='/vpp300/mrfs/tables/bufr/'
C
        ELSE
C
C         DEFAULT BUFR TABLES PATH
C
          CROOT='/home/ma/emos/tables/bufr/'
C
        ENDIF
C
C       ADD VERSION NUMBER
C
        ILNG=INDEX(CROOT,' ')
        IEMOSNM = EMOSNUM(1)
        WRITE(CROOT(ILNG:ILNG+5),'(I6.6)') IEMOSNM
        CROOT(ILNG+6:) = '/'
#endif
      ENDIF
C
C
      WRITE(KNTN,'(1H ,A)') '                  ECMWF '
      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H ,A,A)') '     BUFR DECODING SOFTWARE',
     1' VERSION -  6.1 '
      WRITE(KNTN,'(1H ,A)') '            25 AUG 2000. '
      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H ,A)') 'Your path for bufr tables is :'
      WRITE(KNTN,'(1H ,A)')  CROOT(1:63)
C
      DO 101 I=1,JBPW-1
      NMASK(I)=2**I-1
 101  CONTINUE
C
C     FOR VAX MACHINE
C
C     DO 101 I=1,JBPW-2
C     FOR VAX MACHINE
C     NMASK(I)=2**I-1
C101  CONTINUE
C     NMASK(31)=2147483647
C
      IF(NPMISS.LT.0.AND.NPMISS.GT.1) NPMISS=0
      IF(NPRUS.LT.0.AND.NPRUS.GT.1)   NPRUS=0
      IF(NOKEY.LT.0.AND.NOKEY.GT.1)   NOKEY=0
      IF(NOFL.LT.0.AND.NOFL.GT.1)     NOFL=0
C
      RETURN
      END
