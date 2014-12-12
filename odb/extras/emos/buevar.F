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

      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
C
C
#include "bpar.h"
C
#include "bcomunit.h"
#include "bcomatb.h"
#include "bcombef.h"
#include "bcomwork.h"
#include "bcomwt.h"
#include "bcomroot.h"
#include "bcprq.h"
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
      IF (LHOOK) CALL DR_HOOK('BUEVAR',0,ZHOOK_HANDLE)
 100  CONTINUE
C
      IF(KERR.GT.0 .AND. LHOOK) CALL DR_HOOK('BUEVAR',1,ZHOOK_HANDLE)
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
      CALL GET_ENVIRONMENT_VARIABLE('STD_OUT',YKNTN)
      INKNTN=INDEX(YKNTN,' ')
      IF(INKNTN.EQ.1) THEN
        KNTN=6
      ELSE
        READ(YKNTN,'(I3.3)') KNTN
      END IF
C
      CROOT=' '
      CALL GET_ENVIRONMENT_VARIABLE('BUFR_TABLES',CROOT)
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
        CALL GET_ENVIRONMENT_VARIABLE('HOST',HOST)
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
!      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H ,A,A)') '     BUFR DECODING SOFTWARE',
     1' VERSION -  6.1 '
!      WRITE(KNTN,'(1H ,A)') '            25 AUG 2000. '
!      WRITE(KNTN,'(1H )')
!      WRITE(KNTN,'(1H )')
!      WRITE(KNTN,'(1H )')
      WRITE(KNTN,'(1H ,A)') 'Your path for bufr tables is :'
      WRITE(KNTN,'(1H ,A)')  CROOT(1:63)
C
      DO 101 I=1,JBPW-2
      NMASK(I)=2**I-1
 101  CONTINUE
#ifdef JBPW_64
      NMASK(JBPW-1)=9223372036854775807 ! 2**63-1
#else
      NMASK(JBPW-1)=2147483647          ! 2**31-1
#endif
C
      IF(NPMISS.LT.0.AND.NPMISS.GT.1) NPMISS=0
      IF(NPRUS.LT.0.AND.NPRUS.GT.1)   NPRUS=0
      IF(NOKEY.LT.0.AND.NOKEY.GT.1)   NOKEY=0
      IF(NOFL.LT.0.AND.NOFL.GT.1)     NOFL=0
C
      IF (LHOOK) CALL DR_HOOK('BUEVAR',1,ZHOOK_HANDLE)
      RETURN
      END
