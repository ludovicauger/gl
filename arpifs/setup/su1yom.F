      SUBROUTINE SU1YOM

!**** *SU1YOM*  - Initialize level 1 commons and some higher

!     Purpose.
!     --------
!           Initialize level 1 commons
!            and some higher level commons.
!**   Interface.
!     ----------
!        *CALL* *SU1YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :   Common YOMCT1
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SUSPEC   -
!        SUVAZX   - INITIALSE CONTROL VARIABLE
!        SUCNTVVA - INITIALSE CONTROL VARIABLE
!        SUCOS    - INITIALISE COST FUNCTION (SIMULATED OBS.)
!        ABORT

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        Modified by L.Labbe : 93-04-15 - Initializations for NCONF=8xx
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by A. Horanyi: 95-07-20 for ALADIN
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC

!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        F. Rabier  :  96-10-01 - No overwriting of SPA3 by INIT files (L801TL)
!        Modified by R. EL Khatib : 97-08-21 N1ISP, N1MASS, N1XFU and N1RES 
!                                   + prints 
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NCONF    ,LCRAYPVP ,LSIMOB   ,LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT1   , ONLY : NTRAJE   ,N1POS    ,N1HIS    ,N1GDI    ,
     &            N1SDI    ,N1DHP    ,N1ISP    ,N1RES    ,N1XFU    ,
     &            N1MASS   ,N1DHFG   ,N1DHFZ   ,N1DHFD   ,N1CFU    ,
     &            LRFILAF
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPW      ,SPS      ,SPSPD    ,SPSVD    ,SPSV     ,
     &            SPSP     ,SPOR
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMLDDH  , ONLY : LSDDH    ,LHDPR    ,LHDEFG   ,LHDEFZ   ,
     &            LHDEFD
      USE YOMVRTL  , ONLY : L801TL

      IMPLICIT LOGICAL(L)
#include "namct1.h"

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

      REAL :: ZSPUB(1:NFLEVG), ZSPVB(1:NFLEVG)

!      -----------------------------------------------------------------

!*       1.    Initialize control variable (first step of the descent)
!              -------------------------------------------------------

      IF(  NCONF/100.EQ.1.OR.NCONF/100.EQ.3.OR.NCONF/100.EQ.4
     & .OR.NCONF/100.EQ.5.OR.NCONF/100.EQ.6.OR.NCONF/100.EQ.8)THEN
        IF(.NOT.LSIMOB)    THEN
          IF(NCONF.NE.131) THEN
            CALL SUINIF(0)
          ENDIF
          CALL SUCNTVVA
        ELSE
          CALL SUVAZX(NULOUT)
          LLINOR=.TRUE.
          IF (.NOT.L801TL) THEN
            IF(LELAM)THEN
              LLFIRST=.TRUE.
              LLSPOR=.FALSE.
            ENDIF 
            CALL SUSPEC(LLFIRST,0,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP
     &       ,SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)
            LLINOR=.FALSE.
            IF(.NOT.LLSPOR) THEN
              CALL SUGRIDF(LLFIRST,0,SPOR,LLINOR,LLSPOR)
            ENDIF
            IF (LELAM) THEN
              DO JLEV = 1, NFLEVG
                SPUB(JLEV) = ZSPUB(JLEV)
                SPVB(JLEV) = ZSPVB(JLEV)
              ENDDO
            ENDIF
          ENDIF
        ENDIF
      ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize YOMCT1.
!              ------------------


!        2.1 Set implicit default values

      IF(LCRAYPVP) THEN
        NTRAJE=1
      ELSE
        NTRAJE=0
      ENDIF
      N1POS=1
      N1HIS=1
      N1GDI=1
      N1SDI=1
      N1DHP=0
      N1DHFG=0
      N1DHFZ=0
      N1DHFD=0
      N1CFU=1
      N1XFU=1
      N1ISP=0
      N1MASS=1
      N1RES=1
      LRFILAF=.TRUE.

!        2.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
        LRFILAF=.FALSE.
        N1ISP=0
      ELSE
        N1ISP=1
        IF (NCONF.EQ.701) NTRAJE=0
      ENDIF

!*       2.3   READ NAMELIST.

      CALL POSNAM(NULNAM,'NAMCT1')
      READ(NULNAM,NAMCT1)

!*       2.4    CONTROLE SORTIES DDH

      IF ( LSDDH ) THEN
        IF ( LHDPR ) N1DHP = 1
        IF (LHDEFG) N1DHFG=1
        IF (LHDEFZ) N1DHFZ=1
        IF (LHDEFD) N1DHFD=1
      ELSE
        N1DHP = 0
        N1DHFG=0
        N1DHFZ=0
        N1DHFD=0
      ENDIF

!*       2.5   PRINT VALUES

      IF(NTRAJE.EQ.0)THEN
        WRITE(UNIT=NULOUT,FMT='('' TRAJECTORY IN MEMORY '')')
      ELSEIF(NTRAJE.EQ.1)THEN
        WRITE(UNIT=NULOUT,FMT='('' TRAJECTORY ON DISK '')')
      ELSE
        CALL ABOR1('SU1YOM')
      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' N1POS = '',I1,'' N1HIS = '',I1,
     &       '' N1GDI = '',I1,'' N1SDI = '',I1,'' N1DHP = '',I1,
     &       '' N1DHFG= '',I1,'' N1DHFZ= '',I1,'' N1DHFD= '',I1,
     &       '' N1CFU = '',I1,'' N1XFU = '',I1,'' N1ISP = '',I1,
     &       '' N1MASS= '',I1,'' N1RES = '',I1)') 
     &  N1POS,N1HIS,N1GDI,N1SDI,N1DHP,N1DHFG,N1DHFZ,N1DHFD,N1CFU,N1XFU,
     &  N1ISP,N1MASS,N1RES
      WRITE(UNIT=NULOUT,FMT='('' LRFILAF = '',L2)') LRFILAF

!     ------------------------------------------------------------------

!*       3.    Initialize cost-function.
!              -------------------------

      IF(NCONF/100.EQ.1.OR.NCONF/100.EQ.7.OR.NCONF/100.EQ.8)THEN
        CALL SUCOS
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SU1YOM
