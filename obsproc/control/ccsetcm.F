      SUBROUTINE CCSETCM(KOUT)

!**** SUBROUTINE CCSETCM - CROSS-CHECK SOME CMA COMMON VARIABLES

!        D. VASILJEVIC   ECMWF     05/9/94

!     PURPOSE
!     -------

!        CROSS-CHECK SOME DEFINED GENERAL CMA COMMON VARIABLES

!**   INTERFACE
!     ---------

!        CALL CCSETCM(KOUT)
!     WHERE:
!           KOUT  = OUTPUT UNIT

!        CCSETCM IS CALLED FROM SUBROUTINES

!**   METHOD
!     ------


!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXGICL ,JPMXGRCL ,JPMXICRL ,JPMXICHL ,
     &            JPMXICBL ,JPMXOCRL ,JPMXOCHL ,JPMXOCBL ,JPMXOCDL ,
     &            JPMXOTP  ,JPMXOCT  ,JPMXUP   ,JPMXAD   ,JPMXVAR  ,
     &            JPXSATS
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXDEP   ,NMXUPD   ,
     &            NMXNVO   ,NMXVAR   ,NMXVPL   ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXTOCH  ,NMXATOCH ,NMXSSMCH ,NMXMSUCH ,
     &            NMXSSUCH ,NMXAMSUCH,NMXASSUCH,NMXBEL   ,NMXBFL   ,
     &            NMXBREL  ,NMXTDBL  ,NMXHEL   ,NMXFHL   ,NMXTDHL  ,
     &            NMXCRL   ,NMXDDRS  ,NMXDCL

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.       CROSS-CHECK SOME CMA GENERAL COMMON VARIABLES
!                 ---------------------------------------------


!*          1.21  CROSS CHECK VALUES

      IF(NMXGICML.GT.JPMXGICL)     THEN
        WRITE(KOUT,'(''0WARNINIG IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF INTEGER GLOBAL CMA ARRAY'',
     &   '' TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXGICML
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXGICL
!        CALL ENDRUN
      ENDIF

      IF(NMXGRCML.GT.JPMXGRCL)     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF REAL GLOBAL CMA ARRAY'',
     &   '' TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXGRCML
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXGRCL
!        CALL ENDRUN
      ENDIF

      IF(NMXCRL.GT.JPMXICRL)     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF INPUT CMA REPORT TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXCRL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXICRL
!        CALL ENDRUN
      ENDIF

      IF(NMXHEL.GT.JPMXICHL)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF INPUT CMA HEADER TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXHEL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXICHL
        CALL ENDRUN
      ENDIF

      IF(NMXBEL.GT.JPMXICBL)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF INPUT CMA BODY TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXBEL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXICBL
        CALL ENDRUN
      ENDIF

      IF(NMXCRL.GT.JPMXOCRL)     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF OUTPUT CMA REPORT TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXCRL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXOCRL
!        CALL ENDRUN
      ENDIF

      IF(NMXHEL.GT.JPMXOCHL)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF OUTPUT CMA HEADER TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXHEL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXOCHL
        CALL ENDRUN
      ENDIF

      IF(NMXBEL.GT.JPMXOCBL)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF OUTPUT CMA BODY TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXBEL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXOCBL
        CALL ENDRUN
      ENDIF

      IF(NMXDEP.GT.JPMXAD)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'(''MAX. NO. OF ADD. DEPART. TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF ADD. DEPARTURES'',
     &   '' SET:'',I10)') NMXDEP
        WRITE(KOUT,'('' MAX. NO. OF ADD. DEPARTURES'',
     &   '' EXPECTED:'',I10)') JPMXAD
        CALL ENDRUN
      ENDIF

      IF(NMXUPD.GT.JPMXUP)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. NO. OF UPDATES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF UPDATES'',
     &   '' SET:'',I10)') NMXUPD
        WRITE(KOUT,'('' MAX. NO. OF UPDATES'',
     &   '' EXPECTED:'',I10)') JPMXUP
        CALL ENDRUN
      ENDIF

      IF(NMXOTP.GT.JPMXOTP)    THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. NO. OF CMA OBS. TYPES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF OBS. TYPES'',
     &   '' SET:'',I10)') NMXOTP
        WRITE(KOUT,'('' MAX. NO. OF OBS. TYPES'',
     &   '' EXPECTED:'',I10)') JPMXOTP
        CALL ENDRUN
      ENDIF

      IF(NMXOCT.GT.JPMXOCT)    THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. NO. OF CMA CODE TYPES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF CODE TYPES'',
     &   '' SET:'',I10)') NMXOCT
        WRITE(KOUT,'('' MAX. NO. OF CODE TYPES'',
     &   '' EXPECTED:'',I10)') JPMXOCT
        CALL ENDRUN
      ENDIF

      IF(NMXVAR.GT.JPMXVAR)    THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. NO. OF VARIABLES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF VARIABLES'',
     &   '' SET:'',I10)') NMXVAR
        WRITE(KOUT,'('' MAX. NO. OF VARIABLES'',
     &   '' EXPECTED:'',I10)') JPMXVAR
        CALL ENDRUN
      ENDIF

      IF(NMXDCL.GT.JPMXOCDL)    THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. LEN. OF OUTPUT CMA DDR TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXDCL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXOCDL
        CALL ENDRUN
      ENDIF

      IF(NMXSATS.GT.JPXSATS)    THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETCM'')')
        WRITE(KOUT,'('' MAX. NO. OF SATELLITES TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. NO. :'',I10)') NMXSATS
        WRITE(KOUT,'('' EXPECTED NO. :'',I10)') JPXSATS
        CALL ENDRUN
      ENDIF

!*          1.22  PRINT VALUES

      WRITE(KOUT,'(''0SUBROUTINE CCSETCM; CMA SETUP RELATED'',
     &             '' VALUES:'')')
      WRITE(KOUT,'('' MAX. LEN. OF M.R. INT.  CMA    :'',I10)') NMXGICML
      WRITE(KOUT,'('' MAX. LEN. OF M.R. REAL  CMA    :'',I10)') NMXGRCML
      WRITE(KOUT,'('' MAX. NO. OF ADD. DEPARTURES    :'',I10)') NMXDEP
      WRITE(KOUT,'('' MAX. NO. OF UPDATES            :'',I10)') NMXUPD
      WRITE(KOUT,'('' MAX. NO. OF LEVELS             :'',I10)') NMXNVO
      WRITE(KOUT,'('' MAX. NO. OF VARIABLES          :'',I10)') NMXVAR
      WRITE(KOUT,'('' MAX. NO. OF VARIABLES PER LEVEL:'',I10)') NMXVPL
      WRITE(KOUT,'('' MAX. NO. OF OBS. TYPES         :'',I10)') NMXOTP
      WRITE(KOUT,'('' MAX. NO. OF OBS. CODE TYPES    :'',I10)') NMXOCT
      WRITE(KOUT,'('' MAX. NO. OF SATELLITES         :'',I10)') NMXSATS
      WRITE(KOUT,'('' MAX. NO. OF TOVS CHANNELS      :'',I10)') NMXTOCH
      WRITE(KOUT,'('' MAX. NO. OF MSU CHANNELS       :'',I10)') NMXMSUCH
      WRITE(KOUT,'('' MAX. NO. OF SSU CHANNELS       :'',I10)') NMXSSUCH
      WRITE(KOUT,'('' MAX. NO. OF ATOVS CHANNELS     :'',I10)') NMXATOCH
      WRITE(KOUT,'('' MAX. NO. OF AMSU CHANNELS      :'',I10)') 
     &  NMXAMSUCH
      WRITE(KOUT,'('' MAX. NO. OF ASSU CHANNELS      :'',I10)') 
     &  NMXASSUCH
      WRITE(KOUT,'('' MAX. NO. OF SSMI CHANNELS      :'',I10)') NMXSSMCH
      WRITE(KOUT,'('' MAX. NO. OF DDRS               :'',I10)') NMXDDRS
      WRITE(KOUT,'('' MAX. LEN. OF BODY ENT. (F.P.)  :'',I10)') NMXBFL
      WRITE(KOUT,'('' MAX. LEN. OF BODY ENT. (R.D.P.):'',I10)') NMXBREL
      WRITE(KOUT,'('' MAX. LEN. OF BODY ENT. (T.D.)  :'',I10)') NMXTDBL
      WRITE(KOUT,'('' MAX. LEN. OF BODY ENT.         :'',I10)') NMXBEL
      WRITE(KOUT,'('' MAX. LEN. OF HEADER (F.P.)     :'',I10)') NMXFHL
      WRITE(KOUT,'('' MAX. LEN. OF HEADER (T.D.)     :'',I10)') NMXTDHL
      WRITE(KOUT,'('' MAX. LEN. OF HEADER            :'',I10)') NMXHEL
      WRITE(KOUT,'('' MAX. LEN. OF REPORT            :'',I10)') NMXCRL
      WRITE(KOUT,'('' MAX. LEN. OF DDR               :'',I10)') NMXDCL
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE CCSETCM
