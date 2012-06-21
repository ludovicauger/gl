      SUBROUTINE CCSETBU(KOUT)

!**** SUBROUTINE CCSETBU - CROSS-CHECK SOME BUFR GENERAL COMMON
!                          VARIABLES

!        D. VASILJEVIC   ECMWF     05/9/94

!     PURPOSE
!     -------

!        CROSS-CHECK SOME BUFR GENERAL COMMON VARIABLES

!**   INTERFACE
!     ---------

!        CALL CCSETBU(KOUT)
!     WHERE:
!           KOUT  = OUTPUT UNIT

!        CCSETBU IS CALLED FROM SUBROUTINES

!**   METHOD
!     ------

!-----------------------------------------------------------------------


      USE PARBUFR  , ONLY : JPMXGIBL ,JPMXGRBL ,JPBFLI   ,JPMXBR   ,
     &            JPSUP    ,JPSEC0   ,JPSEC1   ,JPSEC2   ,JPSEC3   ,
     &            JPSEC4   ,JPKEY    ,JPELEM   ,JPVALS   ,JPCVALS  ,
     &            JPDREP   ,
     &            JPMXBEL  ,JPMXBOT  ,
     &            JPMXBST  ,JPBUFRE  ,JPMXBSTN
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXBUEL  ,NMXGIBUL ,
     &            NMXGRBUL ,NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,
     &            NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,
     &            NPELEM   ,NPVALS   ,NPDREP   ,NPCVALS  ,
     &            NPPLELM  ,NPPLPKT  ,NPPLPFM  ,
     &            NBUFCELM ,NBUFCPKT ,NBUFCPFM ,NMXBSTN  ,NPBUFRE

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        2.       CROSS-CHECK SOME BUFR GENERAL COMMON VARIABLES
!                 ----------------------------------------------


!*          2.5   CROSS CHECK VALUES

      IF(NMXBOT.GT.JPMXBOT)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. NO. OF BUFR OBS. TYPES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF OBS. TYPES SET :'',I10)') NMXBOT
        WRITE(KOUT,'('' NO. OF OBS. TYPES  EXPECTED:'',I10)') JPMXBOT
        CALL ENDRUN
      ENDIF

      IF(NMXBST.GT.JPMXBST)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. NO. OF BUFR SUBTYPES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF SUBTYPES SET :'',I10)') NMXBST
        WRITE(KOUT,'('' NO. OF SUBTYPES  EXPECTED:'',I10)') JPMXBST
        CALL ENDRUN
      ENDIF

      IF(NMXBUEL.GT.JPMXBEL)     THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. NO. OF BUFR ELEMENTS'',
     &   '' (FOR FORMAT CHECKING TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. OF ELEMENTS SET :'',I10)') NMXBUEL
        WRITE(KOUT,'('' NO. OF ELEMENTS EXPECTED :'',I10)') JPMXBEL
        CALL ENDRUN
      ENDIF

      IF(NPSUP  .GT.JPSUP  )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SUPP. ARRAY TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SUP. ARRAY SET:'',I10)') NPSUP
        WRITE(KOUT,'('' LEN. OF SUP. ARRAY EXPECTED:'',I10)') JPSUP
!        CALL ENDRUN
      ENDIF

      IF(NPSEC0 .GT.JPSEC0 )     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 0 TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 0 SET:'',I10)') NPSEC0
        WRITE(KOUT,'('' LEN. OF SECTION 0 EXPECTED:'',I10)') JPSEC0
!        CALL ENDRUN
      ENDIF

      IF(NPSEC1 .GT.JPSEC1 )     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 1 TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 1 SET:'',I10)') NPSEC1
        WRITE(KOUT,'('' LEN. OF SECTION 1 EXPECTED:'',I10)') JPSEC1
!        CALL ENDRUN
      ENDIF

      IF(NPSEC2 .GT.JPSEC2 )     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 2 TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 2 SET:'',I10)') NPSEC2
        WRITE(KOUT,'('' LEN. OF SECTION 2 EXPECTED:'',I10)') JPSEC2
!        CALL ENDRUN
      ENDIF

      IF(NPSEC3 .GT.JPSEC3 )     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 3 TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 3 SET:'',I10)') NPSEC3
        WRITE(KOUT,'('' LEN. OF SECTION 3 EXPECTED:'',I10)') JPSEC3
!        CALL ENDRUN
      ENDIF

      IF(NPSEC4 .GT.JPSEC4 )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 4 TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF SECTION 4 SET:'',I10)') NPSEC4
        WRITE(KOUT,'('' LEN. OF SECTION 4 EXPECTED:'',I10)') JPSEC4
!        CALL ENDRUN
      ENDIF

      IF(NPKEY  .GT.JPKEY  )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. OF KEY TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. OF KEY SET:'',I10)') NPKEY
        WRITE(KOUT,'('' LEN. OF KEY EXPECTED:'',I10)') JPKEY
!        CALL ENDRUN
      ENDIF

      IF(NPELEM .GT.JPELEM )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR ELEMENTS TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. FOR ELEMENTS SET:'',I10)') NPELEM
        WRITE(KOUT,'('' LEN. FOR ELEMENTS EXPECTED:'',I10)') JPELEM
!        CALL ENDRUN
      ENDIF

      IF(NPVALS .GT.JPVALS )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR VALUES TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. FOR VALUES SET:'',I10)') NPVALS
        WRITE(KOUT,'('' LEN. FOR VALUES EXPECTED:'',I10)') JPVALS
!        CALL ENDRUN
      ENDIF

      IF(NPCVALS.GT.JPCVALS)     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR CHARACTERS TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. FOR CHARACTERS SET:'',I10)') NPCVALS
        WRITE(KOUT,'('' LEN. FOR CHARACTERS EXPECTED:'',I10)') JPCVALS
!        CALL ENDRUN
      ENDIF

      IF(NPDREP .GT.JPDREP )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. NO. OF DELAYED REPL. FACTORS TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. SET                :'',I10)') NPDREP
       WRITE(KOUT,'('' MAX. NO. EXPECTED           :'',I10)') JPDREP
!        CALL ENDRUN
      ENDIF

      IF(NMXBSTN.NE.JPMXBSTN)    THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. (TOTAL) NO. OF BUFR SUBTYPES TOO BIG'')')
        WRITE(KOUT,'('' MAX. NO. SET                :'',I10)') NMXBSTN
        WRITE(KOUT,'('' MAX. NO. EXPECTED           :'',I10)') JPMXBSTN
        CALL ENDRUN
      ENDIF

      IF(NMXGIBUL.GT.JPMXGIBL)     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR BUFR INTEGER GLOBAL ARRAY'',
     &   '' TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXGIBUL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXGIBL
!        CALL ENDRUN
      ENDIF

      IF(NMXGRBUL.GT.JPMXGRBL)     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR BUFR REAL GLOBAL ARRAY'',
     &   '' TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. LEN.:'',I10)') NMXGRBUL
        WRITE(KOUT,'('' EXPECTED LEN.:'',I10)') JPMXGRBL
!        CALL ENDRUN
      ENDIF

      IF(NMXBR   .GT.JPMXBR  )     THEN
        WRITE(KOUT,'(''0WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. NO. OF BUFR MESSAGES TOO BIG'')')
        WRITE(KOUT,'('' SET MAX. NO. :'',I10)') NMXBR
        WRITE(KOUT,'('' EXPECTED NO. :'',I10)') JPMXBR
!        CALL ENDRUN
      ENDIF

      IF(NPBFLI .GT.JPBFLI )     THEN
        WRITE(KOUT,'(''00WARNING IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' MAX. LEN. FOR BUFR IO TOO BIG'')')
        WRITE(KOUT,'('' MAX. LEN. FOR BUFR IO SET:'',I10)') NPBFLI
        WRITE(KOUT,'('' LEN. FOR BUFR IO EXPECTED:'',I10)') JPBFLI
!        CALL ENDRUN
      ENDIF

      DO JC = 0,255
        IF(NBUFCPKT(JC).GT.1)                   THEN
          IF(NBUFCELM(JC)*NBUFCPKT(JC).NE.NPVALS)     THEN
            WRITE(KOUT,'(''00ERROR IN SUBROUTINE CCSETBU'')')
            WRITE(KOUT,'('' COMPRESSION SET UP WRONG FOR'',
     &                   '' FOR BUFR SUBTUPE:'',I10)') JC
            WRITE(KOUT,'('' MAX. NO. OF ELEMENTS SET:'',I10)') NPVALS
            WRITE(KOUT,'('' MAX. LEN. OF A SUB-SET  :'',I10)')
     &                      NBUFCELM(JC)
            WRITE(KOUT,'('' MAX. NO. OF SUB_SETS    :'',I10)')
     &                      NBUFCPKT(JC)
            CALL ENDRUN
          ENDIF
        ENDIF
      ENDDO

      IF(NPBUFRE.GT.JPBUFRE)     THEN
        WRITE(KOUT,'(''00ERROR IN SUBROUTINE CCSETBU'')')
        WRITE(KOUT,'('' BUFR EDDITIONS LIST LONGER THAN EXPECTED'')')
        CALL ENDRUN
      ENDIF

!*          2.6   PRINT VALUES

      WRITE(KOUT,'(''0SUBROUTINE CCSETBU; BUFR SETUP RELATED'',
     &             '' VALUES:'')')
      WRITE(KOUT,'('' MAX. NO. OF OBS. TYPES      :'',I10)') NMXBOT
      WRITE(KOUT,'('' MAX. NO. OF SUBTYPES        :'',I10)') NMXBST
      WRITE(KOUT,'('' FORMAT CHECKING BUFR'')')
      WRITE(KOUT,'('' STRING MAX LEN.             :'',I10)') NMXBUEL
      WRITE(KOUT,'('' MAX. LEN. OF SUPP. ARR.     :'',I10)') NPSUP
      WRITE(KOUT,'('' MAX. LEN. OF SECTION 0      :'',I10)') NPSEC0
      WRITE(KOUT,'('' MAX. LEN. OF SECTION 1      :'',I10)') NPSEC1
      WRITE(KOUT,'('' MAX. LEN. OF SECTION 2      :'',I10)') NPSEC2
      WRITE(KOUT,'('' MAX. LEN. OF SECTION 3      :'',I10)') NPSEC3
      WRITE(KOUT,'('' MAX. LEN. OF SECTION 4      :'',I10)') NPSEC4
      WRITE(KOUT,'('' MAX. LEN. OF KEY            :'',I10)') NPKEY
      WRITE(KOUT,'('' MAX. LEN. FOR DESCRIP.      :'',I10)') NPELEM
      WRITE(KOUT,'('' MAX. LEN. FOR VALUES        :'',I10)') NPVALS
      WRITE(KOUT,'('' MAX. LEN. FOR CHAR.         :'',I10)') NPCVALS
      WRITE(KOUT,'('' MAX. NO. OF D.R.F           :'',I10)') NPDREP
      WRITE(KOUT,'('' MAX. LEN. FOR BUFR IO       :'',I10)') NPBFLI
      WRITE(KOUT,'('' MAX. LEN. OF M.R. I.B.      :'',I10)') NMXGIBUL
      WRITE(KOUT,'('' MAX. LEN. OF M.R. R.B.      :'',I10)') NMXGRBUL
      WRITE(KOUT,'('' MAX. NO. OF BUFR MESS.      :'',I10)') NMXBR
      WRITE(KOUT,'('' MAX. LEN. PLTF VALUES       :'',I10)') NPPLELM
      WRITE(KOUT,'('' MAX. NO. PLTF PLATFORMS     :'',I10)') NPPLPFM
      WRITE(KOUT,'('' MAX. NO. PLTF PACKETS       :'',I10)') NPPLPKT
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE CCSETBU
