      SUBROUTINE THINUP(PREPORT,KREPL,KVNO)

!**** SUBROUTINE THINUP - BREAK UP REPORTED THICKNESS/PWC LAYERS

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        BREAK UP REPORTED THICKNESS/PWC LAYERS

!**   INTERFACE
!     ---------

!        CALL THINUP(PREPORT,KREPL,KVNO)
!     WHERE:
!            PREPORT= CMA REPORT
!            KREPL  = CMA REPORT LEN.
!            KVNO   = VARIABLE NUMBER

!        THINUP IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        LOOP OVER SATEM REPORT AND TRY TO BREAK UP REPORTED THICKNESS
!    OR PWC LAYERS AS FAR AS POSSIBLE.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES TO SQ. NO.
!        CHDEVE2  - SET AN EVENT TO EVENT WORD 2

!**   MODIFICATION
!     ------------
!        Erik Andersson  951205 - Porting this code from COH to IFS
!        Heikki Jarvinen 960303 - Setting the events properly

!-----------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMRDFL  ,NCMFLG   ,
     &            NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMESQN  ,NCMPPP   ,
     &            NCMPRL   ,NCMVAR   ,NCMRBLN  ,NCMDEV2
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCDTBP   ,NCDTOC
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT LOGICAL(L)

      REAL PREPORT(KREPL)

#include "fcobs.h"
!*
!-----------------------------------------------------------------------


!        1.       BREAK UP REPORTED THICKNESS/PWC LAYERS
!                 --------------------------------------

!*          1.0   PRESET

      IOBTYP = INTREA(PREPORT(NCMOTP))
      ICDTYP = IBITS(INTREA(PREPORT(NCMOCH)),NCDTBP ,NCDTOC)
      CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
      IPODEV2= NCMFBL+NCMRBLN+NCMDEV2(ICDSQNO,IOTSQNO)

!*          1.1   LOOP OVER CMA REPORT

      ISTART = INTREA(PREPORT(NCMHLN))
      IEND   = INTREA(PREPORT(NCMRLN)) - 1
      ISKIP  = MAX(1,INTREA(PREPORT(NCMBLN)))

      BREAK_LOOP: DO JBREAK = ISTART,IEND,ISKIP

!*          1.1.1 CHECK VARIABLE NUMBER

        IF(INTREA(PREPORT(JBREAK+NCMVNM)).NE.KVNO) CYCLE BREAK_LOOP

!*          1.2   KEEP PRESSURE, REFERENCE LEVEL PRESSURE, VARIABLE
!                 AND ITS FLAGS/STATUS/EVENTS

        ZPPP1    =   PREPORT(JBREAK+NCMPPP )
        ZPPRL1   =   PREPORT(JBREAK+NCMPRL )
        IF(ZPPRL1.LE.ZPPP1)                        CYCLE BREAK_LOOP
        ZDZ1     =   PREPORT(JBREAK+NCMVAR )
        IBFLA1   =   INTREA(PREPORT(JBREAK+NCMRDFL))
        IAFLA1   =   INTREA(PREPORT(JBREAK+NCMFLG))
        ISTAT1   =   INTREA(PREPORT(JBREAK+NCMDSTA))
        IEVEN11  =   INTREA(PREPORT(JBREAK+NCMDEV1))
        IBLEVEN1 =   INTREA(PREPORT(JBREAK+NCMDBLE))
        IPOINT1  =   JBREAK + IPODEV2
        IEVEN12  =   INTREA(PREPORT(       IPOINT1))

!*          1.3   LOOP FOR THE REST OF THE REPORT

        REST_LOOP: DO JCAL = JBREAK+ISKIP,IEND,ISKIP

!*          1.4   CHECK VARIABLE NUMBER

          IF(INTREA(PREPORT(JCAL+NCMVNM)).NE.KVNO) CYCLE REST_LOOP

!*          1.5   KEEP PRESSURE, REF. LEVEL PRESSURE AND THICKNESS

          ZPPP2   =   PREPORT(JCAL  +NCMPPP )
          ZPPRL2  =   PREPORT(JCAL  +NCMPRL )
          IF(ZPPRL2.LE.ZPPP2)                      CYCLE REST_LOOP
          ZDZ2    =   PREPORT(JCAL  +NCMVAR )
          IBFLA2  =   INTREA(PREPORT(JCAL  +NCMRDFL))
          IAFLA2  =   INTREA(PREPORT(JCAL  +NCMFLG ))
          ISTAT2  =   INTREA(PREPORT(JCAL  +NCMDSTA))
          IEVEN21 =   INTREA(PREPORT(JCAL  +NCMDEV1))
          IBLEVEN2=   INTREA(PREPORT(JCAL  +NCMDBLE))
          IPOINT2 =   JCAL   + IPODEV2
          IEVEN22 =   INTREA(PREPORT(       IPOINT2))

!*          1.6   TRY TO SLICE THE THICK LAYER UP

          IF((ZPPRL1.EQ.ZPPRL2).AND.
     &       (ZPPP1 .GT.ZPPP2 )     )    THEN
            PREPORT(JCAL  +NCMPRL ) = ZPPP1
            IF(ZDZ1.EQ.RMDI.OR.ZDZ2.EQ.RMDI)      THEN
              ZDZ  = RMDI
            ELSE
              ZDZ  = ZDZ2 - ZDZ1
              IF(ZDZ.LT.0) THEN
                ZDZ  = RMDI
              ENDIF
            ENDIF
            PREPORT(JCAL  +NCMVAR ) = ZDZ
            PREPORT(JCAL  +NCMRDFL) = REAINT(IOR(IBFLA1,IBFLA2))
            PREPORT(JCAL  +NCMFLG ) = REAINT(IOR(IAFLA1,IAFLA2))
            PREPORT(JCAL  +NCMDSTA) = REAINT(IOR(ISTAT1,ISTAT2))
            PREPORT(JCAL  +NCMDEV1) = REAINT(IOR(IEVEN11,IEVEN21))
            PREPORT(JCAL  +NCMDBLE) = REAINT(IOR(IBLEVEN1,IBLEVEN2))
            PREPORT(       IPOINT2) = REAINT(IOR(IEVEN12,IEVEN22))
            ISQNO = INTREA(PREPORT(JCAL+NCMESQN))
            IEVNO = 2
            CALL CHDEVE2(PREPORT(1),KREPL,ISQNO,IEVNO)
          ELSE
            CYCLE REST_LOOP
          ENDIF

!*          1.7   SWAP VARIABLES

          ZPPP1    =  ZPPP2
          ZPPRL1   =  ZPPRL2
          ZDZ1     =  ZDZ2
          IBFLA1   =  IBFLA2
          IAFLA1   =  IAFLA2
          ISTAT1   =  ISTAT2
          IEVEN11  =  IEVEN21
          IBLEVEN1 =  IBLEVEN2
          IEVEN12  =  IEVEN22

!*          1.8   CLOSE THE INNER LOOP

        ENDDO REST_LOOP

!*          1.9   CLOSE THE OUTER LOOP

      ENDDO BREAK_LOOP

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE THINUP
