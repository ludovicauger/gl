      SUBROUTINE THINUP(PREPORT,KREPORT,KREPL,
     &                  KVNO                  )

!**** SUBROUTINE THINUP - BREAK UP REPORTED THICKNESS/PWC LAYERS

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        BREAK UP REPORTED THICKNESS/PWC LAYERS

!**   INTERFACE
!     ---------

!        CALL THINUP(PREPORT,KREPORT,KREPL,
!                    KVNO                  )
!     WHERE:
!            PREPORT= CMA REPORT
!            KREPORT= CMA REPORT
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
!        SRGEVENT - SET AN EVENT

!**   MODIFICATION
!     ------------

!-----------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMRDFL  ,NCMFLG   ,
     &            NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMPPP   ,NCMPRL   ,
     &            NCMVAR   ,NCMRBLN  ,NCMDEV2
      USE YOMNMEV  , ONLY : ND2EVENT
      USE YOMNUMC  , ONLY : RMDI
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(KREPL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(KREPL)
!*
!-----------------------------------------------------------------------


!        1.       BREAK UP REPORTED THICKNESS/PWC LAYERS
!                 --------------------------------------


!*          1.0   PRESET

      IOBTYP = KREPORT(NCMOTP)
      ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )
      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
      IPODEV2= NCMFBL+NCMRBLN+NCMDEV2(ICDSQNO,IOTSQNO)

!*          1.1   LOOP OVER CMA REPORT

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      ICMAPO = KREPORT(NCMHLN)
      DO JBREAK = ISTART,IEND,ISKIP

!*          1.1.1 CHECK VARIABLE NUMBER

        IF(KREPORT(JBREAK+NCMVNM).NE.KVNO  )  GOTO 190

!*          1.2   KEEP PRESSURE, REFERENCE LEVEL PRESSURE, VARIABLE
!                 AND ITS FLAGS/STATUS/EVENTS

        ZPPP1    =   PREPORT(JBREAK+NCMPPP )
        ZPPRL1   =   PREPORT(JBREAK+NCMPRL )
        ZDZ1     =   PREPORT(JBREAK+NCMVAR )
        IBFLA1   =   KREPORT(JBREAK+NCMRDFL)
        IAFLA1   =   KREPORT(JBREAK+NCMFLG )
        ISTAT1   =   KREPORT(JBREAK+NCMDSTA)
        IEVEN11  =   KREPORT(JBREAK+NCMDEV1)
        IBLEVEN1 =   KREPORT(JBREAK+NCMDBLE)
        IPOINT1  =   JBREAK + IPODEV2
        IEVEN12  =   KREPORT(       IPOINT1)

!*          1.3   LOOP FOR THE REST OF THE REPORT

        DO JCAL   = JBREAK+ISKIP,IEND,ISKIP

!*          1.4   CHECK VARIABLE NUMBER

          IF(KREPORT(JCAL+NCMVNM).NE.KVNO  ) GO TO 180

!*          1.5   KEEP PRESSURE, REF. LEVEL PRESSURE AND THICKNESS

          ZPPP2   =   PREPORT(JCAL  +NCMPPP )
          ZPPRL2  =   PREPORT(JCAL  +NCMPRL )
          IF(ZPPRL2.LE.ZPPP2)                GO TO 180
          ZDZ2    =   PREPORT(JCAL  +NCMVAR )
          IBFLA2  =   KREPORT(JCAL  +NCMRDFL)
          IAFLA2  =   KREPORT(JCAL  +NCMFLG )
          ISTAT2  =   KREPORT(JCAL  +NCMDSTA)
          IEVEN21 =   KREPORT(JCAL  +NCMDEV1)
          IBLEVEN2=   KREPORT(JCAL  +NCMDBLE)
          IPOINT2 =   JCAL   + IPODEV2
          IEVEN22 =   KREPORT(       IPOINT2)

!*          1.6   TRY TO SLICE THE THICK LAYER UP

          IF((ZPPRL1.EQ.ZPPRL2).AND.
     &     (ZPPP1 .GT.ZPPP2 )     )    THEN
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
            KREPORT(JCAL  +NCMRDFL) = IOR(IBFLA1,IBFLA2)
            KREPORT(JCAL  +NCMFLG ) = IOR(IAFLA1,IAFLA2)
            KREPORT(JCAL  +NCMDSTA) = IOR(ISTAT1,ISTAT2)
            KREPORT(JCAL  +NCMDEV1) = IOR(IEVEN11,IEVEN21)
            KREPORT(JCAL  +NCMDBLE) = IOR(IBLEVEN1,IBLEVEN2)
            KREPORT(       IPOINT2) = IOR(IEVEN12,IEVEN22)
            IEVENTNO                = ND2EVENT( 2,IOTSQNO)
            IEVENTVL                = 1
            CALL SRGEVENT('SET E',KREPORT(IPOINT2),IEVENTNO,IEVENTVL)
          ELSE
            GO TO 180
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

  180     continue
        ENDDO

!*          1.9   CLOSE THE OUTER LOOP

  190   continue
      ENDDO

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE THINUP
