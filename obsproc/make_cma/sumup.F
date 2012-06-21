      SUBROUTINE SUMUP(PREPORT,KREPORT,KREPL,KSTART,KEND,KSKIP,
     &                 KVNO   ,KTLEN ,PTOPP ,PBOTP             )

!**** SUBROUTINE SUMUP - SUM UP REPORTED THICKNESS/PWC LAYERS

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        SUM UP REPORTED THICKNESS/PWC LAYERS

!**   INTERFACE
!     ---------

!        CALL SUMUP(PREPORT,KREPORT,KREPL,KSTART,KEND,KSKIP,
!                   KVNO   ,KTLEN ,PTOPP ,PBOTP             )
!     WHERE: 
!            PREPORT= CMA REPORT
!            KREPORT= CMA REPORT
!            KREPL  = CMA REPORT LEN.
!            KSTART = CMA START POSITION
!            KEND   = CMA END POSITION
!            KSKIP  = CMA SKIP
!            KVNO   = VARIABLE NUMBER
!            KTLEN  = LEN. OF LAYER TABLE
!            PTOPP  = TOP PRESSURE LAYER TABLE
!            PBOTP  = BOTTOM PRESSURE LAYER TABLE

!        SUMUP IS CALLED BY SUBROUTINE THICPWC

!     METHOD
!     ------

!        LOOP OVER SATEM REPORT AND TRY TO SUM UP REPORTED THICKNESS
!    OR PWC LAYERS SO TO MAKE ANALYSIS LAYER.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES TO SQ. NO.
!        SRGEVENT - SET AN EVENT

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMRDFL  ,NCMFLG   ,
     &            NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMPPP   ,NCMPRL   ,
     &            NCMVAR   ,NCMRBLN  ,NCMDEV2
      USE YOMNUMC  , ONLY : RMDI
      USE YOMNMEV  , ONLY : ND2EVENT
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(KREPL)

     & ,PTOPP  (KTLEN)   ,   PBOTP  (KTLEN)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(KREPL)
!*
!-----------------------------------------------------------------------

!*       1.       SUM UP REPORTED THICKNESS/PWC LAYERS
!                 ------------------------------------


!*          1.0   PRESET

      IOBTYP = KREPORT(NCMOTP)
      ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )
      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
      IPODEV2= NCMFBL+NCMRBLN+NCMDEV2(ICDSQNO,IOTSQNO)

!*          1.1   KEEP PRESSURE, REFERENCE LAEVEL PRESSURE, VARIABLE
!                 AND ITS FLAGS/STATUS/EVENTS

      ZPPP1    =   PREPORT(KSTART+NCMPPP )
      ZPPRL1   =   PREPORT(KSTART+NCMPRL )
      ZDZ1     =   PREPORT(KSTART+NCMVAR )
      IBFLA1   =   KREPORT(KSTART+NCMRDFL)
      IAFLA1   =   KREPORT(KSTART+NCMFLG )
      ISTAT1   =   KREPORT(KSTART+NCMDSTA)
      IEVEN11  =   KREPORT(KSTART+NCMDEV1)
      IBLEVEN1 =   KREPORT(KSTART+NCMDBLE)
      IPOINT1  =   KSTART + IPODEV2
      IEVEN12  =   KREPORT(       IPOINT1)

!*          1.1.1 FIND OUT ENTRY FOR LAYERS TABLE

      DO JENTRY  =   1    ,    KTLEN
        IF(ZPPRL1.EQ.PBOTP(JENTRY))   IENTRY  =  JENTRY
      ENDDO

!*          1.2   LOOP OVER THE REST OF COF REPORT

      DO JSUMUP=   KSTART+KSKIP,KEND,KSKIP

!*          1.2.1 CHECK VARIABLE NUMBER

        IF(KREPORT(JSUMUP+NCMVNM).NE.KVNO  )                   GO TO 150

!*          1.3   KEEP PRESSURE, REF. LEVEL PRESSURE AND THICKNESS

        ZPPP2   =   PREPORT(JSUMUP+NCMPPP )
        ZPPRL2  =   PREPORT(JSUMUP+NCMPRL )
        ZDZ2    =   PREPORT(JSUMUP+NCMVAR )
        IBFLA2  =   KREPORT(JSUMUP+NCMRDFL)
        IAFLA2  =   KREPORT(JSUMUP+NCMFLG )
        ISTAT2  =   KREPORT(JSUMUP+NCMDSTA)
        IEVEN21 =   KREPORT(JSUMUP+NCMDEV1)
        IBLEVEN2=   KREPORT(JSUMUP+NCMDBLE)
        IPOINT2 =   JSUMUP + IPODEV2
        IEVEN22 =   KREPORT(       IPOINT2)

!*          1.4   TRY TO SUM UP

        IF(ZPPP1 .NE.ZPPRL2)                                  GO TO 150

!*          1.4.1 SEE WHETHER SUMMING UP MAKE ANY SENCE

!      IF(ZPPP2 - PTOPP(IENTRY)) 144,143,142
        IF(ZPPP2 - PTOPP(IENTRY).GT.0.) THEN

!*          1.4.2 LOOK FOR NEXT LAYER TO SUM UP

          ZPPP1   =   ZPPP2
          ZDZ1    =   ZDZ1 + ZDZ2
          IBFLA1  =   IOR(IBFLA1,IBFLA2)
          IAFLA1  =   IOR(IAFLA1,IAFLA2)
          ISTAT1  =   IOR(ISTAT1,ISTAT2)
          IEVEN11 =   IOR(IEVEN11,IEVEN21)
          IBLEVEN1=   IOR(IBLEVEN1,IBLEVEN2)
          IEVEN12 =   IOR(IEVEN12,IEVEN22)

!*          1.4.3 IT IS AN ANALYSIS LAYER

        ELSEIF(ZPPP2 - PTOPP(IENTRY).EQ.0.) THEN
          PREPORT(JSUMUP+NCMPRL ) =  ZPPRL1
          IF(ZDZ1.EQ.RMDI.OR.ZDZ2.EQ.RMDI)        THEN
            ZDZ   = RMDI
          ELSE
            ZDZ   = ZDZ1 + ZDZ2
          ENDIF
          PREPORT(JSUMUP+NCMVAR ) =  ZDZ
          KREPORT(JSUMUP+NCMRDFL) =  IOR(IBFLA1  ,IBFLA2)
          KREPORT(JSUMUP+NCMFLG ) =  IOR(IAFLA1  ,IAFLA2)
          KREPORT(JSUMUP+NCMDSTA) =  IOR(ISTAT1  ,ISTAT2)
          KREPORT(JSUMUP+NCMDEV1) =  IOR(IEVEN11 ,IEVEN21)
          KREPORT(JSUMUP+NCMDBLE) =  IOR(IBLEVEN1,IBLEVEN2)
          KREPORT(       IPOINT2) =  IOR(IEVEN12 ,IEVEN22)
          IEVENTNO                =  ND2EVENT( 3,IOTSQNO)
          IEVENTVL                =  1
          CALL SRGEVENT('SET E',KREPORT(IPOINT2),IEVENTNO,IEVENTVL)
          GO TO 2
        ELSE

!*          1.4.4 TOO THICK, LOOK FOR SOMETHING ELSE

        ENDIF

!*          1.5   CLOSE THE LOOP

  150   continue
      ENDDO

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE SUMUP
