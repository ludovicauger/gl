      SUBROUTINE THICPWC(PREPORT,KREPORT,KREPL,
     &                   KVNO   ,KTLEN  ,PTOPP,PBOTP)

!**** SUBROUTINE THICPWC - LAYER THICKNESS/PWCs

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RECALCULATE LAYER THICKNESSES OR PWCS

!**   INTERFACE
!     ---------

!     SUBROUTINE THICPWC(PREPORT,KREPORT,KREPL ,
!                        KVNO   ,KTLEN  ,PTOPP,PBOTP)
!     WHERE: 
!            PREPORT= CMA REPORT
!            KREPORT= CMA REPORT
!            KREPL  = CMA REPORT LEN.
!            KVNO   = VARIABLE NUMBER
!            KTLEN  = LEN. OF PREDEFINED LAYER TABLES
!            PTOPP  = TOP PRESSURES TABLE
!            PBOTP  = BOTTOM PRESSURES TABLE

!        THICPWC IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SINCE SATEM REPORTS DO NOT NECESSARILY REPORT THE THICKNESS
!    AND PWC LAYERS WE WANT TO USE, IT IS DESIRED EITHER TO BREAK THEM
!    UP OR TO SUM THEM UP IN ORDER TO CREATE THE LAYERS WE WANT.

!     EXTERNALS
!     ---------

!        THINUP - BREAK UP THICK SATEM LAYERS
!        SUMUP  - SUM UP THIN SATEM LAYERS

!**  MODIFICATIONS
!    -------------

!-----------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMLAT   ,NCMLON   ,
     &            NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPPP   ,NCMPRL   ,
     &            NCMFOE   ,NCMOER   ,NCMPER   ,NCMRBLN  ,NCMDEV2
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : RDEGREE  ,RMDI
      USE YOMERR   , ONLY : LERRTHI  ,LERRPWC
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

!        1.       REDO SATEM THICKNESSES
!                 ----------------------


!*          1.1   BREAK UP REPORTED LAYERS AS THINLY AS POSSIBLE

      CALL THINUP(PREPORT,KREPORT,KREPL ,
     &            KVNO                   )

!*          1.2   LOOP OVER CMA REPORT

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      ICMAPO = KREPORT(NCMHLN)
      DO JLAY    =  ISTART,IEND,ISKIP

!*          1.2.1 CHECK VARIABLE NUMBER

        IF(KREPORT(JLAY+NCMVNM).NE.KVNO  )                     GO TO 140

!*          1.3   CHECK IF PREDEFINED LAYER

        LLPPENT  =   .FALSE.
        LLRPENT  =   .FALSE.
        DO JCHECK   =   1    ,    KTLEN
          IF(PREPORT(JLAY+NCMPPP).EQ.PTOPP(JCHECK))      THEN
            LLPPENT   =  .TRUE.
            IF(PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK))      THEN
              LLRPENT=  .TRUE.
              GO TO 140
            ENDIF
          ELSEIF(PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK)) THEN
            LLRPENT   =  .TRUE.
          ENDIF
        ENDDO

!*          1.3.1 IF PPP AND RPL ENTRIES UNSATISFIED GO FOR NEXT LAYER

        IF(.NOT. LLPPENT.AND..NOT.LLRPENT)                    GO TO 140

!*          1.3.2 IF RPL NOT SATISFIED BUT PPP IS GO FOR NEXT LAYER

        IF(LLPPENT.AND..NOT.LLRPENT)                          GO TO 140

!*          1.3.3 IF RPL ENTRY SATISFIED BUT PPP IS NOT TRY TO SUM UP

        IF(LLRPENT.AND..NOT.LLPPENT)                          THEN
          ILAY = JLAY
          CALL SUMUP(PREPORT,KREPORT,KREPL,ILAY ,IEND,ISKIP,
     &     KVNO   ,KTLEN  ,PTOPP,PBOTP            )
          GO TO 140
        ENDIF

!*          1.3.4 BOTH ENTRIES SATISFIED BUT NOT PREDEFINED LAYER
!                 SKIP IT


!*          1.4   CLOSE THE LOOP

  140   continue
      ENDDO

!*
!-----------------------------------------------------------------------

!        2.       LOOP OVER CMA REPORT AGAIN AND ASSIGN ERRORS
!                 --------------------------------------------


!*          2.0   PRESET


!*          2.0.1 REPORT LOOP PARAMETERS

      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      ICMAPO = KREPORT(NCMHLN)

!*          2.0.2 REPORT PARAMETERS

      ITMO100= KREPORT(NCMETM ) / 100
      IOBDATE= KREPORT(NCMDAT )
      ZTIMDIF= 0.
      CALL TIMDIF(IOBDATE,ITMO100,ZTIMDIF)
      ICOBTYP= KREPORT(NCMOTP)
      ICCDTYP= IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )
      CALL CMOCTMAP('CODETOSQ',NOUT,ICOBTYP,ICCDTYP,ICOBSQNO,ICCDSQNO)
      ZLAT   = PREPORT(NCMLAT)*RDEGREE
      ZLON   = PREPORT(NCMLON)*RDEGREE
      IPODEV2= NCMFBL+NCMRBLN+NCMDEV2(ICCDSQNO,ICOBSQNO)

!*          2.0.3 ERROR PARAMETERS

      ZWEIGHT=    1.
      CLERROR='CLEAR'

!*          2.1   LOOP OVER REPORT

      DO JLAY    =  ISTART,IEND,ISKIP

!*          2.1.1 CHECK VARIABLE NUMBER

        IF(KREPORT(JLAY+NCMVNM).NE.KVNO  )                  GO TO 250

!*          2.2   CHECK AGAINST PREDEFINED LAYER

        DO JCHECK   =  2    ,   KTLEN
          IF(PREPORT(JLAY+NCMPPP).EQ.PTOPP(JCHECK).AND.
     &     PREPORT(JLAY+NCMPRL).EQ.PBOTP(JCHECK)     )      GO TO 240
        ENDDO

!*          2.3   NOT ANALYSIS LAYER


!*          2.3.1 SET EVENT

        IEVENTNO = ND2EVENT( 1,ICOBSQNO)
        IEVENTVL = 1
        CALL SRGEVENT('SET E',KREPORT(JLAY+IPODEV2),IEVENTNO,IEVENTVL)
        GO TO 250

!*          2.4   ANALYSIS LAYER, GET PERSISTENCE, OBSERVATION AND
!                 FINAL ERRORS

 240    CONTINUE
        IF(LERRTHI.OR.LERRPWC)               THEN
          ZPPP     =    PREPORT(JLAY+NCMPPP)
          ZPPRL    =    PREPORT(JLAY+NCMPRL)

!*          2.4.1 PERSISTENCE ERROR

          ZPERR  =    RMDI
          IF(KVNO.EQ.NVNUMB(  4))      THEN
            IF(LERRTHI)                  THEN
              CALL THIPERR(ZPPP  ,ZPPRL ,
     &         ICOBTYP,ICCDTYP,ZLAT,ZLON,ZTIMDIF,
     &         ZWEIGHT,ZPERR)
            ENDIF    
          ELSE
            IF(LERRPWC)                  THEN
              CALL PWCPERR(ZPPP  ,ZPPRL ,
     &         ICOBTYP,ICCDTYP,ZLAT,ZLON,ZTIMDIF,
     &         ZWEIGHT,ZPERR)
            ENDIF    
          ENDIF

!*          2.4.2 OBSERVATION ERROR

          ZOERR  =    RMDI
          IF(KVNO.EQ.NVNUMB(  4))      THEN
            IF(LERRTHI)                  THEN
              CALL THIOERR(ICOBTYP,ICOBSQNO,ICCDTYP,ICCDSQNO,ZLAT,ZLON,
     &         ZPPP  ,ZPPRL ,CLERROR,
     &         ZOERR)
            ENDIF    
          ELSE
            IF(LERRPWC)                  THEN
              CALL PWCOERR(ICOBTYP,ICOBSQNO,ICCDTYP,ICCDSQNO,ZLAT,ZLON,
     &         ZPPP  ,ZPPRL ,CLERROR,
     &         ZOERR)
            ENDIF    
          ENDIF

!*          2.4.3 FINAL ERROR

          ZFERR  =    RMDI
          CALL FINOERR(ZPERR,ZOERR,ZFERR)

!*          2.4.4 SET ERRORS INTO CMA

          PREPORT(JLAY+NCMOER)  =  ZOERR
          PREPORT(JLAY+NCMPER)  =  ZPERR
          PREPORT(JLAY+NCMFOE)  =  ZFERR
        ENDIF

!*          2.5   CLOSE THE LOOP

  250   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN


      RETURN
      END SUBROUTINE THICPWC
