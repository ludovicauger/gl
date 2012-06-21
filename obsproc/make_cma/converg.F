      SUBROUTINE CONVERG(KREPORT,PREPORT ,
     &                   KCOIN  ,KCOFAIL ,
     &                   KCVLIN ,KCVLFAIL,
     &                   KCCIN  ,KCCFAIL  )

!**** *CONVERG* - EXTRACT STATISTICS AND PREFORM CONVERGENCE TEST

!     Purpose.
!     -------

!           EXTRACT NECESSARY PARAMETERS AND CALCULATE CONVERGENCE.

!**   Interface.
!     ---------


!     Author: D. VASILJEVIC
!     Date  : 93-01-24

!--------------------------------------------------------------------

      USE YOMCMA   , ONLY : NMXOTP   ,NMXTOCH  ,NMXCRL   ,NUSDUPD
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMOCH   ,NCMLAT   ,NCMLON   ,NCDTBP   ,NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMPPP   ,NCMOMN   ,
     &            NCMIFC1  ,NCMIFC2  ,NCMIOMN
      USE YOMNUMC  , ONLY : RDEGREE  ,RMDI
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
      USE YOMVNMB  , ONLY : NOVARIB  ,NVNUMB
      USE YOMLVLY  , ONLY : NMXSTLV  ,STPRELV
      USE COMDIA   , ONLY : RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,
     &            NOCTRQ
      USE YOMLIM   , ONLY : RCONLIM
      USE YOMNMCOD , ONLY : NHEIGVC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT (NMXCRL  )

!--------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL                  )

     & ,KCOIN   (NMXOTP                  )
     & ,KCOFAIL (NMXOTP                  )
     & ,KCVLIN  (NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCVLFAIL(NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCCIN   (                 NMXTOCH)
     & ,KCCFAIL (                 NMXTOCH)
!*
!--------------------------------------------------------------------

!        1.       INITIATE
!                 --------


!*          1.1    OBS. PARAMETERS

      ZLAT    = PREPORT(NCMLAT) * RDEGREE
      ZLON    = PREPORT(NCMLON) * RDEGREE
      IOBTYP  = KREPORT(NCMOTP)
      ICDTYP  = IBITS(KREPORT(NCMOCH),NCDTBP ,NCDTOC )

!*          1.2    CHECK IF OBS. TO BE LOOKED AT


!*          1.2.1  OBS./CODE TYPE

      IF(NOCTRQ.EQ.   999)                          GO TO 122
      IF(IOBTYP.EQ.NOCTRQ)                          GO TO 122
      IF(ICDTYP.EQ.NOCTRQ)                          GO TO 122
      GO TO 3

!*          1.2.2  POSITION

 122  CONTINUE
      IF(ZLAT.LT.RDISLAT)                           GO TO 3
      IF(ZLAT.GT.RDINLAT)                           GO TO 3
      IF(RDIWLON.LT.RDIELON)         THEN
        IF(ZLON.LT.RDIWLON. OR.ZLON.GT.RDIELON)    GO TO 3
      ELSE
        IF(ZLON.LT.RDIWLON.AND.ZLON.GT.RDIELON)    GO TO 3
      ENDIF

!*          1.3    MAP OBS./CODE TYPE

      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)

!*          1.4    ADD OBS. TO A LIST

      KCOIN  (IOTSQNO) = KCOIN  (IOTSQNO) + 1
!*
!-----------------------------------------------------------------------

!        2.       |a/b| CALCULATION
!                 -----------------


!*          2.1    LOOP OVER BODIES OF REPORT

      LLPRINT = .FALSE.
      ISTART = KREPORT(NCMHLN)
      IEND   = KREPORT(NCMRLN) - 1
      ISKIP  = MAX(1,KREPORT(NCMBLN))
      DO J = ISTART,IEND,ISKIP


!*          2.1.1  VARIABLE NO.

        IVARNO  = KREPORT(J+NCMVNM)
        IAVARNO = 0
        DO JV = 1 , NOVARIB 
          IF(IVARNO.EQ.NVNUMB(JV))         THEN
            IAVARNO = JV
            GO TO 2112
          ENDIF
        ENDDO
        WRITE(NOUT,'('' *** VARIABLE NO. NOT KNOWN:'',I10)')  IVARNO 
        WRITE(NOUT,'(''     OBSERVATION TYPE      :'',I10)')  IOBTYP 
        WRITE(NOUT,'(''     LATITUDE              :'',F10.2)') ZLAT
        WRITE(NOUT,'(''     LONGITUDE             :'',F10.2)') ZLON
        CALL ENDRUN
 2112   CONTINUE  

!*          2.1.2  OBS. LEVEL

!     IF(IVARNO.EQ.NVNUMB(47))   THEN  
!        ZLEVEL = PREPORT(J+NCMVAR)
!     ELSE
        ZLEVEL = PREPORT(J+NCMPPP)
        IVERCO = KREPORT(J+NCMVCO)  
        IF(ZLEVEL.EQ.RMDI)                   THEN
          WRITE(NOUT,'('' *** VERTICAL COORDINATE MISSING'')')
          WRITE(NOUT,'(''     OBSERVATION TYPE :'',I10)')   IOBTYP 
          WRITE(NOUT,'(''     VERTICAL COORDIN.:'',I10)')   IVERCO 
          WRITE(NOUT,'(''     VARIABLE NO.     :'',I10)')   IVARNO 
          WRITE(NOUT,'(''     LATITUDE         :'',F10.2)') ZLAT
          WRITE(NOUT,'(''     LONGITUDE        :'',F10.2)') ZLON
          GO TO 240
        ENDIF
        IF(IVERCO.EQ.NHEIGVC)                THEN
          CALL Z2PICAO(ZLEVEL,ZPRESAU)
          ZLEVEL  = ZPRESAU * 100.
        ENDIF
!     ENDIF

!*          2.1.3  MAP ZLEVEL INTO LIST

        ILEVEL = 0
        IF(IOBTYP.EQ.NSYNOP.OR.
     &   IOBTYP.EQ.NAIREP.OR.
     &   IOBTYP.EQ.NSATOB.OR.
     &   IOBTYP.EQ.NDRIBU.OR.
     &   IOBTYP.EQ.NTEMP .OR.
     &   IOBTYP.EQ.NPILOT.OR.
     &   IOBTYP.EQ.NPAOB .OR.
     &   (IOBTYP.EQ.NSATEM.AND.(IVARNO.EQ.NVNUMB( 4).OR.
     &   IVARNO.EQ.NVNUMB( 6)    ))) THEN
          DO JL = 1 , NMXSTLV
            IF(ZLEVEL.GE.STPRELV(JL))     THEN
              ILEVEL = JL
              GO TO 2132
            ENDIF
          ENDDO
          ILEVEL = NMXSTLV
        ELSEIF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
          ILEVEL = INT(ZLEVEL)
        ELSEIF(IOBTYP.EQ.NSCATT)                            THEN
          ILEVEL = 1
        ENDIF
 2132   CONTINUE  

!*          2.2    EXTRACT NECESSARY INIFO. FOR a,b CALCULATION


!*          2.2.1 INITIAL DEPARTURE AT HIGHER RESOLUTION

        Zdx     = 0.
        IF(PREPORT(J+NCMIFC1(  1)).NE.RMDI)     THEN
          Zdx     = PREPORT(J+NCMIFC1(  1))
        ELSE
          GO TO 240
        ENDIF

!*          2.2.2 PERTURBED DEPARTURE AT HIGHER RESOLUTION

        Zdxpdx  = 0.
        INDEX   = 0  
        IF(NUSDUPD.GT.1)       THEN
          INDEX   = NCMIFC1(  2)
        ELSE
          INDEX   = NCMOMN
        ENDIF
        IF(PREPORT(J+INDEX).NE.RMDI)            THEN
          Zdxpdx  = PREPORT(J+INDEX)
        ELSE
          GO TO 240
        ENDIF

!*          2.2.3 DEPARTURE AT LOWER RESOLUTION

        Zdsx    = 0.
        IF(PREPORT(J+NCMIFC2(  1)).NE.RMDI)     THEN
          Zdsx    = PREPORT(J+NCMIFC2(  1))
        ELSE
          GO TO 240
        ENDIF

!*          2.2.4 PERTURBED DEPARTURE AT LOWER RESOLUTION

        Zdsxpdx = 0.
        IF(PREPORT(J+NCMIOMN(  1)).NE.RMDI)     THEN
          Zdsxpdx = -PREPORT(J+NCMIFC1(  1))+PREPORT(J+NCMIFC2(  1))+
     &     PREPORT(J+NCMIOMN(  1))
        ELSE
          GO TO 240
        ENDIF

!*          2.2.5 STORE VARIABLE/LEVEL IN THE LISTS

        IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
          KCCIN  (                ILEVEL ) =
     &     KCCIN  (                ILEVEL ) + 1
        ELSE
          KCVLIN (IOTSQNO,IAVARNO,ILEVEL ) = 
     &     KCVLIN (IOTSQNO,IAVARNO,ILEVEL ) + 1
        ENDIF

!*          2.3   CALCULATE a/b

        Za      = (Zdxpdx-zdx) - (Zdsxpdx-zdsx)
        Zb      = Zdsxpdx - zdsx
        ZaOZb   = ABS(Za/Zb)

!*          2.3.1 CHECK THE RATIO

        IF(ZaOZb.GE.RCONLIM)    THEN
          IF(.NOT.LLPRINT)        THEN
            KCOFAIL(IOTSQNO) = KCOFAIL(IOTSQNO) + 1
!           WRITE(NOUT,'('' OBS. TYPE='',I5,'' CODE TYPE='',I5)')
!    1                      IOBTYP,ICDTYP
!           WRITE(NOUT,'('' LAT='',F10.2,'' LON='',F10.2)') ZLAT,ZLON
            LLPRINT = .TRUE.
          ENDIF
          IF(IOBTYP.EQ.NSATEM.AND.IVARNO.EQ.NVNUMB(50))   THEN
            KCCFAIL(                 ILEVEL ) =
     &                 KCCFAIL(                 ILEVEL ) + 1
          ELSE
            KCVLFAIL(IOTSQNO,IAVARNO,ILEVEL ) = 
     &                 KCVLFAIL(IOTSQNO,IAVARNO,ILEVEL ) + 1
          ENDIF
!        WRITE(NOUT,'('' VAR. NO.='',I5)')    IVARNO
!        WRITE(NOUT,'('' LEVEL   ='',F10.2)') ZLEVEL
!        WRITE(NOUT,'('' |a/b|   ='',F7.5)')  ZaOZb
!        WRITE(NOUT,'('' d (x),d (x+dx)='',2(F10.5,1x))') Zdx,Zdxpdx
!        WRITE(NOUT,'('' ds(x),ds(x+dx)='',2(F10.5,1x))') Zdsx,Zdsxpdx
        ENDIF

!*          2.4   CLOSE THE BODY LOOP

  240   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

 3    CONTINUE
      RETURN
      END SUBROUTINE CONVERG
