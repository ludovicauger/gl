      SUBROUTINE SUCFUFP


      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : NSTOP
      USE YOMAFN   , ONLY : CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF   ,
     &            CNCUSS   ,CNCVSS   ,CNCSSH   ,CNCSLH   ,CNCTSP   ,
     &            CNCTCC   ,CNCBLD   ,CNCSSR   ,CNCSTR   ,CNCTSR   ,
     &            CNCTTR   ,CNCCCC   ,CNCHCC   ,CNCMCC   ,CNCLCC   ,
     &            CNCUGW   ,CNCVGW   ,CNCE     ,CNCS     ,CNCLHE   ,
     &            CNCLHS   ,CNCC     ,CNCWS    ,CNCSNS   ,CNCQTO   ,
     &            CNCTO3   ,CNCTME   ,CNCICE   ,CNCLI    ,CNCCVU   ,
     &            CNCCVV   ,CNCCVQ   ,CNCCVS   ,CNCTUQ   ,CNCTUS   ,
     &            CNCSOC   ,CNCTHC   ,CNCSOP   ,CNCTOP   ,CNCSOD   ,
     &            CNCTHD   ,CNCFON   ,CNCCHS   ,CNCEAS   ,CNCSRU   ,
     &            CNCDRU   ,CNCIRU   ,CNCETP   ,CNCTP
      USE YOMFPC   , ONLY : CFPCFU   ,NFPCFU
      USE YOMCFU   , ONLY : NFRRC    ,LCUMFU   ,LREACFU  ,LSTRD    ,
     &            LSTRC    ,LSTRT    ,LFPLC    ,LFPLS    ,LFR      ,
     &            LNEB     ,LAMIP    ,LRAYS    ,LNEBTT   ,LFSF     ,
     &            LFSOIL   ,LNEBPAR

#ifdef DOC

!**** *SUCFUFP*  - INITIALIZE CUMULATED FLUXES SWITCHES FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        Modify default values to allow post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUCFUFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC
!        YOMCFU

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER CLMARK*39
!     ------------------------------------------------------------------

!*       1. MODIFY DEFAULT VALUES
!           ---------------------

      IF (NFPCFU.GT.0) THEN

        LCUMFU=.TRUE.
        IF (NSTOP.EQ.0) THEN
          LREACFU=.TRUE.
        ENDIF

        IUSS=0
        IVSS=0
        IUGW=0
        IVGW=0
        IUCV=0
        IVCV=0

        DO JFLD=1,NFPCFU
          IF     (CFPCFU(JFLD).EQ.CNCLSP) THEN
            LFPLS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCP ) THEN
            LFPLC=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCLSS) THEN
            LFPLS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCSF) THEN
            LFPLC=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCUSS) THEN
            LFSF=.TRUE.
            IUSS=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCVSS) THEN
            LFSF=.TRUE.
            IVSS=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCSSH) THEN
            LFSF=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSLH) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTSP) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTCC) THEN
            LNEBTT=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCBLD) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSSR) THEN
            LFR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSTR) THEN
            LFR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTSR) THEN
            LFR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTTR) THEN
            LFR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCCC) THEN
            LNEBPAR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCHCC) THEN
            LNEBPAR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCMCC) THEN
            LNEBPAR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCLCC) THEN
            LNEBPAR=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCUGW) THEN
            LSTRD=.TRUE.
            IUGW=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCVGW) THEN
            LSTRD=.TRUE.
            IVGW=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCE) THEN
            LFSF=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCS  ) THEN
            LFSF=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCLHE) THEN
            LFSF=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCLHS) THEN
            LFSF=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCC) THEN
            LNEB=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCWS ) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSNS) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCQTO) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTO3) THEN
!           there is no switch for ozone as cumulated flux
          ELSEIF (CFPCFU(JFLD).EQ.CNCTME) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCICE) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCLI ) THEN
            LAMIP=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCVU) THEN
            LSTRC=.TRUE.
            IUCV=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCCVV) THEN
            LSTRC=.TRUE.
            IVCV=1
          ELSEIF (CFPCFU(JFLD).EQ.CNCCVQ) THEN
            LSTRC=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCVS) THEN
            LSTRC=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTUQ) THEN
            LSTRT=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTUS) THEN
            LSTRT=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSOC) THEN
            IF (NFRRC.EQ.0) CALL ABOR1('CAN''T CHOOSE NFRRC MYSELF !')
          ELSEIF (CFPCFU(JFLD).EQ.CNCTHC) THEN
            IF (NFRRC.EQ.0) CALL ABOR1('CAN''T CHOOSE NFRRC MYSELF !')
          ELSEIF (CFPCFU(JFLD).EQ.CNCSOP) THEN
            LRAYS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTOP) THEN
            LRAYS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSOD) THEN
            LRAYS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTHD) THEN
            LRAYS=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCFON) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCCHS) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCEAS) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCSRU) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCDRU) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCIRU) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCETP) THEN
            LFSOIL=.TRUE.
          ELSEIF (CFPCFU(JFLD).EQ.CNCTP ) THEN
            LFSOIL=.TRUE.
          ELSE
            CLMARK=CFPCFU(JFLD)//' NOT FOUND '
            WRITE(NULERR,*) CLMARK
          ENDIF
        ENDDO
        IF ((IUSS.NE.IVSS).OR.
     &   (IUGW.NE.IVGW).OR.
     &   (IUCV.NE.IVCV)) THEN
          CALL ABOR1
     &     ('U AND V COMPONENTS ARE BOTH NECESSARY !')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SUCFUFP
