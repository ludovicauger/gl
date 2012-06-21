      SUBROUTINE SUXFUFP


      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : NSTOP
      USE YOMAFN   , ONLY : CNXTCC   ,CNX10U   ,CNX10V   ,CNX2T    ,
     &            CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,
     &            CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,CNXCVU   ,
     &            CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,CNXTUV   ,
     &            CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,CNXLSP   ,
     &            CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,CNXSTR   ,
     &            CNXTSR   ,CNXTTR   ,CNXUBL   ,CNXVBL   ,CNXTBL   ,
     &            CNXQBL   ,CNXGBL   ,CNXST    ,CNXDT    ,CNXSW    ,
     &            CNXDW    ,CNXSNS
      USE YOMFPC   , ONLY : CFPXFU   ,NFPXFU
      USE YOMXFU   , ONLY : LXFU     ,LREAXFU  ,LXTRD    ,LXTRC    ,
     &            LXTRT    ,LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,
     &            LXNEBTT  ,LXNEBPA  ,LXSF     ,LXRES    ,LXCLS    ,
     &            LXBAS

#ifdef DOC

!**** *SUXFUFP*  - INITIALIZE INSTANTANEOUS FLUXES SWITCHES FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        Modify default values to allow post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUXFUFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC
!        YOMXFU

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

      IF (NFPXFU.GT.0) THEN

        LXFU=.TRUE.
        IF (NSTOP.EQ.0) THEN
          LREAXFU=.TRUE.
        ENDIF

        IU10=0
        IV10=0
        IUCV=0
        IVCV=0
        IUTU=0
        IVTU=0
        IUGW=0
        IVGW=0
        IUBL=0
        IVBL=0

        DO JFLD=1,NFPXFU
          IF     (CFPXFU(JFLD).EQ.CNXTCC) THEN
            LXNEBTT=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNX10U) THEN
            LXCLS=.TRUE.
            IU10=1
          ELSEIF (CFPXFU(JFLD).EQ.CNX10V) THEN
            LXCLS=.TRUE.
            IV10=1
          ELSEIF (CFPXFU(JFLD).EQ.CNX2T ) THEN
            LXCLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNX2SH) THEN
            LXCLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNX2RH) THEN
            LXCLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXCCC) THEN
            LXNEBPA=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXHCC) THEN
            LXNEBPA=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXMCC) THEN
            LXNEBPA=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXLCC) THEN
            LXNEBPA=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXX2T) THEN
            LXCLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXN2T) THEN
            LXCLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXC  ) THEN
            LXNEB=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXCVU) THEN
            LXTRC=.TRUE.
            IUCV=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXCVV) THEN
            LXTRC=.TRUE.
            IVCV=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXCVQ) THEN
            LXTRC=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXCVS) THEN
            LXTRC=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXTUU) THEN
            LXTRT=.TRUE.
            IUTU=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXTUV) THEN
            LXTRT=.TRUE.
            IVTU=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXTUQ) THEN
            LXTRT=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXTUS) THEN
            LXTRT=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXGDU) THEN
            LXTRD=.TRUE.
            IUGW=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXGDV) THEN
            LXTRD=.TRUE.
            IVGW=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXLSP) THEN
            LXPLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXCP ) THEN
            LXPLC=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXLSS) THEN
            LXPLS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXCSF) THEN
            LXPLC=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXSSR) THEN
            LXR=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXSTR) THEN
            LXR=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXTSR) THEN
            LXR=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXTTR) THEN
            LXR=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXUBL) THEN
            LXBAS=.TRUE.
            IUBL=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXVBL) THEN
            LXBAS=.TRUE.
            IVBL=1
          ELSEIF (CFPXFU(JFLD).EQ.CNXTBL) THEN
            LXBAS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXQBL) THEN
            LXBAS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXGBL) THEN
            LXBAS=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXST ) THEN
            LXSF=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXDT ) THEN
            LXSF=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXSW ) THEN
            LXRES=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXDW ) THEN
            LXRES=.TRUE.
          ELSEIF (CFPXFU(JFLD).EQ.CNXSNS) THEN
            LXRES=.TRUE.
          ELSE
            CLMARK=CFPXFU(JFLD)//' NOT FOUND '
            WRITE(NULERR,*) CLMARK
          ENDIF
        ENDDO
        IF ((IU10.NE.IV10).OR.
     &   (IUTU.NE.IVTU).OR.
     &   (IUBL.NE.IVBL).OR.
     &   (IUGW.NE.IVGW).OR.
     &   (IUCV.NE.IVCV)) THEN
          CALL ABOR1
     &     ('U AND V COMPONENTS ARE BOTH NECESSARY !')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SUXFUFP
