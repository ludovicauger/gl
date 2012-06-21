      SUBROUTINE SUCFU(KULOUT)

!**** *SUCFU  * - ROUTINE TO INITIALIZE THE CONTROL OF CUMULATED FLUXES

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMCFU AND 
!        INITIALIZE POINTERS

!**   INTERFACE.
!     ----------
!        *CALL* *SUCFU(KULOUT)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMCFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-05-23
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled 
!                                   by LECMWF
!        Modified: 93-03-29 by C. Dreveton (liquid and solid humidity)
!        Modified: 93-08-18 by R. El Khatib (partial cloudiness)
!        Modified: 94-03-03 by R. El Khatib (LREACFU)
!        Modified BY E. BAZILE   11/02/94 (Surface Fluxes)
!        Modified: 94-06-16 by R. El Khatib (Modify default values for 
!                  Full-POS)
!        Modified: 95-04 by Ph. Dandin - FMR scheme with MF physics.
!        Modified: 97-05 by M. Deque   - frozen FMR
!        Modified: 97-08 by D. Giard - case LFSOIL and LSOLV
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCFU   , ONLY : JPFUST   ,NCFUTS   ,NFRRC    ,NFRCFU   ,
     &            NFDCFU   ,LCUMFU   ,LREACFU  ,LSTRD    ,LSTRC    ,
     &            LSTRT    ,LFPLC    ,LFPLS    ,LFR      ,LNEB     ,
     &            LAMIP    ,LRAYS    ,LNEBTT   ,LFSF     ,LFSOIL   ,
     &            LNEBPAR  ,LTSTRD   ,LTSTRC   ,LTSTRT   ,LTFPLC   ,
     &            LTFPLS   ,LTFR     ,LTNEB
      USE YOMPHY   , ONLY : LCONDWT  ,LNEIGE   ,LOZONE   ,LRAYFM   ,
     &            LRAYFM15 ,LSOLV
      USE PTRGFU   , ONLY : MSTRDU   ,MSTRDV   ,MSTRCU   ,MSTRCV   ,
     &            MFDICQ   ,MFDICS   ,MSTRTU   ,MSTRTV   ,MFDITQ   ,
     &            MFDITS   ,MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN   ,
     &            MFCCQL   ,MFCCQN   ,MFCSQL   ,MFCSQN   ,MFRSO    ,
     &            MFRTH    ,MFNEB    ,MWS      ,MSNS     ,MQTOT    ,
     &            MFNEBT   ,MOZONT   ,MSPRES   ,MFCL     ,MFCS     ,
     &            MFDISH   ,MFTOPH   ,MQICE    ,MQLI     ,MFRSOC   ,
     &            MFRTHC   ,MFRSOPS  ,MFRSOPT  ,MFRSODS  ,MFRTHDS  ,
     &            MFCLL    ,MFCLN    ,MFEVL    ,MFEVN    ,MFONTE   ,
     &            MFCHSP   ,MFEVV    ,MFLWSP   ,MFTR     ,MRUISL   ,
     &            MRUISP   ,MRUISS   ,MNEBCON  ,MNEBHAU  ,MNEBMOY  ,
     &            MNEBBAS
      USE YOMCT0   , ONLY : LFPOS
      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL (L)
#include "namcfu.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      LCUMFU = .FALSE.
      LREACFU= .FALSE.
      LSTRD  = .FALSE.
      LTSTRD = .FALSE.
      LSTRC  = .FALSE.
      LTSTRC = .FALSE.
      LSTRT  = .FALSE.
      LTSTRT = .FALSE.
      LFPLC  = .FALSE.
      LTFPLC = .FALSE.
      LFPLS  = .FALSE.
      LTFPLS = .FALSE.
      LFR    = .FALSE.
      LTFR   = .FALSE.
      LNEB   = .FALSE.
      LTNEB  = .FALSE.
      LNEBTT = .FALSE.
      LNEBPAR= .FALSE.
      LFSF   = .FALSE.
      LAMIP  = .FALSE.
      LRAYS  = .FALSE.
      LFSOIL = .FALSE.
      NFRRC  =0
      DO J=0,JPFUST
        NCFUTS(J)=0
      ENDDO
      NFRCFU   =20

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
        NFRCFU=9999999
        NCFUTS(0)=1
        NCFUTS(1)=1
      ENDIF

!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMCFU')
      READ(NULNAM,NAMCFU)

      IF (LFPOS) CALL SUCFUFP

      LSTRD  =LSTRD  .AND.LCUMFU
      LSTRC  =LSTRC  .AND.LCUMFU
      LSTRT  =LSTRT  .AND.LCUMFU
      LFPLC  =LFPLC  .AND.LCUMFU
      LFPLS  =LFPLS  .AND.LCUMFU
      LFR    =LFR    .AND.LCUMFU
      LNEB   =LNEB   .AND.LCUMFU
      LNEBTT =LNEBTT .AND.LCUMFU
      LNEBPAR=LNEBPAR.AND.LCUMFU
      LFSF   =LFSF   .AND.LCUMFU
      LFSOIL =LFSOIL .AND.LCUMFU
      LLRC   =(NFRRC.NE.0).AND.LCUMFU
      IF(LAMIP) THEN
        LSTRD=.TRUE.
        LSTRT=.TRUE.
        LFPLC=.TRUE.
        LFPLS=.TRUE.
        LFR  =.TRUE.
        LNEBTT=.TRUE.
      ENDIF
      IF (.NOT.(LSTRD.OR.LSTRC.OR.LSTRT.OR.LFPLC.OR.LFPLS.OR.LFR.OR.
     &          LNEB.OR.LNEBTT.OR.LNEBPAR.OR.LFSF.OR.LFSOIL.OR.LAMIP
     &          .OR.LLRC)) THEN
        LCUMFU=.FALSE.
      ENDIF 
      INDEF=-9999999
!JL
!JL   Version Fortran 77 (Obsolete)
!JL   IPT=0
!JL   ILEPT=NPROMA*(NFLEVG+1)
!JL   ILEPQ=NPROMA*(NFLEVG  )
!JL   ILEP=NPROMA
!JL   ILEP2=NPROMA*2
!JL
!JL   Version Fortran 90 
      IPT=1
      ILEPT=NFLEVG+1
      ILEPQ=NFLEVG
      ILEP=1
      ILEP2=2
      IF(LSTRD)THEN
        IF(LTSTRD)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MSTRDU=IPT
        MSTRDV=IPT+ILEN
        IPT=IPT+2*ILEN
      ELSE
        MSTRDU=INDEF
        MSTRDV=INDEF
      ENDIF
      IF(LSTRC)THEN
        IF(LTSTRC)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MSTRCU=IPT
        MSTRCV=IPT+1*ILEN
        MFDICQ=IPT+2*ILEN
        MFDICS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MSTRCU=INDEF
        MSTRCV=INDEF
        MFDICQ=INDEF
        MFDICS=INDEF
      ENDIF
      IF(LFSF.OR.LSTRT)THEN
        IF(LTSTRT)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MSTRTU=IPT
        MSTRTV=IPT+1*ILEN
        IPT=IPT+2*ILEN
      ELSE
        MSTRTU=INDEF
        MSTRTV=INDEF
      ENDIF
      IF(LSTRT)THEN
        IF(LTSTRT)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MFDITQ=IPT
        MFDITS=IPT+1*ILEN
        IPT=IPT+2*ILEN
      ELSE
        MFDITQ=INDEF
        MFDITS=INDEF
      ENDIF
      IF(LFPLC)THEN
        IF(LTFPLC)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MFPLCL=IPT
        IPT=IPT+ILEN
        IF(.NOT.LCONDWT) THEN
          MFCCQL=INDEF
        ELSE
          MFCCQL=IPT
          IPT=IPT+ILEN
        ENDIF
        IF(LNEIGE) THEN
          MFPLCN=IPT
          IPT=IPT+ILEN
          IF(.NOT.LCONDWT) THEN
            MFCCQN=INDEF
          ELSE
            MFCCQN=IPT
            IPT=IPT+ILEN
          ENDIF
        ELSE
          MFPLCN=INDEF
          MFCCQN=INDEF
        ENDIF
      ELSE
        MFPLCL=INDEF
        MFPLCN=INDEF
        MFCCQL=INDEF
        MFCCQN=INDEF
      ENDIF
      IF(LFPLS)THEN
        IF(LTFPLS)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MFPLSL=IPT
        IPT=IPT+ILEN
        IF(.NOT.LCONDWT) THEN
          MFCSQL=INDEF
        ELSE
          MFCSQL=IPT
          IPT=IPT+ILEN
        ENDIF
        IF(LNEIGE) THEN
          MFPLSN=IPT
          IPT=IPT+ILEN
          IF(.NOT.LCONDWT) THEN
            MFCSQN=INDEF
          ELSE
            MFCSQN=IPT
            IPT=IPT+ILEN
          ENDIF
        ELSE
          MFPLSN=INDEF
          MFCSQN=INDEF
        ENDIF
      ELSE
        MFPLSL=INDEF
        MFPLSN=INDEF
        MFCSQL=INDEF
        MFCSQN=INDEF
      ENDIF
      IF(LFR)THEN
        IF(LTFR)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP2
        ENDIF
        MFRSO=IPT
        MFRTH=IPT+1*ILEN
        IPT=IPT+2*ILEN
      ELSE
        MFRSO=INDEF
        MFRTH=INDEF
      ENDIF
      IF(LNEB)THEN
        IF(LTNEB)THEN
          ILEN=ILEPQ
        ELSE
          ILEN=ILEP
        ENDIF
        MFNEB=IPT
        IPT=IPT+1*ILEN
      ELSE
        MFNEB=INDEF
      ENDIF
      IF(LNEBTT)THEN
        ILEN=ILEP
        MFNEBT=IPT
        IPT=IPT+1*ILEN
      ELSE
        MFNEBT=INDEF
      ENDIF
      IF(LFSF)THEN
        ILEN=ILEP
        MFCLL=IPT
        IPT=IPT+ILEN
        MFCLN=IPT
        IPT=IPT+ILEN
        MFEVL=IPT
        IPT=IPT+ILEN
        MFEVN=IPT
        IPT=IPT+ILEN
      ELSE
        MFCLL=INDEF
        MFCLN=INDEF
        MFEVL=INDEF
        MFEVN=INDEF
      ENDIF
      IF(LFSOIL)THEN
        ILEN=ILEP
        MFONTE=IPT
        IPT=IPT+ILEN
        MFCHSP=IPT
        IPT=IPT+ILEN
        MFLWSP=IPT
        IPT=IPT+ILEN
        MRUISS=IPT
        IPT=IPT+ILEN
        MRUISP=IPT
        IPT=IPT+ILEN
      ELSE
        MFONTE=INDEF
        MFCHSP=INDEF
        MFLWSP=INDEF
        MRUISS=INDEF
        MRUISP=INDEF
      ENDIF
      IF(LFSOIL.AND.LSOLV) THEN
        ILEN=ILEP
        MFEVV =IPT
        IPT=IPT+ILEN
        MFTR  =IPT
        IPT=IPT+ILEN
        MRUISL=IPT
        IPT=IPT+ILEN
      ELSE
        MFEVV =INDEF
        MFTR  =INDEF
        MRUISL=INDEF
      ENDIF
      IF(LFSF.OR.LAMIP)THEN
        ILEN=ILEP
        MFCS=IPT
        IPT=IPT+ILEN
      ELSE
        MFCS=INDEF
      ENDIF
      IF(LAMIP) THEN
        ILEN=ILEP
        MWS   =IPT
        IPT   =IPT+ILEN
        MSNS  =IPT
        IPT   =IPT+ILEN
        MQTOT =IPT
        IPT   =IPT+ILEN
        IF(LOZONE) THEN
          MOZONT=IPT
          IPT   =IPT+ILEN
        ELSE
          MOZONT=INDEF
        ENDIF
        MSPRES=IPT
        IPT   =IPT+ILEN
        MFCL  =IPT
        IPT   =IPT+ILEN
        MFDISH=IPT
        IPT   =IPT+ILEN
        MFTOPH=IPT
        IPT   =IPT+ILEN
        MQICE =IPT
        IPT   =IPT+ILEN
        MQLI  =IPT
        IPT   =IPT+ILEN
      ELSE
        MWS   =INDEF
        MSNS  =INDEF
        MQTOT =INDEF
        MOZONT=INDEF
        MSPRES=INDEF
        MFCL  =INDEF
        MFDISH=INDEF
        MFTOPH=INDEF
        MQICE =INDEF
        MQLI  =INDEF
      ENDIF
      IF(NFRRC.NE.0) THEN
        ILEN=ILEP2
        MFRSOC=IPT
        MFRTHC=IPT+1*ILEN
        IPT=IPT+2*ILEN
      ELSE
        MFRSOC=INDEF
        MFRTHC=INDEF
      ENDIF
      IF(LRAYS) THEN
        ILEN=ILEP
        MFRSOPS=IPT
        MFRSOPT=IPT+1*ILEN
        MFRSODS=IPT+2*ILEN
        MFRTHDS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MFRSOPS=INDEF
        MFRSOPT=INDEF
        MFRSODS=INDEF
        MFRTHDS=INDEF
      ENDIF
      IF(LNEBPAR) THEN
        ILEN=ILEP
        MNEBCON=IPT
        MNEBHAU=IPT+1*ILEN
        MNEBMOY=IPT+2*ILEN
        MNEBBAS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MNEBCON=INDEF
        MNEBHAU=INDEF
        MNEBMOY=INDEF
        MNEBBAS=INDEF
      ENDIF
!JL    Version Fortran 77 (Obsolete)
!JL   NFDCFU=IPT/NPROMA
!JL
!JL    Version Fortran 90
      NFDCFU=IPT-1

!      -----------------------------------------------------------

!*       3.    PRINT FINAL VALUES.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCFU '')')
      WRITE(UNIT=KULOUT,FMT='('' LCUMFU = '',L2,'' LREACFU = '',L2)')
     & LCUMFU, LREACFU
      WRITE(UNIT=KULOUT,FMT='('' LSTRD  = '',L2
     &     ,'' LSTRC  = '',L2,'' LSTRT  = '',L2,'' LFPLC  = '',L2
     &     ,'' LFPLS  = '',L2
     &     )')
     & LSTRD,LSTRC,LSTRT,LFPLC,LFPLS
      WRITE(UNIT=KULOUT,FMT='(
     &      '' LFR    = '',L2,'' LNEB   = '',L2,'' LFSOIL = '',L2
     &     ,'' LNEBTT = '',L2,'' LFSF   = '',L2,'' LNEBPAR= '',L2
     &     )')
     & LFR,LNEB,LFSOIL,LNEBTT,LFSF,LNEBPAR
      WRITE(UNIT=KULOUT,FMT='('' LTSTRD  = '',L2
     &     ,'' LTSTRC  = '',L2,'' LTSTRT  = '',L2,'' LTFPLC  = '',L2
     &     ,'' LTFPLS  = '',L2,'' LTFR    = '',L2,'' LTNEB   = '',L2
     &     )')
     & LTSTRD,LTSTRC,LTSTRT,LTFPLC,LTFPLS,LTFR,LTNEB
      WRITE(UNIT=KULOUT,FMT='('' LAMIP = '',L2,'' LRAYS = '',L2
     &      ,'' NFRRC = '',I8)')LAMIP,LRAYS,NFRRC
      IF(LRAYFM.OR.LRAYFM15) THEN
        WRITE(UNIT=KULOUT,FMT='('' NFRRC MAY BE MODIFIED BELOW!!!'')')
      ENDIF
      WRITE(UNIT=KULOUT,FMT='('' NFRCFU = '',I6)')
     & NFRCFU
      WRITE(UNIT=KULOUT,FMT='('' NCFUTS = '',40(1X,I1,1X))')NCFUTS
      WRITE(UNIT=KULOUT,FMT='('' NFDCFU = '',I6)') NFDCFU

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCFU
