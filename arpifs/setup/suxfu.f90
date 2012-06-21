      SUBROUTINE SUXFU(KULOUT)


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULNAM
      USE YOMXFU   , ONLY : JPFUXT   ,NXFUTS   ,NFRXFU   ,NFDXFU   ,
     &            LXFU     ,LREAXFU  ,LXTRD    ,LXTRC    ,LXTRT    ,
     &            LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,LXNEBTT  ,
     &            LXNEBPA  ,LXSF     ,LXRES    ,LXCLS    ,LXBAS    ,
     &            LXSOIL   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,LTXPLC   ,
     &            LTXPLS   ,LTXR     ,LTXNEB
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV
      USE PTRXFU   , ONLY : MXTRDU   ,MXTRDV   ,MXTRCU   ,MXTRCV   ,
     &            MXDICQ   ,MXDICS   ,MXTRTU   ,MXTRTV   ,MXDITQ   ,
     &            MXDITS   ,MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN   ,
     &            MXRSO    ,MXRTH    ,MXNEB    ,MXNEBT   ,MXTS     ,
     &            MXTP     ,MXWS     ,MXWP     ,MXSNS    ,MXUCLS   ,
     &            MXVCLS   ,MXTCLS   ,MXQCLS   ,MXRHCLS  ,MXPHIFB  ,
     &            MXUB     ,MXVB     ,MXTB     ,MXQB     ,MXTN     ,
     &            MXTX     ,MXNBCON  ,MXNBHAU  ,MXNBMOY  ,MXNBBAS  ,
     &            MXFONTE  ,MXFCHSP  ,MXFLWSP  ,MXFEVL   ,MXRUISP  ,
     &            MXRUISS  ,MXFEVV   ,MXFTR    ,MXRUISL
      USE YOMCT0   , ONLY : LFPOS
      USE YOMCT0B  , ONLY : LECMWF

#ifdef doc

!**** *SUXFU  * - ROUTINE TO INITIALIZE THE CONTROL OF INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMXFU AND INITIALIZE POINTERS

!**   INTERFACE.
!     ----------
!        *CALL* *SUXFU(KULOUT)*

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
!        O.CLARY 06/92

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 06/92
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by R. EL Khatib : 93-08-19 PBL temperature extrema
!        Modified by R. El Khatib : 93-09-09 Partial cloudiness
!        Modified by R. El Khatib : 94-03-03 (LREAXFU)
!        Modified by R. El Khatib : 94-06-16 (Modify default values for Full-POS
!        Modified by  EB and DG   : 94-10-07 (surface fluxes)
!-----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
#include "namxfu.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

      LXFU = .FALSE.
      LREAXFU= .FALSE.
      LXTRD  = .FALSE.
      LTXTRD = .FALSE.
      LXTRC  = .FALSE.
      LTXTRC = .FALSE.
      LXTRT  = .FALSE.
      LTXTRT = .FALSE.
      LXPLC  = .FALSE.
      LTXPLC = .FALSE.
      LXPLS  = .FALSE.
      LTXPLS = .FALSE.
      LXR    = .FALSE.
      LTXR   = .FALSE.
      LXNEB   = .FALSE.
      LTXNEB  = .FALSE.
      LXNEBTT = .FALSE.
      LXNEBPA = .FALSE.
      LXSF    = .FALSE.
      LXRES   = .FALSE.
      LXCLS   = .FALSE.
      LXBAS   = .FALSE.
      LXSOIL  = .FALSE.
      DO J=0,JPFUXT
        NXFUTS(J)=0
      ENDDO
      NFRXFU   =20

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
        NFRXFU=999999
        NXFUTS(0)=1
        NXFUTS(1)=1
      ENDIF

!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMXFU')
      READ(NULNAM,NAMXFU)

      IF (LFPOS) CALL SUXFUFP

      LXTRD  =LXTRD  .AND.LXFU
      LXTRC  =LXTRC  .AND.LXFU
      LXTRT  =LXTRT  .AND.LXFU
      LXPLC  =LXPLC  .AND.LXFU
      LXPLS  =LXPLS  .AND.LXFU
      LXR    =LXR    .AND.LXFU
      LXNEB  =LXNEB  .AND.LXFU
      LXNEBTT=LXNEBTT.AND.LXFU
      LXNEBPA=LXNEBPA.AND.LXFU
      LXSF   =LXSF   .AND.LXFU
      LXRES  =LXRES  .AND.LXFU
      LXCLS  =LXCLS  .AND.LXFU
      LXBAS  =LXBAS  .AND.LXFU
      LXSOIL =LXSOIL .AND.LXFU
      IF (.NOT.(LXTRD.OR.LXTRC.OR.LXTRT.OR.LXPLC.OR.LXPLS.OR.LXR.OR.
     &          LXNEB.OR.LXNEBTT.OR.LXNEBPA.OR.LXSF.OR.LXRES.OR.
     &          LXCLS.OR.LXBAS.OR.LXSOIL)) LXFU=.FALSE.

      INDEF=-9999
!JL
!JL   Version Fortran 77 (obsolete)
!JL   IPT=0
!JL   ILEPT=NPROMA*(NFLEVG+1)
!JL   ILEPQ=NPROMA*(NFLEVG  )
!JL   ILEP=NPROMA
!JL   ILEP2=NPROMA*2
!JL
!JL   Version Fortran 77 (obsolete)
      IPT=1
      ILEPT=NFLEVG+1
      ILEPQ=NFLEVG
      ILEP=1
      ILEP2=2
!JL
      IF(LXTRD)THEN
        IF(LTXTRD)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MXTRDU=IPT
        MXTRDV=IPT+ILEN
        IPT=IPT+2*ILEN
      ELSE
        MXTRDU=INDEF
        MXTRDV=INDEF
      ENDIF
      IF(LXTRC)THEN
        IF(LTXTRC)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MXTRCU=IPT
        MXTRCV=IPT+1*ILEN
        MXDICQ=IPT+2*ILEN
        MXDICS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MXTRCU=INDEF
        MXTRCV=INDEF
        MXDICQ=INDEF
        MXDICS=INDEF
      ENDIF
      IF(LXTRT)THEN
        IF(LTXTRT)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MXTRTU=IPT
        MXTRTV=IPT+1*ILEN
        MXDITQ=IPT+2*ILEN
        MXDITS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MXTRTU=INDEF
        MXTRTV=INDEF
        MXDITQ=INDEF
        MXDITS=INDEF
      ENDIF
      IF(LXPLC)THEN
        IF(LTXPLC)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MXPLCL=IPT
        IF(LNEIGE) THEN
          MXPLCN=IPT+1*ILEN
          IPT=IPT+2*ILEN
        ELSE
          MXPLCN=INDEF
          IPT=IPT+1*ILEN
        ENDIF
      ELSE
        MXPLCL=INDEF
        MXPLCN=INDEF
      ENDIF
      IF(LXPLS)THEN
        IF(LTXPLS)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP
        ENDIF
        MXPLSL=IPT
        IF(LNEIGE) THEN
          MXPLSN=IPT+1*ILEN
          IPT=IPT+2*ILEN
        ELSE
          MXPLSN=INDEF
          IPT=IPT+1*ILEN
        ENDIF
      ELSE
        MXPLSL=INDEF
        MXPLSN=INDEF
      ENDIF
      IF(LXR)THEN
        IF(LTXR)THEN
          ILEN=ILEPT
        ELSE
          ILEN=ILEP2
        ENDIF
        MXRSO=IPT
        MXRTH=IPT+1*ILEN
        IPT=IPT+2*ILEN
      ELSE
        MXRSO=INDEF
        MXRTH=INDEF
      ENDIF
      IF(LXNEB)THEN
        IF(LTXNEB)THEN
          ILEN=ILEPQ
        ELSE
          ILEN=ILEP
        ENDIF
        MXNEB=IPT
        IPT=IPT+1*ILEN
      ELSE
        MXNEB=INDEF
      ENDIF
      IF(LXNEBTT)THEN
        ILEN=ILEP
        MXNEBT=IPT
        IPT=IPT+1*ILEN
      ELSE
        MXNEBT=INDEF
      ENDIF
      IF(LXSF)THEN
        ILEN=ILEP
        MXTS=IPT
        IPT=IPT+ILEN
        MXTP=IPT
        IPT=IPT+ILEN
      ELSE
        MXTS=INDEF
        MXTP=INDEF
      ENDIF
      IF(LXRES)THEN
        ILEN=ILEP
        MXWS=IPT
        IPT=IPT+ILEN
        MXWP=IPT
        IPT=IPT+ILEN
        MXSNS=IPT
        IPT=IPT+ILEN
      ELSE
        MXWS=INDEF
        MXWP=INDEF
        MXSNS=INDEF
      ENDIF
      IF(LXCLS)THEN
        ILEN=ILEP
        MXUCLS=IPT
        IPT=IPT+ILEN
        MXVCLS=IPT
        IPT=IPT+ILEN
        MXTCLS=IPT
        IPT=IPT+ILEN
        MXQCLS=IPT
        IPT=IPT+ILEN
        MXRHCLS=IPT
        IPT=IPT+ILEN
        MXTN=IPT
        IPT=IPT+ILEN
        MXTX=IPT
        IPT=IPT+ILEN
      ELSE
        MXUCLS=INDEF
        MXVCLS=INDEF
        MXTCLS=INDEF
        MXQCLS=INDEF
        MXRHCLS=INDEF
        MXTN=INDEF
        MXTX=INDEF
      ENDIF
      IF(LXBAS)THEN
        ILEN=ILEP
        MXPHIFB=IPT
        IPT=IPT+ILEN
        MXUB   =IPT
        IPT=IPT+ILEN
        MXVB   =IPT
        IPT=IPT+ILEN
        MXTB   =IPT
        IPT=IPT+ILEN
        MXQB   =IPT
        IPT=IPT+ILEN
      ELSE
        MXPHIFB=INDEF
        MXUB   =INDEF
        MXVB   =INDEF
        MXTB   =INDEF
        MXQB   =INDEF
      ENDIF
      IF(LXNEBPA) THEN
        ILEN=ILEP
        MXNBCON=IPT
        MXNBHAU=IPT+1*ILEN
        MXNBMOY=IPT+2*ILEN
        MXNBBAS=IPT+3*ILEN
        IPT=IPT+4*ILEN
      ELSE
        MXNBCON=INDEF
        MXNBHAU=INDEF
        MXNBMOY=INDEF
        MXNBBAS=INDEF
      ENDIF
      IF(LXSOIL)THEN
        ILEN=ILEP
        MXFONTE=IPT
        IPT=IPT+ILEN
        MXFCHSP=IPT
        IPT=IPT+ILEN
        MXFLWSP=IPT
        IPT=IPT+ILEN
        MXFEVL = IPT
        IPT=IPT+ILEN
        MXRUISP=IPT
        IPT=IPT+ILEN
        MXRUISS=IPT
        IPT=IPT+ILEN
      ELSE
        MXFONTE=INDEF
        MXFCHSP=INDEF
        MXFLWSP=INDEF
        MXFEVL =INDEF
        MXRUISP=INDEF
        MXRUISS=INDEF
      ENDIF
      IF (LXSOIL.AND.LSOLV) THEN
        MXFEVV =IPT
        IPT=IPT+ILEN
        MXFTR  =IPT
        IPT=IPT+ILEN
        MXRUISL=IPT
        IPT=IPT+ILEN
      ELSE
        MXFEVV =INDEF
        MXFTR  =INDEF
        MXRUISL=INDEF
      ENDIF
!JL
!JL   Version Fortran 77 (Obsete)
!JL   NFDXFU=IPT/NPROMA
!JL
!JL   Version FOrtran 90
      NFDXFU=IPT-1

!      -----------------------------------------------------------

!*       3.    PRINT FINAL VALUES.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMXFU '')')
      WRITE(UNIT=KULOUT,FMT='('' LXFU = '',L2,'' LREAXFU = '',L2)')
     & LXFU, LREAXFU
      IF (LXFU.OR.LREAXFU) THEN
        WRITE(UNIT=KULOUT,FMT='('' LXTRD  = '',L2
     &   ,'' LXTRC  = '',L2,'' LXTRT  = '',L2,'' LXPLC  = '',L2
     &   ,'' LXPLS  = '',L2,'' LXR    = '',L2,'' LXNEB  = '',L2
     &   ,'' LXNEBTT= '',L2,'' LXSF   = '',L2,'' LXCLS  = '',L2
     &   ,'' LXNEBPA= '',L2,'' LXSOIL = '',L2
     &   )')
     &   LXTRD,LXTRC,LXTRT,LXPLC,LXPLS,LXR,LXNEB
     &   ,LXNEBTT,LXSF,LXCLS,LXNEBPA,LXSOIL
        WRITE(UNIT=KULOUT,FMT='('' LTXTRD  = '',L2
     &   ,'' LTXTRC  = '',L2,'' LTXTRT  = '',L2,'' LTXPLC  = '',L2
     &   ,'' LTXPLS  = '',L2,'' LTXR    = '',L2,'' LTXNEB  = '',L2
     &   ,'' LXBAS   = '',L2,'' LXRES   = '',L2
     &   )')
     &   LTXTRD,LTXTRC,LTXTRT,LTXPLC,LTXPLS,LTXR,LTXNEB,LXBAS,LXRES
        WRITE(UNIT=KULOUT,FMT='('' NFRXFU = '',I6)')
     &   NFRXFU
        WRITE(UNIT=KULOUT,FMT='('' NXFUTS = '',40(1X,I1,1X))')NXFUTS
        WRITE(KULOUT,'('' MXTRDU= '',I6,'' MXTRDV= '',I6,'' MXTRCU ='',
     &   I6,'' MXTRCV = '',I6)') MXTRDU,MXTRDV,MXTRCU,MXTRCV
        WRITE(KULOUT,'('' MXDICQ= '',I6,'' MXDICS= '',I6,'' MXTRTU ='',
     &   I6,'' MXTRTV = '',I6)') MXDICQ,MXDICS,MXTRTU,MXTRTV
        WRITE(KULOUT,'('' MXDITQ= '',I6,'' MXDITS= '',I6,'' MXPLCL= '',
     &   I6,'' MXPLCN = '',I6)') MXDITQ,MXDITS,MXPLCL,MXPLCN
        WRITE(KULOUT,'('' MXPLSL= '',I6,'' MXPLSN= '',I6,'' MXRSO = '',
     &   I6,'' MXRTH  = '',I6)') MXPLSL,MXPLSN,MXRSO ,MXRTH
        WRITE(KULOUT,'('' MXNEB = '',I6,'' MXNEBT= '',I6,'' MXTS  = '',
     &   I6,'' MXTP   = '',I6)') MXNEB ,MXNEBT,MXTS  ,MXTP
        WRITE(KULOUT,'('' MXWS  = '',I6,'' MXSNS = '',I6,'' MXUCLS= '',
     &   I6,'' MXVCLS = '',I6)') MXWS  ,MXSNS ,MXUCLS,MXVCLS
        WRITE(KULOUT,'('' MXTCLS= '',I6,'' MXQCLS= '',I6,'' MXRHCLS='',
     &   I6)') MXTCLS,MXQCLS,MXRHCLS
        WRITE(KULOUT,'('' MXTN= '',I6,'' MXTX= '',I6,'' MXPHIFB='',
     &   I6)') MXTN,MXTX,MXPHIFB
        WRITE(KULOUT,'('' MXUB  = '',I6,'' MXVB  = '',I6,'' MXTB  = '',
     &   I6,'' MXQB   = '',I6)') MXUB  ,MXVB  ,MXTB  ,MXQB
        WRITE(KULOUT,'('' MXNBCON= '',I6,'' MXNBHAU= '',I6,'' 
     &   MXNBMOY='',
     &   I6,'' MXNBBAS= '',I6)') MXNBCON,MXNBHAU,MXNBMOY,MXNBBAS
        WRITE(KULOUT,'('' MXFONTE= '',I6,'' MXFCHSP= '',I6,'' 
     &   MXFLWSP='',
     &   I6,'' MXFEVL = '',I6,'' MXRUISP= '',I6,'' MXRUISS= '',I6,/,
     &   '' MXFEVV = '',I6,'' MXFTR  ='',I6,'' MXRUISL= '',I6)')
     &   MXFONTE,MXFCHSP,MXFLWSP,MXFEVL,MXRUISP,MXRUISS,
     &   MXFEVV,MXFTR,MXRUISL
        WRITE(KULOUT,'('' NFDXFU ='',I6)') NFDXFU
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUXFU
