SUBROUTINE AIREPIN(KAIRP,&
                  &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
                  &LDMESAGE,LDTAKEN)

!**** SUBROUTINE AIREPIN - PROCESS INPUT AIREP

!        D. VASILJEVIC     ECMWF     13/12/00 (original 04/07/94)

!     PURPOSE
!     -------

!        PROCESS INPUT AIREP

!**   INTERFACE
!     ---------

!        CALL AIREPIN(KAIRP,
!                     KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,
!                     LDMESAGE,LDTAKEN)
!     WHERE:
!            KAIRP   = REPORT POINTER
!            KOBTYP  = OBS. TYPE
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPE SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            LDMESAGE= OUTPUT MESSAGE SWITCH  
!            LDTAKEN = REPORT TAKEN ("ODB" REPORT UPDATED) SWITCH  

!        AIREPIN IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        PRLMCHK  - PRELIMINARY CHECKS
!        GETSETE  - GET/SET BODY ENTRY
!        ERRSTAT  - OBS. ERROR
!        AIREPBE  - UPDATE AIREP BODY ENTRY
!        PPVAFL   - PRESSURE/VARIABLE FLAG RESET
!        OBINSTP  - INTSTRUMENT TYPE
!        OBSCHAR  - OBS. CHARACTERISTICS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDB
USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,&
            &         RMDB     ,RUPMLIM  ,RDWMLIM  ,EPSBUFR
USE YOMCST   , ONLY : RTT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMCOD , ONLY : NPRESVC  ,NHEIGVC
USE YOMMKODB , ONLY : LERRPERS ,NMKCMVSE ,NTBMAR   ,NTFMAR   ,LTOTREM
USE YOMLIM   , ONLY : RLAT20   ,RP700    ,RP250
USE YOETHF   , ONLY : RTICE    ,RTWAT    ,R2ES     ,R3IES    ,&
            &         R3LES    ,R4IES    ,R4LES
USE YOMLUN   , ONLY : NULOUT   ,NULERR


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KAIRP

!     DUMMY LOGICAL SCALARS
LOGICAL LDMESAGE
LOGICAL LDTAKEN

!-----------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOBDATE, IOBTIME, &
             &IVNM, JDDFF, &
             &ISTID, INSTYP, ISCHAN, ISINS, ISDPT, IOBCHAR, IREPST
       
INTEGER_M :: IDD, &
             &IDDSTAT, IDDEVEN1, IDDEVEN2, IDDRDBFL, IDDANFLG, &
             &IDDPFLG, IDDFLG
INTEGER_M :: IFF, &
             &IFFSTAT, IFFEVEN1, IFFEVEN2, IFFRDBFL, IFFANFLG, &
             &IFFPFLG, IFFFLG
INTEGER_M :: IU, JU, &
             &IUUSTAT, IUUEVEN1, IUUEVEN2, IUURDBFL, IUUANFLG, &
             &IUUPFLG, IUUFLG
INTEGER_M :: IV, JV, &
             &IVVSTAT, IVVEVEN1, IVVEVEN2, IVVRDBFL, IVVANFLG, &
             &IVVPFLG, IVVFLG
INTEGER_M :: ITEMP, JT, &
             &ITTSTAT, ITTEVEN1, ITTEVEN2, ITTRDBFL, ITTANFLG, &
             &ITTPFLG, ITTFLG
INTEGER_M :: IAUX, JALL, &
             &IAUSTAT, IAUEVEN1, IAUEVEN2, IAURDBFL, IAUANFLG, &
             &IAUPFLG, IAUFLG  , IAUVERCO


!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFAIL, LLREMOVE

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLSTID

!     LOCAL REAL SCALARS
REAL_B :: PDD, PFF, PCONF, PTARG, &
          &ZLAT, ZLON, &
          &ZTIMDIF, &
          &ZWEIGHT, ZHT
REAL_B :: ZDDPRES, ZDDPRL, ZDIR, &
          &ZDDPERR, ZDDOERR, ZDDFERR, ZDDRERR, &
          &ZDDFGER, ZDDFGCC1, ZDDFGCC2, &
          &ZDDFGDEP, ZDDANDEP
REAL_B :: ZFFPRES, ZFFPRL, ZSPD, &
          &ZFFPERR, ZFFOERR, ZFFFERR, ZFFRERR, &
          &ZFFFGER, ZFFFGCC1, ZFFFGCC2, &
          &ZFFFGDEP, ZFFANDEP
REAL_B :: ZUUPRES, ZUUPRL, ZU, &
          &ZUUOERR, ZUUPERR, ZUUFERR, ZUURERR, &
          &ZUUFGER, ZUUFGCC1, ZUUFGCC2, &
          &ZUUFGDEP, ZUUANDEP
REAL_B :: ZVVPRES, ZVVPRL, ZV, &
          &ZVVOERR, ZVVPERR, ZVVFERR, ZVVRERR, &
          &ZVVFGER, ZVVFGCC1, ZVVFGCC2, &
          &ZVVFGDEP, ZVVANDEP
REAL_B :: ZTTPRES, ZTTPRL, ZT   , &
          &ZTTOERR, ZTTPERR, ZTTFERR, ZTTRERR, &
          &ZTTFGER, ZTTFGCC1, ZTTFGCC2, &
          &ZTTFGDEP, ZTTANDEP
REAL_B :: ZAU, ZAUPRES, ZAUPRL, &
          &ZAUPERR, ZAUOERR, ZAUFERR, ZAURERR, &
          &ZAUFGER, ZAUFGCC1, ZAUFGCC2, &
          &ZAUFGDEP, ZAUANDEP


INTEGER_M :: iev1D(32), iev2D(32), iev1R(32), iev2R(32)
INTEGER_M :: IDATE, ITIME, IREV1, IREV2, IRSTA, iactR, ipasR, irejR, iblkR
INTEGER_M :: ieno, ivno, ivco, idsta, idev1, idev2, iflg, idRDB
INTEGER_M :: iactD, ipasD, irejD, iblkD, JB, JEV

REAL_B :: zval, zp, zprl, zomf, zfge, zpe, zoe, zre, zfe, zf1, zf2

!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun_ifs.h"
#include "openmp_obs.h"
!*

!        1.             PRESET
!                       ------


!*          1.1         GET OBS. PARAMETERS FROM "HEADER"

ZLAT   = ROBHDR(KAIRP,MDBLAT) * RDEGREES
ZLON   = ROBHDR(KAIRP,MDBLON) * RDEGREES
IOBDATE= MOBHDR(KAIRP,MDBDAT)
IOBTIME= MOBHDR(KAIRP,MDBETM)
IOBCHAR= MOBHDR(KAIRP,MDBOCH)
CLSTID = TRANSFER(ROBHDR(KAIRP,MDBSID), CLSTID)
ISTID  = 0
!READ(CLSTID(1:8),'(A8)') ISTID
IREPST = MOBHDR(KAIRP,MDBRST)

!*
!-----------------------------------------------------------------------

!        2.             GENERAL OBSERVATION INFO.
!                       -------------------------


!*          2.1         DEFINE INSTRUMENT TYPE

INSTYP  = 0
ISCHAN  = NMDI
ISINS   = NMDI
ISDPT   = NMDI
CALL OBINSTP(ZLAT,ZLON,ISTID,&
            &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
            &ISCHAN,ISINS,ISDPT,&
            &INSTYP)

!*          2.2         SET INSTRUMENT TYPE INTO OBSERVATION
!                       CHARACTERISTICS

CALL OBSCHAR('INST TYP',KOBTYP,KCDTYP,ZLAT,ZLON,IOBCHAR,INSTYP)
MOBHDR(KAIRP,MDBOCH) = IOBCHAR

!*
!-----------------------------------------------------------------------

!        3.             PRELIMINARY CHECKS
!                       ------------------


!*          3.1         REPORT PARAMETERS

LLFAIL   = .FALSE.
LLREMOVE = .FALSE.
CALL PRLMCHK(KOBTYP,KCDTYP,ZLAT,ZLON,IOBDATE,IOBTIME,IREPST,ZTIMDIF,&
            &LDMESAGE,LLFAIL,LLREMOVE)

!*          3.1.0       UPDATE REPORT STATUS

MOBHDR(KAIRP,MDBRST) = IREPST

!*          3.1.1       FAILED REPORT

IF(LLFAIL  ) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.1.2       REMOVED REPORT

IF(LLREMOVE) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.2         BODY PARAMETERS

ALL_DATA_LOOP: DO JALL = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1

!*          3.2.1       WE ACCEPT: T, DD, FF, U, V

  IF(MOBODY(JALL  ,MDBVNM) == NVNUMB(  8) .OR. &
    &MOBODY(JALL  ,MDBVNM) == NVNUMB( 48) .OR. &
    &MOBODY(JALL  ,MDBVNM) == NVNUMB( 49) .OR. &
    &MOBODY(JALL  ,MDBVNM) == NVNUMB(  1) .OR. &
    &MOBODY(JALL  ,MDBVNM) == NVNUMB(  2)       ) GO TO 322

!*          3.2.1.1     UNEXPECTED VARIBALE

  IAUX = JALL
  IVNM = MOBODY(IAUX  ,MDBVNM)
  WRITE(NULOUT,'('' AIREPIN; UNEXPECTED VARIBALE: '',I10)') IVNM
  LDMESAGE = .TRUE.


!*          3.2.1.1     SET/GET

  CALL GETSETE(IAUX ,&
              &ZAUPRES,ZAUPRL,ZAU ,&
              &ZAUFGER,ZAUFGCC1,ZAUFGCC2,&
              &ZAUPERR,ZAUOERR,ZAUFERR,ZAURERR,&
              &ZAUFGDEP,ZAUANDEP,&
              &IAUSTAT,IAUEVEN1,IAUEVEN2,IAURDBFL,IAUANFLG,&
              &IAUFLG,IAUPFLG)

  ZAUPRES = ROBODY(IAUX,MDBPPP)
  IAUVERCO= MOBODY(IAUX,MDBVCO)

!*          3.2.1.2     VARIABLE

  ZAU     = ROBODY(IAUX,MDBVAR)

!*          3.2.1.3     ERROR STATISTICS
 

!*          3.2.1.4     STATUS, EVENTS, FLAGS

  IAUSTAT = ICHSTAT_REJECT( IAUSTAT )

!*          3.2.1.5     DEPARTURES


!*          3.2.1.6     UPDATE BODY ENTRY

  CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
              &IAUX    ,&
              &IVNM    ,IAUVERCO,ZAUPRES ,ZAUPRL  ,ZAU     ,&
              &ZAUOERR ,ZAUPERR ,ZAUFERR ,ZAURERR ,&
              &ZAUFGER ,ZAUFGCC1,ZAUFGCC2,&
              &ZAUFGDEP,ZAUANDEP,&
              &IAUSTAT ,IAUEVEN1,IAUEVEN2,IAURDBFL,IAUANFLG  )

!*          3.2.2       CHECK IF BUFR MISSING IND. FOR:
!                       1. VERTICAL COORDINATE
!                       2. VARIABLE
!                       3. ?

  322 CONTINUE

!*          3.2.1.1     VERTICAL COORDINATE

  3211 CONTINUE
  IF(ROBODY(JALL  ,MDBPPP) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBPPP) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBPPP) <= RUPMLIM     )) GO TO 3212
    ROBODY(JALL ,MDBPPP ) = RMDI
  ENDIF

!*          3.2.1.2     VARIABLE

  3212 CONTINUE
  IF(ROBODY(JALL  ,MDBVAR) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBVAR) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBVAR) <= RUPMLIM     )) GO TO 3213
    ROBODY(JALL ,MDBVAR ) = RMDI
  ENDIF

!*          3.2.1.3     ERROR STATISTICS

  3213 CONTINUE
  ROBODY(JALL  ,MDBRER) = RMDI
  ROBODY(JALL  ,MDBPER) = RMDI
  ROBODY(JALL  ,MDBFGE) = RMDI
  ROBODY(JALL  ,MDBFOE) = RMDI
  ROBODY(JALL  ,MDBOER) = RMDI

!*          3.2.3       CLOSE ALL DATA LOOP

ENDDO ALL_DATA_LOOP

!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OUTPUT TO ODB)
!                       --------------------------------

ZWEIGHT = _ONE_


!*          4.1         LOOK FOR WIND DATA

ZDIR     = RMDI
ZSPD     = RMDI
DDFF_LOOP: DO JDDFF = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1

!*          4.2         WIND DIRECTION (DD)

  IF(MOBODY(JDDFF,MDBVNM) == NVNUMB( 48)) THEN
    IDD     = JDDFF
    IVNM    = NVNUMB( 48)

!*          4.2.0       SET/GET

    CALL GETSETE(IDD,&
                &ZDDPRES,ZDDPRL,ZDIR,&
                &ZDDFGER,ZDDFGCC1,ZDDFGCC2,&
                &ZDDPERR,ZDDOERR,ZDDFERR,ZDDRERR,&
                &ZDDFGDEP,ZDDANDEP,&
                &IDDSTAT,IDDEVEN1,IDDEVEN2,IDDRDBFL,IDDANFLG,&
                &IDDFLG,IDDPFLG)


!*          4.2.1       VERTICAL COORDINATE

    IF(ROBODY(IDD  ,MDBPPP) /= RMDI )       THEN
      IDDPFLG = IBITS(IDDRDBFL,NCMBPFBP+NCMBFLBP,NCMBFLOC)
      IF(MOBODY(IDD  ,MDBVCO) /= NPRESVC) THEN
        IF(MOBODY(IDD  ,MDBVCO) == NHEIGVC )       THEN
          ZHT    = ROBODY(IDD  ,MDBPPP)
          CALL Z2PICAO(ZHT,ZDDPRES)
          ZDDPRES = ZDDPRES*100._JPRB
        ELSE
          WRITE(NULOUT,'('' AIREPIN; UNKNOWN DD VERTICAL COORDINATE:'',I10)') &
               & MOBODY(IDD  ,MDBVCO)
          IDDSTAT = ICHSTAT_REJECT( IDDSTAT )
          GO TO 426
        ENDIF
      ELSE
        ZDDPRES = ROBODY(IDD  ,MDBPPP)
      ENDIF
    ELSE
      IDDSTAT = ICHSTAT_REJECT( IDDSTAT )
      GO TO 426
    ENDIF

!*          4.2.2       VARIABLE

    IF(ROBODY(IDD  ,MDBVAR) /= RMDI ) THEN
      ZDIR   = ROBODY(IDD  ,MDBVAR)
      IDDFLG = IBITS(IDDRDBFL,NCMBVFBP+NCMBFLBP,NCMBFLOC)
    ELSE
      IDDSTAT = ICHSTAT_REJECT( IDDSTAT )
    ENDIF

!*          4.2.3       ERROR STATISTICS


!*          4.2.4       STATUS, EVENTS, FLAGS

    IF(NMKCMVSE( 48,KCDSQNO,KOBSQNO) == 0)          THEN
      IDDSTAT = ICHSTAT_REJECT( IDDSTAT )
    ENDIF
    CALL PPVAFL(IDDPFLG,IDDFLG,IDDRDBFL)

!*          4.2.5       DEPARTURES


!*          4.2.6       UPDATE BODY ENTRY
    426 CONTINUE
    CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO,KCDSQNO,&
                &IDD     ,&
                &IVNM    ,NPRESVC ,ZDDPRES ,ZDDPRL  ,ZDIR    ,&
                &ZDDOERR ,ZDDPERR ,ZDDFERR ,ZDDRERR ,&
                &ZDDFGER ,ZDDFGCC1,ZDDFGCC2 ,&
                &ZDDFGDEP,ZDDANDEP,&
                &IDDSTAT ,IDDEVEN1,IDDEVEN2,IDDRDBFL,IDDANFLG  )

!*          4.3         WIND SPEED

  ELSE IF(MOBODY(JDDFF,MDBVNM) == NVNUMB( 49)) THEN
    IFF     = JDDFF
    IVNM    = NVNUMB( 49)

!*          4.3.0       SET/GET

    CALL GETSETE(IFF,&
                &ZFFPRES,ZFFPRL,ZSPD,&
                &ZFFFGER,ZFFFGCC1,ZFFFGCC2,&
                &ZFFPERR,ZFFOERR,ZFFFERR,ZFFRERR,&
                &ZFFFGDEP,ZFFANDEP,&
                &IFFSTAT,IFFEVEN1,IFFEVEN2,IFFRDBFL,IFFANFLG,&
                &IFFFLG,IFFPFLG)

!*          4.3.1       VERTICAL COORDINATE

    IF(ROBODY(IFF  ,MDBPPP) /= RMDI )       THEN
      IFFPFLG = IBITS(IFFRDBFL,NCMBPFBP+NCMBFLBP,NCMBFLOC)
      IF(MOBODY(IFF  ,MDBVCO) /= NPRESVC) THEN
        IF(MOBODY(IFF  ,MDBVCO) == NHEIGVC )       THEN
          ZHT    = ROBODY(IFF  ,MDBPPP)
          CALL Z2PICAO(ZHT,ZFFPRES)
          ZFFPRES = ZFFPRES*100._JPRB
        ELSE
          WRITE(NULOUT,'('' AIREPIN; UNKNOWN FF VERTICAL COORDINATE:'',I10)') &
               & MOBODY(IFF  ,MDBVCO)
          IFFSTAT = ICHSTAT_REJECT( IFFSTAT )
          GO TO 436
        ENDIF
      ELSE
        ZFFPRES = ROBODY(IFF  ,MDBPPP)
      ENDIF
    ELSE
      IFFSTAT = ICHSTAT_REJECT( IFFSTAT )
      GO TO 436
    ENDIF

!*          4.3.2       VARIABLE

    IF(ROBODY(IFF  ,MDBVAR) /= RMDI ) THEN
      ZSPD   = ROBODY(IFF  ,MDBVAR)
      IFFFLG = IBITS(IFFRDBFL,NCMBVFBP+NCMBFLBP,NCMBFLOC)
    ELSE
      IFFSTAT = ICHSTAT_REJECT( IFFSTAT )
    ENDIF
   
!*          4.3.3       ERROR STATISTICS


!*          4.3.4       STATUS, EVENTS, FLAGS

    IF(NMKCMVSE( 49,KCDSQNO,KOBSQNO) == 0)          THEN
      IFFSTAT = ICHSTAT_REJECT( IFFSTAT )
    ENDIF
    CALL PPVAFL(IFFPFLG,IFFFLG,IFFRDBFL)

!*          4.3.5       DEPARTURES


!*          4.3.6       UPDATE BODY ENTRY

    436 CONTINUE
    CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO,KCDSQNO,&
                &IFF     ,&
                &IVNM    ,NPRESVC ,ZFFPRES,ZFFPRL  ,ZSPD    ,&
                &ZFFOERR ,ZFFPERR ,ZFFFERR ,ZFFRERR ,&
                &ZFFFGER ,ZFFFGCC1,ZFFFGCC2,&
                &ZFFFGDEP,ZFFANDEP,&
                &IFFSTAT ,IFFEVEN1,IFFEVEN2,IFFRDBFL,IFFANFLG  )
  ENDIF
ENDDO DDFF_LOOP

!*          4.4         CHECK IF DD, FF AND PRESSURE PRESENT


!*          4.5         U COMPONENT

450 CONTINUE
U_LOOP: DO JU    = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1
  IF(MOBODY(JU   ,MDBVNM) ==  NVNUMB(  1))     THEN
    IU = JU
    IVNM   = NVNUMB(  1)

!*          4.5.0       SET/GET

    CALL GETSETE(IU ,&
                &ZUUPRES,ZUUPRL,ZU  ,&
                &ZUUFGER,ZUUFGCC1,ZUUFGCC2,&
                &ZUUPERR,ZUUOERR,ZUUFERR,ZUURERR,&
                &ZUUFGDEP,ZUUANDEP,&
                &IUUSTAT,IUUEVEN1,IUUEVEN2,IUURDBFL,IUUANFLG,&
                &IUUFLG,IUUPFLG)

    IF(ZDDPRES /= ZFFPRES)   THEN
       MOBODY(IU   ,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IU   ,MDBDSTA) )
    ENDIF
    ZUUPRES  = ZDDPRES

    IF(IDDPFLG /= IFFPFLG)                   THEN
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF
    IUUPFLG  = IDDPFLG
    
!*          4.5.1       VERTICAL COORDINATE

    
!*          4.5.2       VARIABLE

    IF(ZDIR /= RMDI.AND.ZSPD /= RMDI    )        THEN
      ZU      = UCOM(ZDIR,ZSPD)
      IUUFLG  = MAX(IDDFLG,IFFFLG)
    ELSE
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF
    
!*          4.5.3       ERROR STATISTICS

    CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,ZLAT,ZLON,ZTIMDIF,&
   &             IVNM,IUUSTAT,ZUUPRES,ZUUPRL,&
   &             ZUUPERR,ZUUOERR,ZUUFERR,ZWEIGHT)

!*          4.5.4       STATUS

    IF(NMKCMVSE(  1,KCDSQNO,KOBSQNO) == 0)          THEN
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF
    CALL PPVAFL(IUUPFLG,IUUFLG,IUURDBFL)

!*          4.5.5       DEPARTURES

  
!*          4.5.6       UPDATE/CREATE BODY ENTRY

    456 CONTINUE
    CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IU      ,&
                &IVNM    ,NPRESVC ,ZUUPRES ,ZUUPRL  ,ZU      ,&
                &ZUUOERR ,ZUUPERR ,ZUUFERR ,ZUURERR ,&
                &ZUUFGER ,ZUUFGCC1,ZUUFGCC2,&
                &ZUUFGDEP,ZUUANDEP,&
                &IUUSTAT ,IUUEVEN1,IUUEVEN2,IUURDBFL,IUUANFLG  )
  ENDIF
ENDDO U_LOOP

!*          4.6         V COMPONENT

460 CONTINUE
V_LOOP: DO JV    = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1
  IF(MOBODY(JV   ,MDBVNM) ==  NVNUMB(  2))     THEN
    IV = JV
    IVNM   = NVNUMB(  2)

!*          4.6.0       SET/GET

    CALL GETSETE(IV ,&
                &ZVVPRES,ZVVPRL,ZV  ,&
                &ZVVFGER,ZVVFGCC1,ZVVFGCC2,&
                &ZVVPERR,ZVVOERR,ZVVFERR,ZVVRERR,&
                &ZVVFGDEP,ZVVANDEP,&
                &IVVSTAT,IVVEVEN1,IVVEVEN2,IVVRDBFL,IVVANFLG,&
                &IVVFLG,IVVPFLG)

    IF(ZDDPRES /= ZFFPRES)   THEN
       MOBODY(IV   ,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IV   ,MDBDSTA) )
    ENDIF

    ZVVPRES  = ZDDPRES

    IF(IDDPFLG /= IFFPFLG)                   THEN
      IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
    ENDIF
    IVVPFLG  = IDDPFLG
    
!*          4.6.1       VERTICAL COORDINATE

    
!*          4.6.2       VARIABLE

    IF(ZDIR /= RMDI.AND.ZSPD /= RMDI    )        THEN
      ZV     = VCOM(ZDIR,ZSPD)
      IVVFLG = MAX(IDDFLG,IFFFLG)
    ELSE
      IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
    ENDIF
    
!*          4.5.3       ERROR STATISTICS

    CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,ZLAT,ZLON,ZTIMDIF,&
   &             IVNM,IVVSTAT,ZUUPRES,ZVVPRL,&
   &             ZVVPERR,ZVVOERR,ZVVFERR,ZWEIGHT)

!*          4.6.4       STATUS

    IF(NMKCMVSE(  2,KCDSQNO,KOBSQNO) == 0)          THEN
      MOBODY(IV   ,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IV   ,MDBDSTA))
    ENDIF
    CALL PPVAFL(IVVPFLG,IVVFLG,IVVRDBFL)

!*          4.6.5       DEPARTURES

  
!*          4.6.6       UPDATE/CREATE BODY ENTRY

    466 CONTINUE
    CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IV      ,&
                &IVNM    ,NPRESVC ,ZVVPRES ,ZVVPRL  ,ZV      ,&
                &ZVVOERR ,ZVVPERR ,ZVVFERR ,ZVVRERR ,&
                &ZVVFGER ,ZVVFGCC1,ZVVFGCC2,&
                &ZVVFGDEP,ZVVANDEP,&
                &IVVSTAT ,IVVEVEN1,IVVEVEN2,IVVRDBFL,IVVANFLG  )
  ENDIF
ENDDO V_LOOP

!*          4.7         TEMPERATURE

470 CONTINUE
T_LOOP: DO JT    = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1
  IF(MOBODY(JT   ,MDBVNM) == NVNUMB(  8)) THEN
    ITEMP= JT
    IVNM = NVNUMB(  8)

!*          4.7.0       SET/GET

    CALL GETSETE(ITEMP   ,&
                &ZTTPRES ,ZTTPRL  ,ZT  ,&
                &ZTTFGER ,ZTTFGCC1,ZTTFGCC2,&
                &ZTTPERR ,ZTTOERR ,ZTTFERR ,ZTTRERR ,&
                &ZTTFGDEP,ZTTANDEP,&
                &ITTSTAT ,ITTEVEN1,ITTEVEN2,ITTRDBFL,ITTANFLG,&
                &ITTFLG  ,ITTPFLG                              )

!*          4.7.1       VERTICAL COORDINATE

    IF(ROBODY(ITEMP,MDBPPP) /= RMDI )       THEN
      ITTPFLG = IBITS(ITTRDBFL,NCMBPFBP+NCMBFLBP,NCMBFLOC)
      IF(MOBODY(ITEMP,MDBVCO) /= NPRESVC) THEN
        IF(MOBODY(ITEMP,MDBVCO) == NHEIGVC )       THEN
          ZHT    = ROBODY(ITEMP,MDBPPP)
          CALL Z2PICAO(ZHT,ZTTPRES )
          ZTTPRES  = ZTTPRES *100._JPRB
        ELSE
          WRITE(NULOUT,'('' AIREPIN; UNKNOWN T VERTICAL COORDINATE:'',I10)') &
               & MOBODY(ITEMP,MDBVCO)
          ITTSTAT = ICHSTAT_REJECT( ITTSTAT )
          GO TO 476
        ENDIF
      ELSE
        ZTTPRES  = ROBODY(ITEMP,MDBPPP)
      ENDIF
    ELSE

      ITTSTAT = ICHSTAT_REJECT( ITTSTAT )
      GO TO 476
    ENDIF

!*          4.7.2       VARIABLE

    IF(ROBODY(ITEMP,MDBVAR) /= RMDI ) THEN
      ZT     = ROBODY(ITEMP,MDBVAR)
      ITTFLG  = IBITS(ITTRDBFL,NCMBVFBP+NCMBFLBP,NCMBFLOC)
    ELSE
      ITTSTAT = ICHSTAT_REJECT( ITTSTAT )
    ENDIF

!*          4.7.3       ERROR STATISTICS

    CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,ZLAT,ZLON,ZTIMDIF,&
   &             IVNM,ITTSTAT,ZTTPRES,ZTTPRL,&
   &             ZTTPERR,ZTTOERR,ZTTFERR,ZWEIGHT)

!*          4.7.4       STATUS

    IF(NMKCMVSE(  8,KCDSQNO,KOBSQNO) == 0)          THEN
      ITTSTAT = ICHSTAT_REJECT( ITTSTAT )
    ENDIF
    CALL PPVAFL(ITTPFLG,ITTFLG,ITTRDBFL)

!*          4.7.5       DEPARTURES


!*          4.7.6       UPDATE/CREATE BODY ENTRY

    476 CONTINUE
    CALL AIREPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &ITEMP   ,&
                &IVNM    ,NPRESVC ,ZTTPRES ,ZTTPRL  ,ZT      ,&
                &ZTTOERR ,ZTTPERR ,ZTTFERR ,ZTTRERR ,&
                &ZTTFGER ,ZTTFGCC1,ZTTFGCC2,&
                &ZTTFGDEP,ZTTANDEP,&
                &ITTSTAT ,ITTEVEN1,ITTEVEN2,ITTRDBFL,ITTANFLG  )
  ENDIF
ENDDO T_LOOP
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF REPORT (re)CREATION
!                       ------------------------------

5 CONTINUE
!iev1R(:)=0
!iev2R(:)=0
!IDATE = MOBHDR(KAIRP,MDBDAT)
!ITIME = MOBHDR(KAIRP,MDBETM)
!IREV1 = MOBHDR(KAIRP,MDBREV1)
!IREV2 = MOBHDR(KAIRP,MDBREV2)
!IRSTA = MOBHDR(KAIRP,MDBRST )
!DO JEV = 1, 32
!  iev1R(jev) = IBITS(IREV1, Jev-1, 1)
!  iev2R(jev) = IBITS(IREV2, Jev-1, 1)
!ENDDO
!iactR = IBITS(IRSTA, 0, 1)
!ipasR = IBITS(IRSTA, 1, 1)
!irejR = IBITS(IRSTA, 2, 1)
!iblkR = IBITS(IRSTA, 3, 1)


!print *,'********************* ODB REPORT ********************'
!print 9988,IDATE,ITIME,zlat,zlon,CLSTID
!9988 FORMAT(1X,2(i10,1x),2(F10.2,1X),A8)
!print 9987,IRSTA,IREV1,IREV2
!9987 FORMAT(1X,3(O22,1X))
!print 9986,iactR,ipasR,irejR,iblkR
!9986 FORMAT(1X,4(I1,1X))
!print 9985,iev1R
!9985 FORMAT(1X,32(I1,1X))
!print 9985,iev2R

!iev1D(:) = 0
!iev2D(:) = 0

!DO JB = MLNKH2B(KAIRP),MLNKH2B(KAIRP+1)-1
!  ieno  = MOBODY(JB,MDBESQN)
!  ivno  = MOBODY(JB,MDBVNM)
!  ivco  = MOBODY(JB,MDBVCO)
!  idsta = MOBODY(JB,MDBDSTA)
!  idev1 = MOBODY(JB,MDBDEV1)
!  idev2 = MOBODY(JB,MDBDEV2)
!  iflg  = MOBODY(JB,MDBFLG)
!  idRDB = MOBODY(JB,MDBRDFL)
!  iactD = IBITS(idsta, 0, 1)
!  ipasD = IBITS(idsta, 1, 1)
!  irejD = IBITS(idsta, 2, 1)
!  iblkD = IBITS(idsta, 3, 1)
!  DO JEV = 1, 32
!    iev1D(jev) = IBITS(idev1, Jev-1, 1)
!    iev2D(jev) = IBITS(idev2, Jev-1, 1)
!  ENDDO
!
!  zval  = ROBODY(JB,MDBVAR)
!  zp    = ROBODY(JB,MDBPPP)
!  zprl  = ROBODY(JB,MDBPRL)
!  zomf  = ROBODY(JB,MDBOMF)
!  zfge  = ROBODY(JB,MDBOMN)
!  zpe   = ROBODY(JB,MDBPER)
!  zoe   = ROBODY(JB,MDBOER)
!  zre   = ROBODY(JB,MDBRER)
!  zfe   = ROBODY(JB,MDBFOE)
!  zf1   = ROBODY(JB,MDBFGC1)
!  zf2   = ROBODY(JB,MDBFGC2)
!
!print 8899,ieno,ivno,ivco,zp,zprl,zval,zomf,zfge
!8899 format(1x,3(i5,1x),5(f10.2,1x))
!print 8895,zpe,zoe,zre,zfe,zf1,zf2
!8895 format(1x,6(f10.2,1x))
!print 8898,idsta,idev1,idev2
!8898 format(1x,3(o22,1x))
!print 8897,iactD,ipasD,irejD,iblkD
!8897 format(1x,4(I1,1x))
!print 8896,idev1
!8896 format(1x,32(I1,1x))
!print 8896,idev2
!ENDDO
!

!*          5.1         UPDATE HEADER PARAMETERS (IF ANY)

!*          5.2         ODB REPORT UPDATED SWITCH

LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!        6.             IF OUTPUT MESSAGE; PRINT LAT/LON
!                       --------------------------------

6 CONTINUE
IF(LDMESAGE)           THEN
  WRITE(NULOUT,'('' LAT.     :'',F10.2)') ZLAT
  WRITE(NULOUT,'('' LON.     :'',F10.2)') ZLON
  CALL FLUSH(NULOUT)
ENDIF
!*
!-----------------------------------------------------------------------

!        7.             RETURN
!                       ------

RETURN
END SUBROUTINE AIREPIN
