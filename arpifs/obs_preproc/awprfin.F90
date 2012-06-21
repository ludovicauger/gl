SUBROUTINE AWPRFIN(KPILP,&
                   &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
                   &LDMESAGE,LDTAKEN)

!**** SUBROUTINE AWPRFIN - PROCESS INPUT AMERICAN WIND PROFILERs

!        D. VASILJEVIC     ECMWF     13/12/00 (original 04/07/94)

!     PURPOSE
!     -------

!        PROCESS INPUT AMERICAN WIND PROFILERs

!**   INTERFACE
!     ---------

!        CALL AWPRFIN(KPILP,
!                     KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,
!                     LDMESAGE,LDTAKEN)
!     WHERE:
!            KPILP   = REPORT POINTER
!            KOBTYP  = OBS. TYPE
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPE SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            LDMESAGE= OUTPUT MESSAGE SWITCH  
!            LDTAKEN = REPORT TAKEN ("ODB" REPORT UPDATED) SWITCH  

!        AWPRFIN IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        PRLMCHK  - PRELIMINARY CHECKS
!        GETSETE  - GET/SET BODY ENTRY
!        ERRSTAT  - OBS. ERROR
!        PILOTBE  - UPDATE AMERICAN WIND PROFILERs BODY ENTRY
!        PPVAFL   - PRESSURE/VARIABLE FLAG RESET
!        OBINSTP  - INTSTRUMENT TYPE
!        OBSCHAR  - OBS. CHARACTERISTICS


!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDB
USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC ,&
            &         NPSURBP  ,NPSUROC  ,NPSWLBP  ,NPSWLOC
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,&
            &         RMDB     ,RUPMLIM  ,RDWMLIM  ,EPSBUFR
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMCOD , ONLY : NPRESVC
USE YOMMKODB , ONLY : LERRPERS ,NMKCMVSE ,NTBMAR   ,NTFMAR   ,LTOTREM
USE YOMLIM   , ONLY : RLAT20   ,RP700    ,RP250
USE YOMNMCOD , ONLY : NPRESVC  ,NHEIGVC
USE YOMCST   , ONLY : RG       ,RTT
USE YOETHF   , ONLY : RTICE    ,RTWAT    ,R2ES     ,R3IES    ,&
            &         R3LES    ,R4IES    ,R4LES
USE YOMLUN   , ONLY : NULOUT


!-----------------------------------------------------------------------


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KPILP

!     DUMMY LOGICAL SCALARS
LOGICAL LDMESAGE
LOGICAL LDTAKEN

!-----------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOBDATE, &
             &IOBTIME, &
             &IVNM, JWIND, &
             &ISTART, IEND, ISIGW, &
             &IVERCO, IPAUFLG, ISTID, INSTYP, &
             &ISCHAN, ISINS, ISDPT, IOBCHAR, IREPST, &
             &IRDBMXR, IFRLAT, IFRLON, IFRDAT, IFRTIM, IFRALT

INTEGER_M :: IU, &
             &IUUSTAT, IUUEVEN1, IUUEVEN2, IUURDBFL, IUUANFLG, &
             &IUUPFLG, IUUFLG, IUUVERCO, IUULEVID
INTEGER_M :: IV, &
             &IVVSTAT, IVVEVEN1, IVVEVEN2, IVVRDBFL, IVVANFLG, &
             &IVVPFLG, IVVFLG, IVVVERCO, IVVLEVID
INTEGER_M :: IAUX, JALL, &
             &IAUSTAT, IAUEVEN1, IAUEVEN2, IAURDBFL, IAUANFLG, &
             &IAUPFLG, IAUFLG  , IAUVERCO, IAULEVID


!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFAIL, LLREMOVE

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLSTID

!     LOCAL REAL SCALARS
REAL_B :: PDD, PFF, PCONF, PTARG, &
          &ZLAT, ZLON, ZALT, &
          &ZTIMDIF, &
          &ZWEIGHT, &
          &ZPRESAU, ZHEIGOG

REAL_B :: ZUUPRES, ZUUPRL, ZU, &
          &ZUUOERR, ZUUPERR, ZUUFERR, ZUURERR, &
          &ZUUFGER, ZUUFGCC1, ZUUFGCC2, &
          &ZUUFGDEP, ZUUANDEP
REAL_B :: ZVVPRES, ZVVPRL, ZV, &
          &ZVVOERR, ZVVPERR, ZVVFERR, ZVVRERR, &
          &ZVVFGER, ZVVFGCC1, ZVVFGCC2, &
          &ZVVFGDEP, ZVVANDEP
REAL_B :: ZAU, ZAUPRES, ZAUPRL, &
          &ZAUPERR, ZAUOERR, ZAUFERR, ZAURERR, &
          &ZAUFGER, ZAUFGCC1, ZAUFGCC2, &
          &ZAUFGDEP, ZAUANDEP



!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun.h"
#include "openmp_obs.h"
!*

!        1.             PRESET

!                       ------
ZLAT   = ROBHDR(KPILP,MDBLAT) * RDEGREES
ZLON   = ROBHDR(KPILP,MDBLON) * RDEGREES
ZALT   = ROBHDR(KPILP,MDBALT)
IOBDATE= MOBHDR(KPILP,MDBDAT)
IOBTIME= MOBHDR(KPILP,MDBETM)
IOBCHAR= MOBHDR(KPILP,MDBOCH)
CLSTID = TRANSFER(ROBHDR(KPILP,MDBSID), CLSTID)
ISTID  = 0
READ(CLSTID(1:8),'(A8)') ISTID
IREPST = MOBHDR(KPILP,MDBRST)
CALL RDBFLR(KPILP,IRDBMXR,IFRLAT,IFRLON,IFRDAT,IFRTIM,IFRALT)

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
MOBHDR(KPILP,MDBOCH) = IOBCHAR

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

MOBHDR(KPILP,MDBRST) = IREPST

!*          3.1.1       FAILED REPORT

IF(LLFAIL  ) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.1.1       REMOVED REPORT

IF(LLREMOVE) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.2         BODY PARAMETERS

ALL_DATA_LOOP: DO JALL = MLNKH2B(KPILP),MLNKH2B(KPILP+1)-1

!*          3.2.1       WE ACCEPT: U and V

  IF(MOBODY(JALL  ,MDBVNM) == NVNUMB(  1) .OR. &
    &MOBODY(JALL  ,MDBVNM) == NVNUMB(  2)       ) GO TO 322

!*          3.2.1.0     UNEXPECTED VARIBALE

  IAUX = JALL
  IVNM = MOBODY(IAUX  ,MDBVNM)
  WRITE(NULOUT,'('' REO3SIN; UNEXPECTED VARIBALE: '',I10)') IVNM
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
  IAULEVID= MOBODY(IAUX,MDBPILID)

!*          3.2.1.2     VARIBLE

  ZAU     = ROBODY(IAUX,MDBVAR)

!*          3.2.1.3     ERROR STATISTICS

!*          3.2.1.4     STATUS, EVENTS, FLAGS


  IAUSTAT = ICHSTAT_REJECT( IAUSTAT )

!*          3.2.1.5     DEPARTURES


!*          3.2.1.6     UPDATE BODY ENTRY

  CALL PILOTBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
              &IAUX    ,&
              &IVNM    ,IAUVERCO,ZAUPRES ,ZAUPRL  ,ZAU     ,&
              &ZAUOERR ,ZAUPERR ,ZAUFERR ,ZAURERR ,&
              &ZAUFGER ,ZAUFGCC1,ZAUFGCC2,&
              &ZAUFGDEP,ZAUANDEP,&
              &IAUSTAT ,IAUEVEN1,IAUEVEN2,IAURDBFL,IAUANFLG,&
              &IUULEVID                                      )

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
  ROBODY(JALL  ,MDBOER) = RMDI
  ROBODY(JALL  ,MDBRER) = RMDI
  ROBODY(JALL  ,MDBPER) = RMDI
  ROBODY(JALL  ,MDBFGE) = RMDI
  ROBODY(JALL  ,MDBFOE) = RMDI

!*          3.2.3       CLOSE ALL DATA LOOP

ENDDO ALL_DATA_LOOP

!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (WIND)
!                       -----------------------

ZWEIGHT = _ONE_

!*          4.1         LOOK FOR WIND DATA

ISTART  = MLNKH2B(KPILP)
IEND    = MLNKH2B(KPILP+1)-1
WIND_DATA_LOOP: DO JWIND   = ISTART , IEND

!*          4.2         U COMPONENT

  IF(MOBODY(JWIND,MDBVNM) == NVNUMB(  1)) THEN
    IU   = JWIND
    IVNM = NVNUMB(  1)

!*          4.2.0       SET/GET

    CALL GETSETE(IU ,&
                &ZUUPRES ,ZUUPRL  ,ZU      ,&
                &ZUUFGER ,ZUUFGCC1,ZUUFGCC2,&
                &ZUUPERR ,ZUUOERR ,ZUUFERR ,ZUURERR ,&
                &ZUUFGDEP,ZUUANDEP,&
                &IUUSTAT ,IUUEVEN1,IUUEVEN2,IUURDBFL,IUUANFLG,&
                &IUUFLG  ,IUUPFLG)

    ZUUPRES = ROBODY(IU,MDBPPP  )
    IUULEVID= MOBODY(IU,MDBPILID)
    IF(IUULEVID == 0)  THEN
      ISIGW = 1
      IUULEVID = INSERT(IUULEVID,ISIGW,NPSWLBP)
    ENDIF
    IUUVERCO= MOBODY(IU,MDBVCO  )
   
!*          4.2.1       VERTICAL COORDINATE

    ZPRESAU = RMDI
    IPAUFLG = NMDI
    IF(IUUVERCO == NHEIGVC)     THEN
      IF(ZALT    == RMDI .OR. &
        &ZUUPRES == RMDI       )  THEN
        IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
      ELSE
        ZHEIGOG = ZALT + ZUUPRES
        CALL Z2PICAO(ZHEIGOG,ZPRESAU)
        ZPRESAU = ZPRESAU * 100._JPRB
        IPAUFLG = MAX(IUUPFLG,IFRALT)
        ZUUPRES = ZHEIGOG * RG
        IUUPFLG = IPAUFLG
      ENDIF
    ELSE
      ZPRESAU = ZUUPRES
      IPAUFLG = IUUPFLG
    ENDIF

    IF(ZUUPRES  == RMDI .OR. &
      &IUULEVID == NMDI .OR. &
      &IUUVERCO == NMDI       ) THEN
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF

!*          4.2.2       VARIABLE

    IF(ROBODY(IU,MDBVAR) == RMDI    )        THEN
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF
    ZU      = ROBODY(IU,MDBVAR)

!*          4.2.3       ERROR STATISTICS

    IF(ZPRESAU /= RMDI )  THEN
      CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,ZLAT,ZLON,ZTIMDIF,&
                  &IVNM,IUUSTAT,ZPRESAU,ZUUPRL,&
                  &ZUUPERR,ZUUOERR,ZUUFERR,ZWEIGHT)
    ENDIF

!*          4.2.4       STATUS

    IF(NMKCMVSE(  1,KCDSQNO,KOBSQNO) == 0)          THEN
      IUUSTAT = ICHSTAT_REJECT( IUUSTAT )
    ENDIF
    CALL PPVAFL(IUUPFLG,IUUFLG,IUURDBFL)

!*          4.2.5       DEPARTURES

 
!*          4.2.6       UPDATE/CREATE BODY ENTRY

    CALL PILOTBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IU      ,&
                &IVNM    ,IUUVERCO,ZUUPRES ,ZUUPRL  ,ZU      ,&
                &ZUUOERR ,ZUUPERR ,ZUUFERR ,ZUURERR ,&
                &ZUUFGER ,ZUUFGCC1,ZUUFGCC2,&
                &ZUUFGDEP,ZUUANDEP,&
                &IUUSTAT ,IUUEVEN1,IUUEVEN2,IUURDBFL,IUUANFLG,&
                &IUULEVID                                      )

!*          4.3         V COMPONENT (ASSUMED TO BE THE NEXT)

  ELSE IF(MOBODY(JWIND,MDBVNM) == NVNUMB(  2)) THEN
    IV   = JWIND
    IVNM = NVNUMB(  2)

!*          4.3.0       SET/GET

    CALL GETSETE(IV ,&
                &ZVVPRES,ZVVPRL,ZV  ,&
                &ZVVFGER,ZVVFGCC1,ZVVFGCC2,&
                &ZVVPERR,ZVVOERR,ZVVFERR,ZVVRERR,&
                &ZVVFGDEP,ZVVANDEP,&
                &IVVSTAT,IVVEVEN1,IVVEVEN2,IVVRDBFL,IVVANFLG,&
                &IVVFLG,IVVPFLG)

    ZVVPRES = ROBODY(IV,MDBPPP  )
    IVVLEVID= MOBODY(IV,MDBPILID)
    IF(IVVLEVID == 0)  THEN
      ISIGW = 1
      IVVLEVID = INSERT(IVVLEVID,ISIGW,NPSWLBP)
    ENDIF
    IVVVERCO= MOBODY(IV,MDBVCO  )

   
!*          4.3.1       VERTICAL COORDINATE

    ZPRESAU = RMDI
    IPAUFLG = NMDI
    IF(IVVVERCO == NHEIGVC)     THEN
      IF(ZALT    == RMDI .OR. &
        &ZVVPRES == RMDI       )  THEN
        IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
      ELSE
        ZHEIGOG = ZALT + ZVVPRES
        CALL Z2PICAO(ZHEIGOG,ZPRESAU)
        ZPRESAU = ZPRESAU * 100._JPRB
        IPAUFLG = MAX(IVVPFLG,IFRALT)
        ZVVPRES = ZHEIGOG * RG
        IVVPFLG = IPAUFLG
      ENDIF
    ELSE
      ZPRESAU = ZVVPRES
      IPAUFLG = IVVPFLG
    ENDIF

    IF(ZVVPRES  == RMDI .OR. &
      &IVVLEVID == NMDI .OR. &
      &IVVVERCO == NMDI       ) THEN
      IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
    ENDIF

!*          4.3.2       VARIABLE

    IF(ROBODY(IV,MDBVAR) == RMDI    )        THEN
      IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
    ENDIF
    ZV      = ROBODY(IV,MDBVAR)

!*          4.3.3       ERROR STATISTICS

    IF(ZPRESAU /= RMDI )  THEN
      CALL ERRSTAT(KOBTYP,KOBSQNO,KCDTYP,KCDSQNO,ZLAT,ZLON,ZTIMDIF,&
                  &IVNM,IVVSTAT,ZPRESAU,ZVVPRL,&
                  &ZVVPERR,ZVVOERR,ZVVFERR,ZWEIGHT)
    ENDIF

!*          4.3.4       STATUS

    IF(NMKCMVSE(  1,KCDSQNO,KOBSQNO) == 0)          THEN
      IVVSTAT = ICHSTAT_REJECT( IVVSTAT )
    ENDIF
    CALL PPVAFL(IVVPFLG,IVVFLG,IVVRDBFL)

!*          4.3.5       DEPARTURES

 
!*          4.3.6       UPDATE/CREATE BODY ENTRY

    CALL PILOTBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IV      ,&
                &IVNM    ,IVVVERCO,ZVVPRES ,ZVVPRL  ,ZV      ,&
                &ZVVOERR ,ZVVPERR ,ZVVFERR ,ZVVRERR ,&
                &ZVVFGER ,ZVVFGCC1,ZVVFGCC2,&
                &ZVVFGDEP,ZVVANDEP,&
                &IVVSTAT ,IVVEVEN1,IVVEVEN2,IVVRDBFL,IVVANFLG,&
                &IVVLEVID                                      )
  ENDIF
ENDDO WIND_DATA_LOOP

!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF REPORT (re)CREATION
!                       ------------------------------

5 CONTINUE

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
END SUBROUTINE AWPRFIN
