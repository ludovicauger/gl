SUBROUTINE REO3SIN(KTSP ,&
                  &KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,&
                  &LDMESAGE,LDTAKEN)

!**** SUBROUTINE REO3SIN - PROCESS INPUT RETRIEVED OZONE LAYERS

!        E. HOLM/D. VASILJEVIC     ECMWF     2000-01-11


!     PURPOSE
!     -------

!        PROCESS INPUT RETRIEVED OZONE LAYERS

!**   INTERFACE
!     ---------

!        CALL REO3SIN(KTSP ,
!                     KOBTYP,KCDTYP,KOBSQNO,KCDSQNO,
!                     LDMESAGE,LDTAKEN)
!     WHERE:
!            KTSP    = REPORT POINTER
!            KOBTYP  = ODB OBS. TYPE
!            KCDTYP  = ODB CODE TYPE
!            KOBSQNO = ODB OBS. TYPE SQ. NO.
!            KCDSQNO = ODB CODE TYPE SQ. NO.
!            LDMESAGE= OUTPUT MESSAGE SWITCH  
!            LDTAKEN = REPORT TAKEN ("ODB" REPORT CREATED) SWITCH  

!        REO3SIN IS CALLED BY SUBROUTINE ????????

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        PRLMCHK  - PRELIMINARY CHECKS
!        GETSETE  - GET/SET BODY ENTRY
!        ERRSTAT  - OBS. ERROR
!        RAD1CBE  - UPDATE TOVS/SATEM BODY ENTRY
!        PPVAFL   - PRESSURE/VARIABLE FLAG RESET
!        OBINSTP  - INTSTRUMENT TYPE
!        OBSCHAR  - OBS. CHARACTERISTICS


!     MODIFICATIONS
!     -------------
!        Antje Dethof: 2003-04-28 Put instrument type into odb
!        Antje Dethof: 2003-08-14 Check min value of obs error


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDB
USE YOMCMBDY , ONLY : NCMBPFBP ,NCMBVFBP ,NCMBFLBP ,NCMBFLOC
USE YOMANCS  , ONLY : NMDI     ,RMDI     ,RDEGREES ,RADIANS  ,&
            &         RNLATLIM ,RSLATLIM ,RELONLIM ,RWLONLIM ,&
            &         RMINPHOU ,RREDPERR ,EPSMAC   ,&
            &         RRD      ,&
            &         RMDB     ,RUPMLIM  ,RDWMLIM  ,EPSBUFR
USE YOMCST   , ONLY : RTT      ,RG
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMCOD , ONLY : NPRESVC
USE YOMMKODB , ONLY : LERRPERS ,NMKCMVSE ,NTBMAR   ,NTFMAR   ,LTOTREM
USE YOMLIM   , ONLY : RLAT20   ,RP700    ,RP250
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
INTEGER_M :: KTSP 

!     DUMMY LOGICAL SCALARS
LOGICAL LDMESAGE
LOGICAL LDTAKEN

!-----------------------------------------------------------------------

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOBDATE, &
             &IOBTIME, &
             &IVNM, ISENSOR, &
             &ISTID, INSTYP, ISCHAN, ISINS, ISDPT, IOBCHAR, IREPST
INTEGER_M :: IRETYP, ISATID, IINSTYP, IPROTYP, IFLDVIEW, IQRETRIE, &
             &INORETLY

INTEGER_M :: IO3, JO3, &
             &IO3STAT, IO3EVEN1, IO3EVEN2, IO3RDBFL, IO3ANFLG, &
             &IO3PFLG, IO3FLG, IO3VERCO
INTEGER_M :: IT, JT, &
             &ITSTAT, ITEVEN1, ITEVEN2, ITRDBFL, ITANFLG, &
             &ITPFLG, ITFLG, ITVERCO
INTEGER_M :: IPWC, JPWC, &
             &IPWCSTAT, IPWCEVEN1, IPWCEVEN2, IPWCRDBFL, IPWCANFLG, &
             &IPWCPFLG, IPWCFLG, IPWCVERCO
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
          &ZWEIGHT, ZLATFV1, ZLONFV1, ZLATFV2, ZLONFV2, ZLATFV3, ZLONFV3, &
          &ZLATFV4, ZLONFV4, ZSOLELE, ZCLOCOV, ZCLOTPRE

REAL_B :: ZO3PRES, ZO3PRL, ZO3, &
          &ZO3OERR, ZO3PERR, ZO3FERR, ZO3RERR, &
          &ZO3FGER, ZO3FGCC1, ZO3FGCC2, &
          &ZO3FGDEP, ZO3ANDEP
REAL_B :: ZTPRES, ZTPRL, ZT, &
          &ZTOERR, ZTPERR, ZTFERR, ZTRERR, &
          &ZTFGER, ZTFGCC1, ZTFGCC2, &
          &ZTFGDEP, ZTANDEP
REAL_B :: ZPWCPRES, ZPWCPRL, ZPWC, &
          &ZPWCOERR, ZPWCPERR, ZPWCFERR, ZPWCRERR, &
          &ZPWCFGER, ZPWCFGCC1, ZPWCFGCC2, &
          &ZPWCFGDEP, ZPWCANDEP
REAL_B :: ZAU, ZAUPRES, ZAUPRL, &
          &ZAUPERR, ZAUOERR, ZAUFERR, ZAURERR, &
          &ZAUFGER, ZAUFGCC1, ZAUFGCC2, &
          &ZAUFGDEP, ZAUANDEP

REAL_B :: ZEPS
!-----------------------------------------------------------------------

#include "fcobs.h"
#include "stmfun_ifs.h"
#include "openmp_obs.h"
!*

!        1.             PRESET
!                       ------
ZEPS=1.E-12_JPRB

!*          1.1         GET OBS. PARAMETERS FROM "HEADER"


!*          1.1.0       BASIC ONES

ZLAT   = ROBHDR(KTSP ,MDBLAT) * RDEGREES
ZLON   = ROBHDR(KTSP ,MDBLON) * RDEGREES
IOBDATE= MOBHDR(KTSP ,MDBDAT)
IOBTIME= MOBHDR(KTSP ,MDBETM)
IOBCHAR= MOBHDR(KTSP ,MDBOCH)
CLSTID = TRANSFER(ROBHDR(KTSP ,MDBSID), CLSTID)
ISTID  = 0
!READ(CLSTID(1:8),'(A8)') ISTID
IREPST = MOBHDR(KTSP,MDBRST)


!*          1.1.1       SATEM INSTRUMENT

ISINS = NMDI


!*          1.1.2       DATA PROCESSING TEHNIQUE

ISDPT  = NMDI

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
INSTYP  = SATHDR(KTSP ,MDBRO3IT )

!*          2.2         SET INSTRUMENT TYPE INTO OBSERVATION
!                       CHARACTERISTICS

CALL OBSCHAR('INST TYP',KOBTYP,KCDTYP,ZLAT,ZLON,IOBCHAR,INSTYP)
MOBHDR(KTSP ,MDBOCH) = IOBCHAR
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

MOBHDR(KTSP ,MDBRST) = IREPST

!*          3.1.1       FAILED REPORT

IF(LLFAIL  ) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.1.2       REMOVED REPORT

IF(LLREMOVE) THEN
  IF(LTOTREM) GO TO 6
ENDIF

!*          3.2         REPORT EXTRA INFO

!*          3.2.1       SATHDR

!*          3.2.1.1     SAT ID

ISATID   = SATHDR(KTSP ,MDB_SATID_AT_SAT)

!*          3.2.1.2     INSTRUMENT TYPE (REDO IT)

INSTYP  = SATHDR(KTSP ,MDBRO3IT )
MOBHDR(KTSP ,MDBSSIA) = INSTYP

!*          3.2.1.3     PRODUCT TYPE

IPROTYP  = SATHDR(KTSP ,MDBRO3PT )

!*          3.2.1.4     FIELD OF VIEW

IFLDVIEW = SATHDR(KTSP ,MDBRO3FOV)

!*          3.2.1.5     QUALITY RETRIEVAL

IQRETRIE = SATHDR(KTSP ,MDBRO3QR )

!*          3.2.1.6     NO. OF RETRIEVED LAYERS

INORETLY = SATHDR(KTSP ,MDBRO3NL )

!*          3.2.1.7     LAT/LON FIELD OF VIEW

ZLATFV1  = SATHDR(KTSP ,MDBRO3LA1)
ZLONFV1  = SATHDR(KTSP ,MDBRO3LO1)
ZLATFV2  = SATHDR(KTSP ,MDBRO3LA2)
ZLONFV2  = SATHDR(KTSP ,MDBRO3LO2)
ZLATFV3  = SATHDR(KTSP ,MDBRO3LA3)
ZLONFV3  = SATHDR(KTSP ,MDBRO3LO3)
ZLATFV4  = SATHDR(KTSP ,MDBRO3LA4)
ZLONFV4  = SATHDR(KTSP ,MDBRO3LO4)

!*          3.2.1.8     SOLAR ELEVATION

ZSOLELE  = SATHDR(KTSP ,MDBRO3SOE)

!*          3.2.1.9     CLOUD COVER

ZCLOCOV  = SATHDR(KTSP ,MDBRO3CLC)

!*          3.2.1.10    CLOUD TOP PRESSURE

ZCLOTPRE = SATHDR(KTSP ,MDBRO3CP )


!*          3.3         BODY PARAMETERS

!*          3.3.1       WE ACCEPT: 1. RETRIEVED OZONE LAYERS
!                                  2. T
!                                  3. PWC

ALL_DATA_LOOP: DO JALL = MLNKH2B(KTSP),MLNKH2B(KTSP+1)-1
  IF(MOBODY(JALL  ,MDBVNM) == NVNUMB( 68).OR.&
    &MOBODY(JALL  ,MDBVNM) == NVNUMB(  8).OR.&
    &MOBODY(JALL  ,MDBVNM) == NVNUMB(  6)     ) GO TO 332

!*          3.3.1.0     UNEXPECTED VARIBALE

  IAUX = JALL
  IVNM = MOBODY(IAUX  ,MDBVNM)
  WRITE(NULOUT,'('' REO3SIN; UNEXPECTED VARIBALE: '',I10)') IVNM
  LDMESAGE = .TRUE.

!*          3.3.1.1     SET/GET

    CALL GETSETE(IAUX ,&
                &ZAUPRES,ZAUPRL,ZAU ,&
                &ZAUFGER,ZAUFGCC1,ZAUFGCC2,&
                &ZAUPERR,ZAUOERR,ZAUFERR,ZAURERR,&
                &ZAUFGDEP,ZAUANDEP,&
                &IAUSTAT,IAUEVEN1,IAUEVEN2,IAURDBFL,IAUANFLG,&
                &IAUFLG,IAUPFLG)

    ZAUPRES = ROBODY(IAUX,MDBPPP)
    IAUVERCO= MOBODY(IAUX,MDBVCO)

!*          3.3.1.3     VARIBLE

    ZAU     = ROBODY(IAUX,MDBVAR)

!*          3.3.1.4     ERROR STATISTICS

!*          3.3.1.5     STATUS, EVENTS, FLAGS

    IAUSTAT = ICHSTAT_REJECT( IAUSTAT )

!*          3.3.1.6     DEPARTURES


!*          3.3.1.7     UPDATE BODY ENTRY

    CALL REO3BE (KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IAUX    ,&
                &IVNM    ,IAUVERCO,ZAUPRES ,ZAUPRL  ,ZAU     ,&
                &ZAUOERR ,ZAUPERR ,ZAUFERR ,ZAURERR ,&
                &ZAUFGER ,ZAUFGCC1,ZAUFGCC2,&
                &ZAUFGDEP,ZAUANDEP,&
                &IAUSTAT ,IAUEVEN1,IAUEVEN2,IAURDBFL,IAUANFLG  )

!*          3.3.2       CHECK IF BUFR MISSING IND. FOR:
!                       1. VERTICAL COORDINATE
!                       2. VARIABLE
!                       3. ?

  332 CONTINUE

!*          3.3.1.1     VERTICAL COORDINATE

  3311 CONTINUE
  IF(ROBODY(JALL  ,MDBPPP) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBPPP) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBPPP) <= RUPMLIM     )) GO TO 33111
    ROBODY(JALL ,MDBPPP ) = RMDI
  ENDIF
  33111 CONTINUE
  IF(ROBODY(JALL  ,MDBPRL) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBPRL) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBPRL) <= RUPMLIM     )) GO TO 3312
    ROBODY(JALL ,MDBPRL ) = RMDI
  ENDIF

!*          3.3.1.2     VARIABLE

  3312 CONTINUE
  IF(ROBODY(JALL  ,MDBVAR) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBVAR) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBVAR) <= RUPMLIM     )) GO TO 3313
    ROBODY(JALL ,MDBVAR ) = RMDI
  ENDIF

!*          3.3.1.3     OBS. ERROR

  3313 CONTINUE
  IF(ROBODY(JALL  ,MDBOER) /= RMDI ) THEN
    IF(.NOT.(ROBODY(JALL ,MDBOER) >= RDWMLIM.AND.&
            &ROBODY(JALL ,MDBOER) <= RUPMLIM) .AND. &
            ( ABS(ROBODY(JALL ,MDBOER)) > ZEPS)    ) GO TO 3314
    ROBODY(JALL ,MDBOER ) = RMDI
  ENDIF

!*          3.3.1.4     THE REST OF ERROR STATISTICS

  3314 CONTINUE
  ROBODY(JALL  ,MDBRER) = RMDI
  ROBODY(JALL  ,MDBPER) = RMDI
  ROBODY(JALL  ,MDBFGE) = RMDI
  ROBODY(JALL  ,MDBFOE) = RMDI

!*          3.3.3       CLOSE ALL DATA LOOP

ENDDO ALL_DATA_LOOP

!*
!-----------------------------------------------------------------------

!        4.             OBSERVATION BODY (OUTPUT TO ODB)
!                       --------------------------------

ZWEIGHT = _ONE_


!*          4.1         LOOK FOR DATA


!*          4.2         RETRIEVED OZONE LAYERS

O3_LOOP: DO JO3   = MLNKH2B(KTSP ),MLNKH2B(KTSP +1)-1
  IF(MOBODY(JO3  ,MDBVNM) == NVNUMB( 68)) THEN
    IO3   = JO3
    IVNM  = NVNUMB( 68)

!*          4.2.0       SET/GET

    CALL GETSETE(IO3,&
                &ZO3PRES,ZO3PRL,ZO3 ,&
                &ZO3FGER,ZO3FGCC1,ZO3FGCC2,&
                &ZO3PERR,ZO3OERR,ZO3FERR,ZO3RERR,&
                &ZO3FGDEP,ZO3ANDEP,&
                &IO3STAT,IO3EVEN1,IO3EVEN2,IO3RDBFL,IO3ANFLG,&
                &IO3FLG,IO3PFLG)

    ZO3PRES= ROBODY(IO3,MDBPPP)
    ZO3PRL = ROBODY(IO3,MDBPRL)

!*          4.2.2       VARIABLE

    IF(ROBODY(IO3  ,MDBVAR) /= RMDI ) THEN
      ZO3     = ROBODY(IO3  ,MDBVAR  )
    ELSE
      IO3STAT = ICHSTAT_REJECT( IO3STAT )
    ENDIF

!*          4.2.3       ERROR STATISTICS

    ZO3PERR = RMDI
    ZO3OERR = ROBODY(IO3,MDBOER)
    CALL FINOERR(ZO3PERR,ZO3OERR,ZO3FERR)

!*          4.2.4       STATUS, EVENTS, FLAGS


    IF(NMKCMVSE( 68,KCDSQNO,KOBSQNO) == 0)  THEN
      IO3STAT = ICHSTAT_REJECT( IO3STAT )
    ENDIF
    CALL PPVAFL(IO3PFLG,IO3FLG,IO3RDBFL)

!*          4.2.5       DEPARTURES


!*          4.2.6       UPDATE BODY ENTRY

    CALL REO3BE (KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IO3     ,&
                &IVNM    ,NPRESVC ,ZO3PRES ,ZO3PRL  ,ZO3     ,&
                &ZO3OERR ,ZO3PERR ,ZO3FERR ,ZO3RERR ,&
                &ZO3FGER ,ZO3FGCC1,ZO3FGCC2,&
                &ZO3FGDEP,ZO3ANDEP,&
                &IO3STAT ,IO3EVEN1,IO3EVEN2,IO3RDBFL,IO3ANFLG  )
  ENDIF
ENDDO O3_LOOP

!*          4.3         TEMPERATURE

T_LOOP: DO JT    = MLNKH2B(KTSP ),MLNKH2B(KTSP +1)-1
  IF(MOBODY(JT   ,MDBVNM) == NVNUMB(  8)) THEN
    IT    = JT
    IVNM  = NVNUMB(  8)

!*          4.3.0       SET/GET

    CALL GETSETE(IT ,&
                &ZTPRES,ZTPRL,ZT ,&
                &ZTFGER,ZTFGCC1,ZTFGCC2,&
                &ZTPERR,ZTOERR,ZTFERR,ZTRERR,&
                &ZTFGDEP,ZTANDEP,&
                &ITSTAT,ITEVEN1,ITEVEN2,ITRDBFL,ITANFLG,&
                &ITFLG,ITPFLG)

    ZTPRES= ROBODY(IT,MDBPPP)
    ZTPRL = ROBODY(IT,MDBPRL)

!*          4.3.2       VARIABLE

    IF(ROBODY(IT   ,MDBVAR) /= RMDI ) THEN
      ZT      = ROBODY(IT   ,MDBVAR  )
    ELSE
      ITSTAT  = ICHSTAT_REJECT( ITSTAT )
    ENDIF

!*          4.3.3       ERROR STATISTICS

    ZTPERR = RMDI
    ZTOERR = ROBODY(IT ,MDBOER)
    CALL FINOERR(ZTPERR,ZTOERR,ZTFERR)

!*          4.3.4       STATUS, EVENTS, FLAGS


    IF(NMKCMVSE(  8,KCDSQNO,KOBSQNO) == 0)  THEN
      ITSTAT  = ICHSTAT_REJECT( ITSTAT )
    ENDIF
    CALL PPVAFL(ITPFLG,ITFLG,ITRDBFL)

!*          4.3.5       DEPARTURES


!*          4.3.6       UPDATE BODY ENTRY

    CALL REO3BE (KOBTYP ,KCDTYP ,KOBSQNO,KCDSQNO ,&
                &IT     ,&
                &IVNM   ,NPRESVC,ZTPRES ,ZTPRL  ,ZT      ,&
                &ZTOERR ,ZTPERR ,ZTFERR ,ZTRERR ,&
                &ZTFGER ,ZTFGCC1,ZTFGCC2,&
                &ZTFGDEP,ZTANDEP,&
                &ITSTAT ,ITEVEN1,ITEVEN2,ITRDBFL,ITANFLG  )
  ENDIF
ENDDO T_LOOP

!*          4.4         RETRIEVED PWC

PWC_LOOP: DO JPWC   = MLNKH2B(KTSP ),MLNKH2B(KTSP +1)-1
  IF(MOBODY(JPWC  ,MDBVNM) == NVNUMB(  6)) THEN
    IPWC  = JPWC
    IVNM  = NVNUMB(  6)

!*          4.4.0       SET/GET

    CALL GETSETE(IPWC,&
                &ZPWCPRES,ZPWCPRL,ZPWC ,&
                &ZPWCFGER,ZPWCFGCC1,ZPWCFGCC2,&
                &ZPWCPERR,ZPWCOERR,ZPWCFERR,ZPWCRERR,&
                &ZPWCFGDEP,ZPWCANDEP,&
                &IPWCSTAT,IPWCEVEN1,IPWCEVEN2,IPWCRDBFL,IPWCANFLG,&
                &IPWCFLG,IPWCPFLG)

    ZPWCPRES= ROBODY(IPWC,MDBPPP)
    ZPWCPRL = ROBODY(IPWC,MDBPRL)

!*          4.4.2       VARIABLE

    IF(ROBODY(IPWC  ,MDBVAR) /= RMDI ) THEN
      ZPWC     = ROBODY(IPWC  ,MDBVAR  )
    ELSE
      IPWCSTAT = ICHSTAT_REJECT( IPWCSTAT )
    ENDIF

!*          4.4.3       ERROR STATISTICS

    ZPWCPERR = RMDI
    ZPWCOERR = ROBODY(IPWC,MDBOER)
    CALL FINOERR(ZPWCPERR,ZPWCOERR,ZPWCFERR)

!*          4.4.4       STATUS, EVENTS, FLAGS


    IF(NMKCMVSE(  6,KCDSQNO,KOBSQNO) == 0)  THEN
      IPWCSTAT = ICHSTAT_REJECT( IPWCSTAT )
    ENDIF
    CALL PPVAFL(IPWCPFLG,IPWCFLG,IPWCRDBFL)

!*          4.4.5       DEPARTURES


!*          4.4.6       UPDATE BODY ENTRY

    CALL REO3BE (KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                &IPWC     ,&
                &IVNM    ,NPRESVC ,ZPWCPRES ,ZPWCPRL  ,ZPWC     ,&
                &ZPWCOERR ,ZPWCPERR ,ZPWCFERR ,ZPWCRERR ,&
                &ZPWCFGER ,ZPWCFGCC1,ZPWCFGCC2,&
                &ZPWCFGDEP,ZPWCANDEP,&
                &IPWCSTAT ,IPWCEVEN1,IPWCEVEN2,IPWCRDBFL,IPWCANFLG  )
  ENDIF
ENDDO PWC_LOOP
!*
!-----------------------------------------------------------------------

!        5.             FINISH OFF REPORT (re)CREATION
!                       ------------------------------

5 CONTINUE

!*          5.1         UPDATE HEADER PARAMETERS (IF ANY)

!*          5.2         ODB REPORT CREATED SWITCH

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
END SUBROUTINE REO3SIN
