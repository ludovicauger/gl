SUBROUTINE SUOBAREA(KTSLOTNO,KOBTOT,KOFFTOT)

!**** *SUOBAREA* - Set up AREA in CMA-file

!     Purpose.
!     -------
!           Assign each observation to an 'AREA' and store the value
!     in CMA. The sub-division into areas is done in different ways
!     for different observation types. For most types, AREA can be one of
!     three latitude bands. For satellite observations AREA may depend
!     on land/sea mask and sea-ice boundary. Sea-ice is determined from
!     Ts (surface temperature) of the background-field.

!**   Interface.
!**   ---------
!**   *CALL* * SUOBAREA *
!**         The common YOMOBA is an implicit INPUT and OUTPUT of SUOBAREA.

!     Author: Erik Andersson
!     Date  : 92-03-04

!     Modifications
!     -------------
!     EA920622 - Introduce SATEM and SSM/I
!     Heikki Jarvinen  15/Sep/95  New CMA- file format
!     E.Andersson 960201 : Incorporating Scat in SURFACEO
!     E.Andersson 960304 : Merging TOVS DZ and PWC with RAD-reports
!     E.Andersson 960806 : TOVS AREA has to be reset on each processor
!     E.Andersson 961017 : TOVS data usage managed through blacklist
!     E.Andersson 970108 : Prepare for RTOVS
!     E.Andersson 970214 : Additional SATOB sat id numbers
!     Rose Munro  971126 : Modify to accomodate multiple satellite
!                          series, id's and later subtypes
!     JN.Thepaut  971113 : Setup for CANARI
!     R.Randriamampianina: 970417 : 3DVAR ALADIN

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCST   , ONLY : RTT
USE YOMANCS  , ONLY : RDEGREES ,RMDI
USE YOMCT0   , ONLY : NCONF    ,LSCREEN  ,LELAM    ,LCANARI
USE YOMCT0B  , ONLY : LECMWF
USE YOMCOCTP , ONLY : NSATOB   ,NSATEM   ,NSTMCD   ,NGTHR1   ,&
            &         NGTHR2   ,NGTHRB   ,NSSMI
USE YOMOBA   , ONLY : MAPOMM
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC  ,&
            &         NRETTBP  ,NRETTOC  ,NARETBP  ,NARETOC
USE YOMCTOBS , ONLY : ECLSMA
USE YOMTVRAD , ONLY : CIDSAT   ,CIDSATS  ,MNSERIES ,MNSATID  ,&
            &         MNSUBTYPE,MKSERIES ,MKSATID  ,MKSUBTYPE,&
            &         MBSATID  ,MBSUBTYPE
USE YOMMVO   , ONLY : GSSTS
USE YOMDB    , ONLY : ROBSU    ,MDBOTP   ,MDBOCH   ,MDBSID   ,&
            &         MDBLAT   ,MDBTLA
USE YOMDIMO  , ONLY : NOBTOT
USE YOMECTAB , ONLY : NTSLOTNO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBTOT
INTEGER_M :: KOFFTOT



CHARACTER(LEN=8) CLSATNB
LOGICAL LLAND

! Add counter variables and functions to accomodate transition
! from multiple satellite series, id's and subtypes to ISAT.
! Current limit on ISAT is NMXAREA = 10

INTEGER_M :: IDESCRIPTOR(3)
INTEGER_M :: JISERIES, JISATID, JISUBTYPE
INTEGER_M :: ISERIES_INDEX, ISATID_INDEX, ISUBTYPE_INDEX
INTEGER_M :: ICMA_ID, ISAT, ICOEF

LOGICAL :: LLFOUND

!     LOCAL INTEGER SCALARS
INTEGER_M :: I20DEG, IABNO, IAREA, IAREAAUX, IAREAD, ICDTYPE,&
             &ICMOCH, II4, IIC, ILATOB, &
             &IPOSM, ITYPE, J1, J2, JOBS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTOVS

!     LOCAL REAL SCALARS
REAL_B :: ZLATOB, ZSEAICE


#include "fcobs.h"

!     -------------------------------------------------------------
!*       1. INITIALIZE
!*          ----------

INTEGER_M :: IRET, KTSLOTNO, INFO, IOBTOT

IRET = 0
CALL NGETDB('SUOBAREA', 0, IRET, INFO, 0, &
            -1, KTSLOTNO, -1, -1, -1)
IF (IRET == 0) RETURN
IOBTOT = NOBTOT
IF (KTSLOTNO >= 1) IOBTOT = KOBTOT
IF (IRET /= IOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM NGETDB'')')
  WRITE(NULERR,*)'Expecting IOBTOT=',IOBTOT,', but got =',IRET
  CALL ABORTDB('SUOBAREA','INCONSISTENCIES FROM NGETDB',IRET)
ENDIF

IF ( LCANARI) NTSLOTNO=1  ! Oh dear !! What does ODB say about THIS ?
!*       1.1   30 degrees in radiance. Melting of sea-ice.
I20DEG=2000
ZSEAICE=RTT-1.7_JPRB
!*       1.2   INDEX TO SAY THAT SOME OBSERVATION HAS NOT BEEN
!*             ALLOCATED AN 'AREA'
IAREAD=0
!     -------------------------------------------------------------
!*       2. Loop CMA observation array
!           --------------------------
!*          2.1   Start loop over CMA
OBS_LOOP: DO JOBS = 1,IOBTOT
  IF (.NOT.LELAM.OR.ROBSU(JOBS,MDBTLA) /= RMDI) THEN
!*          2.1.1 CHECK IF AREA ALREADY DEFINED (FOR REUSED OBS. FLES)
!*                                    redundend, iarea is overwritten in
!            preob-verification-mode (postprocessor of cmafiles). Therefore
!                                     reestablish the satellite identifiers.
    ICMOCH   = ROBSU(JOBS,MDBOCH)
    IAREAAUX = IBITS(ICMOCH, NARETBP, NARETOC )
    ICDTYPE  = IBITS(ICMOCH, NCDTBP , NCDTOC )
    ITYPE    = ROBSU(JOBS,MDBOTP)
    LLTOVS   = ITYPE == NSATEM
    IF(IAREAAUX /= 0) THEN
      IF ( LECMWF ) THEN
        IAREAD = IAREAD + 1
        IF(.NOT.LLTOVS) CYCLE OBS_LOOP
      ENDIF
    ENDIF
    CLSATNB = TRANSFER(ROBSU(JOBS,MDBSID), CLSATNB)
!*   SATOB
!    IAREA=1 : METEOSAT
!    IAREA=2 : INSAT
!    IAREA=3 : HIMAWARI
!    IAREA=4 : GOES
!    IAREA=5 : un-identified  !!!
    IF(ITYPE == NSATOB) THEN
      IF(CLSATNB(6:6) == '0') THEN
        IAREA=1
      ELSEIF(CLSATNB(6:6) == '4') THEN
        IAREA=2
      ELSEIF(CLSATNB(6:6) == '1') THEN
        IAREA=3
      ELSEIF(CLSATNB(6:6) == '2') THEN
        IAREA=4
      ELSE
        IAREA=5
      ENDIF
!*   SATEM - TOVS RADIANCES, AND THICKNESSES AND PWC AND ALSO SSMI
    ELSEIF(ITYPE == NSATEM .AND.&
     &(ICDTYPE == NGTHR1.OR. ICDTYPE == NGTHR2.OR.&
     &ICDTYPE == NGTHRB .OR. ICDTYPE == NSSMI) ) THEN

      READ(CLSATNB,*)ICMA_ID

      LLFOUND = .FALSE.
      SERIES_LOOP: DO JISERIES = 1, MNSERIES
        SATID_LOOP: DO JISATID = 1, MNSATID(JISERIES)

          IF ((ICMA_ID == MKSATID(JISERIES,JISATID)) .OR.&
           &(ICMA_ID == MBSATID(JISERIES,JISATID))) THEN

            IDESCRIPTOR(1) = MKSERIES(JISERIES)
            IDESCRIPTOR(2) = MKSATID(JISERIES,JISATID)
            ISERIES_INDEX  = JISERIES
            ISATID_INDEX   = JISATID

            SUBTYPE_LOOP: DO JISUBTYPE = 1, MNSUBTYPE(JISERIES)

              IF ((ICDTYPE == MKSUBTYPE(JISERIES,JISUBTYPE)) .OR.&
               &(ICDTYPE == MBSUBTYPE(JISERIES,JISUBTYPE))) THEN

                LLFOUND = .TRUE.
                IDESCRIPTOR(3) = MKSUBTYPE(JISERIES,JISUBTYPE)
                ISUBTYPE_INDEX = JISUBTYPE

              ENDIF

            ENDDO SUBTYPE_LOOP

            CALL TRANSLATE_ID(MNSERIES,MNSERIES,MNSATID,MNSUBTYPE,&
             &MKSERIES,ISERIES_INDEX,ISATID_INDEX,ISUBTYPE_INDEX,&
             &ISAT,ICOEF)

          ENDIF
          IF (LLFOUND) EXIT SERIES_LOOP

        ENDDO SATID_LOOP
      ENDDO SERIES_LOOP

      IF (.NOT.(LLFOUND)) THEN
        WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (1): ',CLSATNB
        CALL FLUSH(NULOUT)
        CALL ABOR1('SUOBAREA: WRONG SAT ID (1) ')
      ELSEIF (LLFOUND) THEN
        IAREA = ISAT
      ENDIF
!*   SATEM - SSMI PWC
!*      ELSEIF(ITYPE.EQ.NSATEM .AND. ICDTYPE.EQ.NSSMI) THEN
!*        IPOSM = MAPOMM(JOBS)
!*        IABNO = JOBS
!*        ZTS=GSSTS(IPOSM)
!*        LLAND=ECLSMA(IABNO).GE.0.2 .OR. ZTS.LT.ZSEAICE

!*        IF(LLAND) THEN
!*          IAREA = 5
!*        ELSE
!*          IAREA = 1
!*        ENDIF

!*   SATEM - THICKNESSES AND PWC .... only for TOVS

    ELSEIF(ITYPE == NSATEM) THEN

      IF(LECMWF)THEN
        IABNO = JOBS
        LLAND=ECLSMA(IABNO) >= 0.2_JPRB
        IF(CLSATNB == CIDSAT(1,1) .OR. CLSATNB == CIDSAT(1,2)&
         &.OR. CLSATNB == CIDSATS(1)) THEN
          ISAT=1
        ELSEIF(CLSATNB == CIDSAT(2,1) .OR. CLSATNB == CIDSAT(2,2)&
         &.OR. CLSATNB == CIDSATS(2)) THEN
          ISAT=2
        ELSEIF( LSCREEN .OR. CLSATNB == CIDSATS(3) ) THEN
          ISAT=3
        ELSE
          WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (2): ',CLSATNB &
           &,((CIDSAT(J1,J2),J1=1,2),J2=1,2)&
           &,CIDSATS(1),CIDSATS(2),CIDSATS(3)
          CALL FLUSH(NULOUT)
          CALL ABOR1('SUOBAREA: WRONG SAT ID (2)')
        ENDIF
        IAREA=ISAT

      ELSEIF(.NOT.LCANARI)THEN

        IPOSM = MAPOMM(JOBS)
        IABNO = JOBS
        LLAND=ECLSMA(IABNO) >= 0.2_JPRB
        CLSATNB = TRANSFER(ROBSU(JOBS,MDBSID), CLSATNB)

        IF(CLSATNB == CIDSAT(1,1) .OR. CLSATNB == CIDSAT(1,2)&
         &.OR. CLSATNB == CIDSATS(1)) THEN
          ISAT=1
        ELSEIF(CLSATNB == CIDSAT(2,1) .OR. CLSATNB == CIDSAT(2,2)&
         &.OR. CLSATNB == CIDSATS(2)) THEN
          ISAT=2
        ELSEIF(CLSATNB == CIDSAT(3,1) .OR. CLSATNB == CIDSAT(3,2)&
         &.OR. CLSATNB == CIDSATS(3)) THEN
          ISAT=3
        ELSEIF(CLSATNB == CIDSAT(4,1) .OR. CLSATNB == CIDSAT(4,2)&
         &.OR. CLSATNB == CIDSATS(4)) THEN
          ISAT=4
        ELSEIF( LSCREEN .OR. CLSATNB == CIDSATS(5) ) THEN
          ISAT=5
        ELSE
          WRITE(NULOUT,*) ' SATEM - thicknesses and pwc '
          WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (3): ',CLSATNB &
           &,((CIDSAT(J1,J2),J1=1,2),J2=1,2)&
           &,CIDSATS(1),CIDSATS(2),CIDSATS(3)
          CALL FLUSH(NULOUT)
          CALL ABOR1('SUOBAREA: WRONG SAT ID (3)')
        ENDIF
        IAREA=(ISAT-1)*2+1
        IF(LLAND .AND. ISAT <= 4) IAREA=IAREA+1

      ELSE

        IAREA=IAREAAUX

      ENDIF
!*   I20DEG=20 degrees. Defines N.HEM/TROPICS/S.HEM
    ELSE
      ZLATOB=ROBSU(JOBS,MDBLAT)
      ILATOB=NINT(ZLATOB*RDEGREES*100._JPRB)
      IF(ILATOB >= I20DEG) THEN
        IAREA=1
      ELSEIF(ILATOB > -I20DEG) THEN
        IAREA=2
      ELSE
        IAREA=3
      ENDIF
    ENDIF
!*          2.4   Put AREA in CMA
    II4    = IBITS(ICMOCH, NRETTBP, NRETTOC)
    IIC    = IBITS(ICMOCH, NINSTBP, NINSTOC)
    ICMOCH = 0
    ICMOCH = INSERT(ICMOCH ,IAREA   ,NARETBP)
    ICMOCH = INSERT(ICMOCH ,II4     ,NRETTBP)
    ICMOCH = INSERT(ICMOCH ,IIC     ,NINSTBP)
    ICMOCH = INSERT(ICMOCH ,ICDTYPE ,NCDTBP )
    ROBSU(JOBS,MDBOCH) = ICMOCH
!*          2.5   NEXT REPORT
  ENDIF
ENDDO OBS_LOOP
!     -------------------------------------------------------------
!*       3. CHECK FOR SUCCESSFULNESS
!           ------------------------
IF(IAREAD /= 0) THEN
  WRITE(NULOUT,'('' AREA HAS ALREADY BEEN DEFINED'')')
  IF(IAREAD /= IOBTOT) THEN
    WRITE(NULOUT,'('' BUT IT WAS DEFINED FOR: '',I10,&
     &'' REPORTS, OUT OF: '',I10)')&
     &IAREAD,IOBTOT
  ENDIF
ENDIF
!     -------------------------------------------------------------

CALL NPUTDB('SUOBAREA', 0, IRET, INFO, 0)

RETURN
END SUBROUTINE SUOBAREA
